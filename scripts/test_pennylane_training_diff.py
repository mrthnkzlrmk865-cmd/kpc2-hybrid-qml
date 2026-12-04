"""
PennyLane training-differentiation regression test (D-042 caveat 2).

DATA-INDEPENDENT ENGINEERING VALIDATION. Every input and weight is an abstract
number from a seeded NumPy generator. Nothing here represents or imitates a
molecule, a target, an inhibitor or an activity measurement. No research data
or scratch files are read or written, and no network access is made. The
script imports repository and PennyLane modules and reads installed
package-version metadata.

WHAT THIS TESTS
---------------
D-042 confirmed numerical parity between the NumPy `ReferenceCircuit` and the
PennyLane implementation using the parameter-shift rule only. Its caveat 2
notes that the methods recommended for training were untested. This script
checks exactly these two device/method pairs, each passed explicitly to
`build_qnode()` and never substituted:

    default.qubit    + backprop
    lightning.qubit  + adjoint

against the NumPy reference, over the parity test's matrix (all six
ARCHITECTURES x (n, L) in {(4,1), (4,2), (5,3), (6,2)}), at two weight points
per configuration (small-angle 0.01*N(0,1) and moderate 0.3*N(0,1)).

Per configuration, point and method:
  1. the QNode reports the requested diff_method; Tracker totals show no
     parameter-shift fan-out (see TRACKER below);
  2. measurement vector finite and within 1e-10 of the reference;
  3. Jacobian shape (n, L, n, 3) and finite;
  4. full-slot Jacobian within 1e-10 of the reference built from
     ReferenceCircuit.grad_observables() for every slot;
  5. trainable columns, taken in trainable_indices() order, within 1e-10 of
     ReferenceCircuit.jacobian() (verifies parameter ordering);
  6. every trainable parameter except the D-017 final omegas has
     max_i |dz_i/dtheta| >= 1e-12 (non-degenerate test point);
  7. E/F (final_rot="rz_ry"): unused final omegas have derivative exactly 0.0
     in both implementations;
     A-D (final_rot="full"): the final omega is counted as trainable by
     trainable_indices() but is exactly unobservable (D-017), so it is
     checked to be zero within 1e-10 in both implementations instead of
     being held to check 6;
Per configuration and point:
  8. backprop and adjoint outputs and Jacobians agree within 1e-10.

FROZEN TOLERANCES (fixed before the first run)
-----------------------------------------------
output error 1e-10, Jacobian error 1e-10, non-degeneracy threshold 1e-12.
Relative derivative error (entries with |reference| > 1e-12) is reported as
supplementary information only, never as an acceptance criterion.

TRACKER
-------
qml.Tracker totals are recorded around each Jacobian call. A parameter-shift
Jacobian needs about 2 * n_trainable + 1 device executions. The check requires
the executions to be fewer than 2 * n_trainable, plus a method signature:
adjoint must report a non-zero 'derivatives' total; backprop must report none.
Exact counts are not hard-coded.

NOT ESTABLISHED
---------------
No Torch / TorchLayer interface, no differentiation with respect to the
features, no batching, shots, noise or hardware; single input point per
configuration; tested versions only. Not Phase 6 training, not a performance
result, nothing about D-005 or quantum advantage (D-015).

Run:  python -I -B scripts/test_pennylane_training_diff.py
Exit: 0 all checks pass, 1 any check fails, 77 PennyLane, Lightning or a
      required device unavailable (BLOCKED, never a pass).
"""
from __future__ import annotations

import importlib.metadata as md
import pathlib
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.quantum.reference_circuit import ARCHITECTURES, ReferenceCircuit  # noqa: E402
from src.quantum import pennylane_circuit as plc  # noqa: E402

LABEL = "DATA-INDEPENDENT ENGINEERING VALIDATION (abstract numbers, no biological data)"

PAIRS = (("default.qubit", "backprop"), ("lightning.qubit", "adjoint"))
CONFIGS = ((4, 1), (4, 2), (5, 3), (6, 2))          # the parity test's matrix
OUT_TOL = 1e-10
JAC_TOL = 1e-10
NONDEGEN = 1e-12
REL_FLOOR = 1e-12

SEED_INPUTS = 70001
SEED_SMALL = 70002
SEED_MODERATE = 70003
SMALL_SCALE = 0.01
MODERATE_SCALE = 0.3
DTYPE = np.float64


def blocked(msg: str) -> None:
    print("=" * 74)
    print(f"STATUS: BLOCKED -- {msg}")
    print("  backprop/adjoint parity with the reference has NOT been checked.")
    print("=" * 74)
    sys.exit(77)


if not plc.HAVE_PENNYLANE:
    blocked(f"PennyLane is not installed ({plc.IMPORT_ERROR})")
try:
    import pennylane as qml
    from pennylane import numpy as pnp
    LIGHTNING_VERSION = md.version("pennylane_lightning")
    import pennylane_lightning  # noqa: F401
except Exception as exc:  # pragma: no cover
    blocked(f"PennyLane-Lightning unavailable ({type(exc).__name__}: {exc})")
for _dn, _ in PAIRS:
    try:
        qml.device(_dn, wires=2)
    except Exception as exc:  # pragma: no cover
        blocked(f"device {_dn} unavailable ({type(exc).__name__}: {exc})")

results: list[bool] = []
failures: list[str] = []


def check(name: str, ok: bool, detail: str = "") -> bool:
    ok = bool(ok)
    results.append(ok)
    if not ok:
        failures.append(f"{name}  -- {detail}")
        print(f"[FAIL] {name}" + (f"  -- {detail}" if detail else ""))
    return ok


def reference_full_jacobian(spec, x, w) -> np.ndarray:
    n, L = spec.n_qubits, spec.n_layers
    J = np.zeros((n,) + spec.weight_shape, dtype=DTYPE)
    for l in range(L):
        for q in range(n):
            for k in range(3):
                J[:, l, q, k] = spec.grad_observables(x, w, (l, q, k))
    return J


def build_points():
    """Deterministic abstract inputs and weights, drawn in a fixed order."""
    rx = np.random.default_rng(SEED_INPUTS)
    rs = np.random.default_rng(SEED_SMALL)
    rm = np.random.default_rng(SEED_MODERATE)
    pts = []
    for name, arch in ARCHITECTURES.items():
        for n, L in CONFIGS:
            spec = ReferenceCircuit(n, L, **arch)
            x = rx.uniform(-np.pi / 2, np.pi / 2, n).astype(DTYPE)
            ws = (SMALL_SCALE * rs.standard_normal(spec.weight_shape)).astype(DTYPE)
            wm = (MODERATE_SCALE * rm.standard_normal(spec.weight_shape)).astype(DTYPE)
            pts.append((name, spec, x, {"small": ws, "moderate": wm}))
    return pts


def evaluate(spec, x, w, device_name, diff_method):
    """Build via build_qnode with explicit device and method; no fallback."""
    qnode = plc.build_qnode(spec, device_name=device_name, diff_method=diff_method)
    z = np.asarray(pnp.stack(qnode(x, w)), dtype=DTYPE).reshape(-1)
    wt = pnp.array(w, requires_grad=True)
    with qml.Tracker(qnode.device) as tracker:
        J = qml.jacobian(lambda ww: pnp.stack(qnode(x, ww)))(wt)
    return qnode, z, np.asarray(J), dict(tracker.totals)


def main() -> int:
    t0 = time.perf_counter()
    print("=" * 74)
    print(LABEL)
    print("PennyLane training-differentiation regression test (D-042 caveat 2)")
    print("=" * 74)
    print(f"python {sys.version.split()[0]}  numpy {np.__version__}  "
          f"pennylane {qml.version()}  pennylane_lightning {LIGHTNING_VERSION}")
    print(f"pairs: {', '.join(f'{d}+{m}' for d, m in PAIRS)}")
    print(f"tolerances (frozen): output {OUT_TOL:g}, jacobian {JAC_TOL:g}, "
          f"non-degenerate {NONDEGEN:g}")

    points = build_points()
    n_pts = len(points) * 2
    print(f"configurations: {len(points)} (6 architectures x {len(CONFIGS)} (n, L)); "
          f"evaluation points: {n_pts}; evaluations: {n_pts * len(PAIRS)}")
    print("-" * 74)

    stats = {m: dict(out=(-1.0, ""), jac=(-1.0, ""), rel=0.0, mindev=(np.inf, ""),
                     unused_ef=0.0, unused_ad=0.0, trk=[], n_ok=0, n=0)
             for _, m in PAIRS}

    for name, spec, x, wpts in points:
        n, L = spec.n_qubits, spec.n_layers
        exp_shape = (n,) + spec.weight_shape
        tidx = spec.trainable_indices()
        final_omegas = [(L - 1, q, 2) for q in range(n)]
        if spec.final_rot == "rz_ry":
            assert not any(i in tidx for i in final_omegas)
            d017 = []
        else:
            d017 = [i for i in tidx if i in final_omegas]     # D-017 inert, counted trainable
        live = [i for i in tidx if i not in d017]

        for pname, w in wpts.items():
            tag = f"{name} n={n} L={L} {pname}"
            z_ref = spec.forward(x, w)
            J_ref = reference_full_jacobian(spec, x, w)
            Jt_ref = spec.jacobian(x, w)
            per_pair = {}
            for dn, dm in PAIRS:
                st = stats[dm]
                st["n"] += 1
                before = len(results)
                ptag = f"{tag} [{dm}/{dn}]"
                try:
                    qnode, z, J, trk = evaluate(spec, x, w, dn, dm)
                except Exception as exc:
                    check(f"{ptag}: evaluation", False, f"{type(exc).__name__}: {exc}")
                    continue
                st["trk"].append(trk)

                # 1. requested method + tracker signature
                execs = int(trk.get("executions", 0))
                derivs = int(trk.get("derivatives", 0))
                sig = (derivs > 0) if dm == "adjoint" else (derivs == 0)
                check(f"{ptag}: diff_method and tracker",
                      qnode.diff_method == dm and 0 < execs < 2 * len(tidx) and sig,
                      f"qnode.diff_method={qnode.diff_method!r} tracker={trk}")

                # 2. measurement vector
                eo = float(np.max(np.abs(z - z_ref))) if z.shape == z_ref.shape else np.inf
                check(f"{ptag}: outputs finite and within {OUT_TOL:g}",
                      bool(np.all(np.isfinite(z))) and eo < OUT_TOL, f"max err {eo:.3e}")

                # 3. Jacobian guards
                valid = check(f"{ptag}: jacobian shape {exp_shape} and finite",
                              J.shape == exp_shape and bool(np.all(np.isfinite(J))),
                              f"got shape {J.shape}")
                if not valid:
                    for c in ("full-slot jacobian", "trainable ordering",
                              "non-degenerate", "final omegas"):
                        check(f"{ptag}: {c}", False, "NOT EVALUABLE: invalid Jacobian")
                    continue
                per_pair[dm] = (z, J)

                # 4. full-slot Jacobian
                ej = float(np.max(np.abs(J - J_ref)))
                check(f"{ptag}: full-slot jacobian within {JAC_TOL:g}", ej < JAC_TOL,
                      f"max err {ej:.3e}")
                big = np.abs(J_ref) > REL_FLOOR
                rel = float(np.max(np.abs(J - J_ref)[big] / np.abs(J_ref)[big])) if big.any() else 0.0

                # 5. ordering via ReferenceCircuit.jacobian()
                Jt = np.stack([J[(slice(None),) + i] for i in tidx], axis=1)
                eo2 = float(np.max(np.abs(Jt - Jt_ref))) if Jt.shape == Jt_ref.shape else np.inf
                check(f"{ptag}: trainable columns in trainable_indices() order",
                      eo2 < JAC_TOL, f"shape {Jt.shape} vs {Jt_ref.shape}, max err {eo2:.3e}")

                # 6. non-degenerate trainable derivatives (D-017 omegas excluded)
                mags = {i: float(np.max(np.abs(J[(slice(None),) + i]))) for i in live}
                low = {i: v for i, v in mags.items() if v < NONDEGEN}
                imin = min(mags, key=mags.get)
                check(f"{ptag}: every live trainable derivative >= {NONDEGEN:g}", not low,
                      f"below threshold: {low}" if low else f"min {mags[imin]:.3e} at {imin}")

                # 7. final omegas
                pl_f = max(float(np.max(np.abs(J[(slice(None),) + i]))) for i in final_omegas)
                rf_f = max(float(np.max(np.abs(J_ref[(slice(None),) + i]))) for i in final_omegas)
                if spec.final_rot == "rz_ry":
                    check(f"{ptag}: unused final omegas exactly 0.0 (both)",
                          pl_f == 0.0 and rf_f == 0.0, f"PL {pl_f!r}, ref {rf_f!r}")
                    st["unused_ef"] = max(st["unused_ef"], pl_f, rf_f)
                else:
                    check(f"{ptag}: D-017 final omegas zero within {JAC_TOL:g} (both)",
                          pl_f < JAC_TOL and rf_f < JAC_TOL, f"PL {pl_f:.3e}, ref {rf_f:.3e}")
                    st["unused_ad"] = max(st["unused_ad"], pl_f, rf_f)

                if eo > st["out"][0]:
                    st["out"] = (eo, tag)
                if ej > st["jac"][0]:
                    st["jac"] = (ej, tag)
                st["rel"] = max(st["rel"], rel)
                if mags[imin] < st["mindev"][0]:
                    st["mindev"] = (mags[imin], f"{tag} param {imin}")
                if all(results[before:]):
                    st["n_ok"] += 1

            # 8. backprop vs adjoint
            if len(per_pair) == 2:
                (zb, Jb), (za, Ja) = per_pair["backprop"], per_pair["adjoint"]
                d = max(float(np.max(np.abs(zb - za))), float(np.max(np.abs(Jb - Ja))))
                check(f"{tag}: backprop vs adjoint agree within {JAC_TOL:g}", d < JAC_TOL,
                      f"max diff {d:.3e}")
            else:
                check(f"{tag}: backprop vs adjoint agree", False,
                      "NOT EVALUABLE: a method produced no valid Jacobian")

    # -- summary -----------------------------------------------------------
    print("-" * 74)
    for dn, dm in PAIRS:
        st = stats[dm]
        keys = sorted({k for t in st["trk"] for k in t})
        tr = {k: (min(t.get(k, 0) for t in st["trk"]), max(t.get(k, 0) for t in st["trk"]))
              for k in keys} if st["trk"] else {}
        print(f"{dm} on {dn}: {st['n_ok']}/{st['n']} evaluations with all checks passing")
        print(f"  max output error   {st['out'][0]:.3e}  (worst: {st['out'][1]})")
        print(f"  max jacobian error {st['jac'][0]:.3e}  (worst: {st['jac'][1]})")
        print(f"  max relative jacobian error (supplementary, |ref| > {REL_FLOOR:g}) {st['rel']:.3e}")
        print(f"  min live trainable max|dz/dtheta| {st['mindev'][0]:.3e}  ({st['mindev'][1]})")
        print(f"  E/F unused final omegas: max |d| = {st['unused_ef']!r} (exact zero required)")
        print(f"  A-D D-017 final omegas:  max |d| = {st['unused_ad']:.3e} (< {JAC_TOL:g} required)")
        print(f"  tracker totals per jacobian call, (min, max) over evaluations: {tr}")
    elapsed = time.perf_counter() - t0
    print("-" * 74)
    print(f"failures: {len(failures)}")
    print(f"runtime: {elapsed:.2f} s")
    print(LABEL)
    print(f"{sum(results)}/{len(results)} checks passed")
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
