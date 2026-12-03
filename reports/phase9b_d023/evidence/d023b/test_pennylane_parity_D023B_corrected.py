"""
Cross-validation of the NumPy reference circuit against PennyLane.

THIS TEST IS CONDITIONAL. If PennyLane is not installed it reports BLOCKED and
exits with code 77 (a conventional "skipped" code). It must never be reported
as a pass in that case: the project may not claim cross-validation against
PennyLane until this script has actually run and printed PASS.

Acceptance tolerance: 1e-10 for ideal noiseless statevector calculations.
Relaxing it requires a documented numerical justification.

Compared, as required by the Phase 8B brief:
  1. measurement vectors
  2. individual parameter gradients
  3. full-readout gradients

Run:  python3 -I scripts/test_pennylane_parity.py

----------------------------------------------------------------------------
D-023B CORRECTED COPY -- NOT THE PROJECT'S ORIGINAL TEST.
Original: scripts/test_pennylane_parity.py (SHA-256 d39ae7ff...e746491),
left unmodified. Changes in this copy, and nothing else:
  (a) project root is passed as argv[1] (this copy lives outside the project);
  (b) the Jacobian is taken w.r.t. a trainable pennylane.numpy tensor and the
      QNode's list output is stacked with pnp.stack, so autograd traces it
      (D-023A: the original expression returned a (0,) array for plain w, and
      all-zeros for trainable w wrapped in np.array);
  (c) guards: Jacobian shape, finiteness, non-zero, full-array diff, and a
      zero-pattern check against D-017 (final-layer omega unobservable);
  (d) optional argv[2]: path for a JSON record of per-configuration results.
Circuits, inputs, RNG seed and draw order, tolerance and the four original
comparisons are unchanged.
----------------------------------------------------------------------------
"""
import json
import pathlib
import sys

import numpy as np

PROJECT_ROOT = pathlib.Path(sys.argv[1]).resolve()                  # D-023B (a)
RESULTS_JSON = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else None
sys.path.insert(0, str(PROJECT_ROOT))

from src.quantum.reference_circuit import ARCHITECTURES, ReferenceCircuit  # noqa: E402
from src.quantum import pennylane_circuit as plc  # noqa: E402

TOL = 1e-10

if not plc.HAVE_PENNYLANE:
    print("=" * 70)
    print("STATUS: BLOCKED -- PennyLane is not installed in this environment.")
    print(f"  import error: {plc.IMPORT_ERROR}")
    print()
    print("  The NumPy reference circuit has NOT been cross-validated against")
    print("  PennyLane. Do not state anywhere that it has.")
    print()
    print("  To unblock: build the environment from environment.yml, then")
    print("  re-run this script. It compares measurement vectors, individual")
    print("  parameter gradients and full-readout gradients at tol=1e-10.")
    print("=" * 70)
    sys.exit(77)

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


import pennylane as qml  # noqa: E402
from pennylane import numpy as pnp  # noqa: E402   D-023B (b)

print("D-023B CORRECTED COPY -- results belong to this copy only, not to the original test")
print(f"PennyLane {qml.version()}  device: {plc.preferred_device_name()}")
rng = np.random.default_rng(31337)
records = []                                                          # D-023B (d)

for name, arch in ARCHITECTURES.items():
    for n, L in ((4, 1), (4, 2), (5, 3), (6, 2)):
        spec = ReferenceCircuit(n, L, **arch)
        qnode = plc.build_qnode(spec)
        x = rng.uniform(-np.pi / 2, np.pi / 2, n)
        w = rng.uniform(0, 2 * np.pi, spec.weight_shape)
        ro = rng.standard_normal(n)
        tag = f"{name} n={n} L={L}"
        rec = {"config": tag, "arch": name, "n": n, "L": L, "device": qnode.device.name}
        n_before = len(results)

        # 1. measurement vectors
        z_np = spec.forward(x, w)
        z_pl = np.array(qnode(x, w), dtype=float).reshape(-1)
        check(f"{name} n={n} L={L}: measurement vector",
              np.max(np.abs(z_np - z_pl)) < TOL,
              f"max err {np.max(np.abs(z_np - z_pl)):.2e}")
        rec["meas_max_err"] = float(np.max(np.abs(z_np - z_pl)))
        rec["meas_pass"] = results[-1]

        # 2. individual parameter gradients (d z_i / d theta_p)
        # D-023B (b): trainable tensor + autograd-aware stacking. Same x, same w values.
        wt = pnp.array(w, requires_grad=True)
        jac_pl = np.asarray(qml.jacobian(lambda ww: pnp.stack(qnode(x, ww)))(wt))

        # D-023B (c) guards ------------------------------------------------
        exp_shape = (n,) + spec.weight_shape                       # (n, L, n, 3)
        shape_ok = jac_pl.shape == exp_shape
        check(f"{tag}: GUARD jacobian shape == {exp_shape}", shape_ok, f"got {jac_pl.shape}")
        finite_ok = shape_ok and bool(np.all(np.isfinite(jac_pl)))
        check(f"{tag}: GUARD jacobian finite", finite_ok)
        jmax = float(np.max(np.abs(jac_pl))) if jac_pl.size else 0.0
        check(f"{tag}: GUARD max|jac_pl| > 0", finite_ok and jmax > TOL, f"max|jac_pl| {jmax:.3e}")
        rec.update(jac_shape=list(jac_pl.shape), jac_max_abs=jmax)
        if not (shape_ok and finite_ok and jmax > TOL):
            # Dependent comparisons cannot be evaluated on an invalid Jacobian:
            # recorded as FAIL, never skipped.
            for c in ("per-parameter gradients", "full-readout gradient",
                      "full-array jacobian diff", "zero pattern vs D-017"):
                check(f"{tag}: {c}", False, "NOT EVALUABLE: invalid Jacobian")
            rec["all_pass"] = False
            records.append(rec)
            continue

        # Reference Jacobian over EVERY weight slot, same (i, l, q, k) layout.
        jac_ref = np.zeros(exp_shape)
        for l in range(L):
            for q in range(n):
                for k in range(3):
                    jac_ref[:, l, q, k] = spec.grad_observables(x, w, (l, q, k))
        full_diff = float(np.max(np.abs(jac_pl - jac_ref)))
        check(f"{tag}: full-array jacobian diff (all {jac_pl.size} entries)",
              full_diff < TOL, f"max|jac_pl - jac_ref| {full_diff:.2e}")
        rec["jac_full_max_diff"] = full_diff

        # Per-(l, q, k) group magnitudes; zero pattern must equal the D-017
        # prediction {(L-1, q, 2)} (final-layer omega unobservable for every
        # variant; for rz_ry that slot is not applied at all), in BOTH
        # implementations. Any other all-zero group is a failure to investigate.
        grp_pl = np.max(np.abs(jac_pl), axis=0)        # (L, n, 3)
        grp_ref = np.max(np.abs(jac_ref), axis=0)
        zeros_pl = {tuple(int(v) for v in t) for t in np.argwhere(grp_pl <= TOL)}
        zeros_ref = {tuple(int(v) for v in t) for t in np.argwhere(grp_ref <= TOL)}
        expected_zero = {(L - 1, q, 2) for q in range(n)}
        zp_ok = zeros_pl == expected_zero and zeros_ref == expected_zero
        check(f"{tag}: zero pattern vs D-017", zp_ok,
              f"PL zero groups {sorted(zeros_pl)}; ref zero groups {sorted(zeros_ref)}")
        active = [t for t in np.ndindex(L, n, 3) if t not in expected_zero]
        min_active = float(min(grp_pl[t] for t in active))
        rec.update(zero_groups_pl=sorted(zeros_pl), zero_groups_ref=sorted(zeros_ref),
                   min_active_group_max_abs=min_active,
                   group_max_abs_pl={f"{l},{q},{k}": float(grp_pl[l, q, k])
                                     for l, q, k in np.ndindex(L, n, 3)})
        # -------------------------------------------------------------------
        worst = 0.0
        for j, idx in enumerate(spec.trainable_indices()):
            g_np = spec.grad_observables(x, w, idx)
            g_pl = jac_pl[(slice(None),) + idx]
            worst = max(worst, float(np.max(np.abs(g_np - g_pl))))
        check(f"{name} n={n} L={L}: per-parameter gradients",
              worst < TOL, f"max err {worst:.2e}")
        rec["per_param_worst_err"] = worst
        rec["n_trainable"] = len(spec.trainable_indices())

        # 3. full-readout gradient (d (w . z) / d theta_p)
        g_np = spec.readout_gradient(x, w, ro)
        g_pl = np.array([np.dot(ro, jac_pl[(slice(None),) + idx])
                         for idx in spec.trainable_indices()])
        check(f"{name} n={n} L={L}: full-readout gradient",
              np.max(np.abs(g_np - g_pl)) < TOL,
              f"max err {np.max(np.abs(g_np - g_pl)):.2e}")
        rec["readout_max_err"] = float(np.max(np.abs(g_np - g_pl)))

        # 4. parameters the NumPy model declares untrainable must be
        #    untrainable in PennyLane too (final omegas under rz_ry).
        #    Logic unchanged; it now runs on a Jacobian already verified
        #    non-zero (GUARD above), and the active parameters are checked
        #    non-zero so the inertness result is not trivial.
        if spec.final_rot == "rz_ry":
            dead = np.max(np.abs(jac_pl[:, L - 1, :, 2]))
            check(f"{name} n={n} L={L}: dropped final omegas inert in PennyLane",
                  dead < TOL, f"max |grad| {dead:.2e}")
            act_min = float(min(np.max(np.abs(jac_pl[(slice(None),) + idx]))
                                for idx in spec.trainable_indices()))
            check(f"{tag}: GUARD every trainable parameter has non-zero gradient",
                  act_min > TOL, f"min over trainable of max|grad| {act_min:.3e}")
            rec.update(dead_omega_max_abs=float(dead), trainable_min_max_abs=act_min)

        rec["all_pass"] = all(results[n_before:])
        rec["n_checks"] = len(results) - n_before
        records.append(rec)
        print(f"    -> {tag}: jac shape {jac_pl.shape}, max|jac_pl| {jmax:.3e}, "
              f"max|jac_pl - jac_ref| {full_diff:.2e}, min active group {min_active:.3e}")

print(f"\n{sum(results)}/{len(results)} checks passed")
print(f"configurations: {len(records)}; all-pass configurations: {sum(r['all_pass'] for r in records)}")
if RESULTS_JSON is not None:
    RESULTS_JSON.write_text(json.dumps({"pennylane": qml.version(), "numpy": np.__version__,
                                        "python": sys.version.split()[0], "tol": TOL,
                                        "checks_passed": sum(results), "checks_total": len(results),
                                        "configs": records}, indent=1, sort_keys=True))
sys.exit(0 if all(results) else 1)
