"""
Full-MSE gradient-chain validation: PennyLane vs NumPy reference vs finite
differences, at five deterministic parameter points.

SYNTHETIC, DATA-INDEPENDENT ENGINEERING VALIDATION. Every input, target and
parameter is an abstract number from a seeded NumPy generator. Nothing here
represents or imitates a molecule, a target protein, an inhibitor or an
activity measurement. No research data or scratch files are read or written,
and no network access is made. The script imports repository and PennyLane
modules and reads installed package-version metadata.

WHAT THIS TESTS
---------------
`scripts/test_pennylane_training_diff.py` checks the circuit Jacobian
dz/dtheta. This script checks the complete scalar-loss chain

    circuit outputs z(x_i) -> linear readout v . z + b -> full-batch MSE
    -> gradient w.r.t. (theta, v, b)

for exactly two device/method pairs, each passed explicitly to
`build_qnode()` and never substituted:

    default.qubit    + backprop
    lightning.qubit  + adjoint

The PennyLane gradient comes from `qml.grad` through the whole objective
(autograd interface; an explicit Python loop over samples, NOT native
batching). It is compared with two independent references:

  A. NumPy analytic chain rule: ReferenceCircuit.forward / .jacobian
     (parameter shift) combined with the readout and MSE by hand;
  B. central finite differences of the NumPy loss, h = 1e-6, over every
     parameter in the optimization vector.

No PennyLane value is used to build either reference.

The whole check set is repeated at five parameter points (P0..P4) with the
synthetic batch held fixed, so that only the parameter point varies. Every
point is checked and reported on its own; aggregate maxima are printed as a
summary only and never replace a per-point check.

CONFIGURATION
-------------
architecture     ARCHITECTURES["F_corr_range1_2p"], n_qubits=4, n_layers=2
                 (the configuration of the synthetic smoke test)
batch            B = 6 samples, x ~ U(-pi/2, pi/2)^4          seed SEED_X
(fixed)          y ~ 0.5 * N(0, 1), shape (6,), abstract      seed SEED_Y
parameter point  circuit weights W ~ 0.3 * N(0, 1), shape (2, 4, 3)
                 (all 24 slots drawn; 20 are trainable)       seed POINT_SEEDS[p][0]
                 readout v ~ 0.5 * N(0, 1), shape (4,);
                 then b ~ 0.1 * N(0, 1)                       seed POINT_SEEDS[p][1]
points           P0 = (81003, 81004): the original single point, unchanged.
                 P1..P4 = (81013, 81014) ... (81043, 81044): added later,
                 seeds fixed before the first five-point run.
objective        L = (1/B) sum_i (v . z(x_i) + b - y_i)^2
optimization     theta (20 entries, trainable_indices() order) + v (4) + b
vector           (1) = 25 parameters. The 4 final-layer omega slots of
                 architecture F are not applied by the circuit and are not
                 trainable (D-017, D-042 caveat 7); they are excluded from the
                 vector and checked to have gradient exactly 0.0.
dtype            float64

PREDICTIONS
-----------
PennyLane predictions use the same readout function, `readout()`, that the
objective uses (pennylane.numpy `pnp.dot(v, z) + b`, applied to the QNode
outputs). They are compared with the NumPy reference predictions Z @ v + b.

D-017 (architecture F only)
---------------------------
The final-layer omega slots are not applied by architecture F's circuit. The
zero-gradient checks (NumPy parameter shift and PennyLane dL/domega) are
structural consistency checks of masking and indexing for F: a zero is
expected because the circuit never reads those slots. They do not by
themselves prove, and are not evidence for, the general unobservability of
the final omega in architectures A-D; that evidence is the earlier D-017
work (Phase 8B and test_pennylane_training_diff.py).

TOLERANCES (frozen before the first single-point run; unchanged)
----------------------------------------------------------------
The value, gradient and FD tolerances below are error tolerances and have
not changed. The non-degeneracy floor (last item) is a separate requirement
on the size of the gradient itself; it was raised from 1e-9 to 1e-6 after the
first five-point audit, which made it stricter, not looser.
outputs, predictions, loss (PennyLane vs NumPy)       1e-10 absolute
gradient, PennyLane vs NumPy analytic                 1e-10 absolute
gradient, NumPy analytic vs central FD                1e-7  absolute
    justification: with h = 1e-6 the truncation error is O(h^2 * L''') ~ 1e-12
    and the rounding error is about eps * |L| / h ~ 2e-10 * |L|; |L| is O(1)
    here, so 1e-7 leaves a margin of roughly 500x.
non-degeneracy floor: at every point, every one of the 25 analytic gradient
    coordinates has |g| >= 1e-6 = 10 x the FD error tolerance (no coordinate
    is excluded). With |g| above this floor, a sign or scale error in any
    coordinate exceeds the 1e-7 FD tolerance and cannot pass the FD check.
    This is a requirement on the gradient, not an error tolerance.
Relative errors are reported as supplementary diagnostics only.

TRACKER
-------
qml.Tracker wraps only the qml.grad call, which evaluates the 6 per-sample
circuits. Per point and pair, four separate checks:
  1. requested configuration: qnode.diff_method equals the requested method.
     This confirms the requested configuration only; by itself it is NOT
     evidence of the algorithm PennyLane executed internally.
  2. completeness: 'executions' >= B. The 6 samples give 6 distinct
     circuits, and a complete gradient must execute each at least once.
     This is a lower bound only; exact counts are not hard-coded.
  3. derivative-pass signature: adjoint must report a non-zero
     'derivatives' total (device-side derivative passes); backprop must
     report none (derivatives come from the autograd trace). Zero device
     derivative passes do NOT by themselves rule out parameter shift, which
     also reports none; for backprop only check 4 bears on that.
  4. supporting evidence only: 'executions' < B * 2 * n_trainable = 240.
     Parameter shift would need about B * (2 * n_trainable + 1) = 246.
     The margin is narrow, and Tracker totals depend on PennyLane-internal
     accounting, so this is supporting evidence that no parameter-shift
     fan-out occurred, not proof of the method executed internally.
The Tracker cannot show directly which algorithm ran inside PennyLane.
The exact execution and derivative counts printed in the output are
observations, not assertions; no exact count is checked.

NOT ESTABLISHED
---------------
Gradient evaluations at five fixed parameter points with one fixed batch.
No training, no optimizer steps, no optimizer trajectory, no loss
convergence. No Torch / TorchLayer, no native batching, no shots, noise or
hardware; no other architecture, size, device or method; tested versions
only. Not Phase 6, not a performance result, nothing about D-005 or quantum
advantage (D-015).

Run:  python -I -B scripts/test_pennylane_full_mse_gradient.py
Exit: 0 all checks pass, 1 any check fails, 77 PennyLane, Lightning or a
      required device unavailable (BLOCKED, never a pass).
"""
from __future__ import annotations

import hashlib
import importlib.metadata as md
import pathlib
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.quantum.reference_circuit import ARCHITECTURES, ReferenceCircuit  # noqa: E402
from src.quantum import pennylane_circuit as plc  # noqa: E402

LABEL = "SYNTHETIC, DATA-INDEPENDENT ENGINEERING VALIDATION (no biological data)"

PAIRS = (("default.qubit", "backprop"), ("lightning.qubit", "adjoint"))
ARCH = "F_corr_range1_2p"
N_QUBITS, N_LAYERS, BATCH = 4, 2, 6

SEED_X, SEED_Y = 81001, 81002
# (circuit-weight seed, readout seed) per parameter point. P0 is the original point.
POINT_SEEDS = ((81003, 81004), (81013, 81014), (81023, 81024), (81033, 81034), (81043, 81044))
TARGET_SCALE, WEIGHT_SCALE, READOUT_SCALE, BIAS_SCALE = 0.5, 0.3, 0.5, 0.1

VAL_TOL = 1e-10
GRAD_TOL = 1e-10
FD_H = 1e-6
FD_TOL = 1e-7
NONDEGEN = 1e-6      # gradient-magnitude floor (10 x FD_TOL), not an error tolerance
DTYPE = np.float64


def blocked(msg: str) -> None:
    print("=" * 74)
    print(f"STATUS: BLOCKED -- {msg}")
    print("  The full-MSE gradient chain has NOT been checked.")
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


def check(name: str, ok: bool, detail: str = "") -> bool:
    ok = bool(ok)
    results.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    return ok


def fingerprint(*arrays) -> str:
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.ascontiguousarray(np.asarray(a, dtype=DTYPE)).tobytes())
    return h.hexdigest()[:16]


# ---------------------------------------------------------------------------
# Synthetic problem
# ---------------------------------------------------------------------------
def build_batch():
    X = np.random.default_rng(SEED_X).uniform(-np.pi / 2, np.pi / 2,
                                              size=(BATCH, N_QUBITS)).astype(DTYPE)
    y = (TARGET_SCALE * np.random.default_rng(SEED_Y).standard_normal(BATCH)).astype(DTYPE)
    return X, y


def build_point(spec, seed_w: int, seed_r: int):
    W = (WEIGHT_SCALE * np.random.default_rng(seed_w).standard_normal(spec.weight_shape)).astype(DTYPE)
    rr = np.random.default_rng(seed_r)
    v = (READOUT_SCALE * rr.standard_normal(N_QUBITS)).astype(DTYPE)
    b = DTYPE(BIAS_SCALE * rr.standard_normal())
    return W, v, b


def trainable_mask(spec) -> np.ndarray:
    mask = np.zeros(spec.weight_shape, dtype=bool)
    for idx in spec.trainable_indices():
        mask[idx] = True
    return mask


# ---------------------------------------------------------------------------
# Reference A: NumPy forward + analytic chain rule
# ---------------------------------------------------------------------------
def numpy_loss(spec, X, y, W, v, b) -> float:
    Z = np.stack([spec.forward(x, W) for x in X], axis=0)          # (B, n)
    r = Z @ v + b - y
    return float(np.mean(r * r))


def numpy_reference(spec, X, y, W, v, b):
    """Loss, predictions, outputs and the analytic gradient (theta, v, b).

    r_i = v . z_i + b - y_i,  L = (1/B) sum r_i^2
    dL/dtheta = (2/B) sum_i r_i * (v^T J_i),  J_i = spec.jacobian(x_i, W)
    dL/dv     = (2/B) sum_i r_i * z_i
    dL/db     = (2/B) sum_i r_i
    """
    Z = np.stack([spec.forward(x, W) for x in X], axis=0)
    Js = [spec.jacobian(x, W) for x in X]                          # (n, n_trainable)
    pred = Z @ v + b
    r = pred - y
    g_theta = np.zeros(spec.n_trainable, dtype=DTYPE)
    for i in range(len(X)):
        g_theta += r[i] * (v @ Js[i])
    g_theta *= 2.0 / len(X)
    g_v = (2.0 / len(X)) * (r @ Z)
    g_b = (2.0 / len(X)) * float(np.sum(r))
    return float(np.mean(r * r)), pred, Z, g_theta, g_v, g_b


# ---------------------------------------------------------------------------
# PennyLane: differentiate the whole objective with qml.grad
# ---------------------------------------------------------------------------
def pennylane_eval(spec, X, y, W, v, b, device_name, diff_method):
    qnode = plc.build_qnode(spec, device_name=device_name, diff_method=diff_method)

    def outputs(ww):
        return [pnp.stack(qnode(x, ww)) for x in X]                  # explicit loop

    def readout(vv, bb, z):
        return pnp.dot(vv, z) + bb                                   # PennyLane/autograd readout

    def objective_with_targets(ww, vv, bb):
        total = 0.0
        for i, z in enumerate(outputs(ww)):
            r = readout(vv, bb, z) - y[i]
            total = total + r * r
        return total / len(X)

    # Values (outside the Tracker): outputs once, predictions through the same
    # readout() the objective uses, loss through the objective itself.
    zs = outputs(W)
    Z = np.stack([np.asarray(z, dtype=DTYPE) for z in zs], axis=0)
    pred = np.array([float(readout(v, b, z)) for z in zs], dtype=DTYPE)
    loss = float(objective_with_targets(W, v, b))

    wt = pnp.array(W, requires_grad=True)
    vt = pnp.array(v, requires_grad=True)
    bt = pnp.array(b, requires_grad=True)
    with qml.Tracker(qnode.device) as tracker:
        gW, gv, gb = qml.grad(objective_with_targets, argnums=[0, 1, 2])(wt, vt, bt)
    return (qnode, Z, pred, loss, np.asarray(gW, dtype=DTYPE),
            np.asarray(gv, dtype=DTYPE), float(gb), dict(tracker.totals))


def run_point(p, spec, X, y, mask, tidx, final_omegas, n_tr, n_opt):
    """All checks at parameter point p. Returns a dict of metrics for reporting."""
    seed_w, seed_r = POINT_SEEDS[p]
    W, v, b = build_point(spec, seed_w, seed_r)
    P = f"P{p}"
    print("-" * 74)
    print(f"{P}: seeds W={seed_w}, readout={seed_r}")
    m = {"point": P}

    # --- Reference A ----------------------------------------------------------
    L_np, pred_np, Z_np, gth_np, gv_np, gb_np = numpy_reference(spec, X, y, W, v, b)
    g_np = np.concatenate([gth_np, gv_np, [gb_np]])
    m["L_np"] = L_np
    print(f"       {P} NumPy reference loss {L_np:.12e}")

    # --- Reference B: central FD of the NumPy loss ------------------------------
    def loss_vec(pv):
        Wp = W.copy()
        Wp[mask] = pv[:n_tr]                                        # trainable_indices order
        return numpy_loss(spec, X, y, Wp, pv[n_tr:n_tr + N_QUBITS], pv[-1])

    p0 = np.concatenate([W[mask], v, [b]]).astype(DTYPE)
    d0 = abs(loss_vec(p0) - L_np)
    check(f"{P} packed {p0.size}-vector reproduces the reference loss",
          p0.size == n_opt and d0 == 0.0, f"size {p0.size}, diff {d0:.1e}")
    g_fd = np.empty_like(p0)
    for k in range(p0.size):
        pp, pm = p0.copy(), p0.copy()
        pp[k] += FD_H
        pm[k] -= FD_H
        g_fd[k] = (loss_vec(pp) - loss_vec(pm)) / (2.0 * FD_H)
    e_fd = float(np.max(np.abs(g_np - g_fd)))
    k_fd = int(np.argmax(np.abs(g_np - g_fd)))
    rel_fd = float(np.max(np.abs(g_np - g_fd) / np.maximum(np.abs(g_np), 1e-300)))
    check(f"{P} NumPy analytic vs central FD, all {n_opt} parameters, max abs err < {FD_TOL:g}",
          g_np.shape == (n_opt,) and bool(np.all(np.isfinite(g_np)))
          and bool(np.all(np.isfinite(g_fd))) and e_fd < FD_TOL,
          f"max abs {e_fd:.3e} (coordinate {k_fd}), max rel {rel_fd:.3e}")
    m["e_fd"] = e_fd

    amin = float(np.min(np.abs(g_np)))
    kmin = int(np.argmin(np.abs(g_np)))
    check(f"{P} non-degeneracy floor: every one of the {n_opt} gradient coordinates "
          f"|g| >= {NONDEGEN:g} (= {NONDEGEN / FD_TOL:g} x FD tolerance)",
          amin >= NONDEGEN,
          f"min |g| {amin:.3e} at coordinate {kmin}, max |g| {np.max(np.abs(g_np)):.3e}")
    m["amin"], m["kmin"] = amin, kmin

    # NumPy side of the unused-slot check (parameter shift on the omitted slots)
    ps_unused = max(float(np.max(np.abs(spec.grad_observables(x, W, idx))))
                    for x in X for idx in final_omegas)
    check(f"{P} D-017 structural consistency (F): NumPy dz/domega_final exactly 0.0 "
          f"for every sample", ps_unused == 0.0,
          f"max {ps_unused!r}")
    m["d017_np"] = ps_unused

    # Readout-order sensitivity: a reversed observable order must be detectable.
    rev = float(np.max(np.abs(Z_np - Z_np[:, ::-1])))
    check(f"{P} observable order is testable (reversed order differs by > 1e-6)", rev > 1e-6,
          f"max |z - reversed(z)| {rev:.3e}")

    m["fp_numpy"] = fingerprint([L_np], g_np)
    m["fp_fd"] = fingerprint(g_fd)

    # --- PennyLane, per pair ------------------------------------------------------
    per_pair = {}
    for dn, dm in PAIRS:
        tag = f"{P} [{dm}/{dn}]"
        try:
            qnode, Z_pl, pred_pl, L_pl, gW, gv, gb, trk = pennylane_eval(spec, X, y, W, v, b, dn, dm)
        except Exception as exc:
            check(f"{tag} evaluation", False, f"{type(exc).__name__}: {exc}")
            continue
        execs = int(trk.get("executions", 0))
        derivs = int(trk.get("derivatives", 0))
        m[f"{dm}_trk"] = (execs, derivs)
        check(f"{tag} requested diff_method (configuration only, not evidence of execution)",
              qnode.diff_method == dm, f"qnode.diff_method={qnode.diff_method!r}")
        check(f"{tag} tracker completeness: executions >= B={BATCH}",
              execs >= BATCH, f"executions={execs}")
        if dm == "adjoint":
            check(f"{tag} tracker derivative passes reported (derivatives > 0)",
                  derivs > 0, f"derivatives={derivs}")
        else:
            check(f"{tag} tracker no device derivative passes (derivatives == 0; "
              f"does not by itself exclude parameter shift)",
                  derivs == 0, f"derivatives={derivs}")
        check(f"{tag} tracker (supporting) executions < {BATCH * 2 * n_tr}, "
              f"below parameter-shift fan-out",
              execs < BATCH * 2 * n_tr, f"tracker={trk}")

        e_z = float(np.max(np.abs(Z_pl - Z_np))) if Z_pl.shape == Z_np.shape else float("inf")
        check(f"{tag} per-sample outputs (q-ordered) within {VAL_TOL:g}",
              Z_pl.shape == Z_np.shape and bool(np.all(np.isfinite(Z_pl))) and e_z < VAL_TOL,
              f"shape {Z_pl.shape}, max err {e_z:.3e}")
        e_p = float(np.max(np.abs(pred_pl - pred_np))) if pred_pl.shape == pred_np.shape else float("inf")
        check(f"{tag} scalar predictions via PennyLane readout (pnp.dot) within {VAL_TOL:g}",
              pred_pl.shape == pred_np.shape and bool(np.all(np.isfinite(pred_pl))) and e_p < VAL_TOL,
              f"max err {e_p:.3e}")
        e_l = abs(L_pl - L_np)
        check(f"{tag} full-batch MSE within {VAL_TOL:g}", e_l < VAL_TOL,
              f"PL {L_pl:.12e}, NumPy {L_np:.12e}, diff {e_l:.3e}")
        m[f"{dm}_ez"], m[f"{dm}_ep"], m[f"{dm}_el"] = e_z, e_p, e_l

        shape_ok = gW.shape == spec.weight_shape and gv.shape == (N_QUBITS,)
        g_pl = (np.concatenate([np.array([gW[i] for i in tidx]), gv, [gb]])
                if shape_ok else np.empty(0))
        packed_ok = shape_ok and g_pl.shape == (n_opt,) and bool(np.all(np.isfinite(g_pl)))
        check(f"{tag} packed gradient has exactly {n_opt} finite coordinates "
              f"(gW {spec.weight_shape}, gv ({N_QUBITS},), scalar b)",
              packed_ok, f"gW {gW.shape}, gv {gv.shape}, packed {g_pl.shape}")
        if not packed_ok:
            for c in ("unused omegas", "gradient vs NumPy", "gradient vs FD"):
                check(f"{tag} {c}", False, "NOT EVALUABLE: invalid gradient")
            continue

        un = float(np.max(np.abs(gW[~mask])))
        check(f"{tag} D-017 structural consistency (F): dL/domega_final exactly 0.0 "
              f"({len(final_omegas)} unused slots)",
              un == 0.0, f"max {un!r}")
        e_g = float(np.max(np.abs(g_pl - g_np)))
        k_g = int(np.argmax(np.abs(g_pl - g_np)))
        rel_g = float(np.max(np.abs(g_pl - g_np) / np.maximum(np.abs(g_np), 1e-300)))
        check(f"{tag} full gradient vs NumPy analytic ({n_opt} params) within {GRAD_TOL:g}",
              e_g < GRAD_TOL, f"max abs {e_g:.3e} (coordinate {k_g}), max rel {rel_g:.3e}")
        e_gf = float(np.max(np.abs(g_pl - g_fd)))
        check(f"{tag} full gradient vs central FD within {FD_TOL:g}", e_gf < FD_TOL,
              f"max abs {e_gf:.3e}")
        parts = (f"theta {np.max(np.abs(g_pl[:n_tr] - gth_np)):.3e}, "
                 f"v {np.max(np.abs(g_pl[n_tr:-1] - gv_np)):.3e}, "
                 f"b {abs(g_pl[-1] - gb_np):.3e}")
        print(f"       {tag} per-block max abs error vs NumPy: {parts}")
        m[f"{dm}_eg"], m[f"{dm}_relg"], m[f"{dm}_egf"], m[f"{dm}_un"] = e_g, rel_g, e_gf, un
        m[f"fp_{dm}"] = fingerprint([L_pl], g_pl)
        per_pair[dm] = (Z_pl, L_pl, g_pl)

    if len(per_pair) == 2:
        (Zb, Lb, gb_), (Za, La, ga) = per_pair["backprop"], per_pair["adjoint"]
        d = max(float(np.max(np.abs(Zb - Za))), abs(Lb - La), float(np.max(np.abs(gb_ - ga))))
        check(f"{P} backprop vs adjoint: outputs, loss and gradient agree within {GRAD_TOL:g}",
              d < GRAD_TOL, f"max diff {d:.3e}")
        m["d_pair"] = d
    else:
        check(f"{P} backprop vs adjoint agree", False, "NOT EVALUABLE: a pair failed")
    return m


def main() -> int:
    t0 = time.perf_counter()
    print("=" * 74)
    print(LABEL)
    print("Full-MSE gradient chain: PennyLane vs NumPy analytic vs finite differences")
    print(f"{len(POINT_SEEDS)} parameter points, one fixed synthetic batch")
    print("=" * 74)
    print(f"python {sys.version.split()[0]}  numpy {np.__version__}  "
          f"pennylane {qml.version()}  pennylane_lightning {LIGHTNING_VERSION}")
    spec = ReferenceCircuit(N_QUBITS, N_LAYERS, **ARCHITECTURES[ARCH])
    tidx = spec.trainable_indices()
    mask = trainable_mask(spec)
    n_tr = spec.n_trainable
    n_opt = n_tr + N_QUBITS + 1
    print(f"arch {ARCH} n={N_QUBITS} L={N_LAYERS}  batch B={BATCH}  "
          f"trainable circuit params {n_tr}  readout {N_QUBITS}+1  optimization vector {n_opt}")
    print(f"pairs: {', '.join(f'{d}+{m}' for d, m in PAIRS)}")
    print(f"points: {', '.join(f'P{i}={s}' for i, s in enumerate(POINT_SEEDS))}")
    print(f"tolerances (frozen): values {VAL_TOL:g}, PL-vs-NumPy gradient {GRAD_TOL:g}, "
          f"FD h={FD_H:g} tol {FD_TOL:g}, non-degenerate {NONDEGEN:g}")
    print("-" * 74)

    # --- point-independent checks ---------------------------------------------------
    final_omegas = [(N_LAYERS - 1, q, 2) for q in range(N_QUBITS)]
    unused = sorted(tuple(int(i) for i in t) for t in np.argwhere(~mask))
    n_expect = 3 * N_QUBITS * N_LAYERS - N_QUBITS
    check(f"D-017: trainable count is 3nL - n = {n_expect}, unused slots are exactly the final omegas",
          n_tr == n_expect and unused == final_omegas,
          f"n_trainable={n_tr}, unused={unused}")
    order_ok = [tuple(int(i) for i in t) for t in np.argwhere(mask)] == list(tidx)
    check("parameter ordering: W[mask] row-major order == trainable_indices()", order_ok)

    X, y = build_batch()
    check("synthetic batch: more than one distinct sample",
          BATCH > 1 and len({tuple(r) for r in X}) == BATCH, f"B={BATCH}")
    check(f"{len(POINT_SEEDS)} distinct parameter-point seeds",
          len(set(POINT_SEEDS)) == len(POINT_SEEDS)
          and len({s for pair in POINT_SEEDS for s in pair}) == 2 * len(POINT_SEEDS))

    metrics = [run_point(p, spec, X, y, mask, tidx, final_omegas, n_tr, n_opt)
               for p in range(len(POINT_SEEDS))]

    # --- per-point summary (reporting only; every point was checked above) -----------
    print("-" * 74)
    print("PER-POINT SUMMARY (each point checked independently above)")
    nan = float("nan")
    for m in metrics:
        print(f"{m['point']}: NumPy loss {m['L_np']:.12e}  NumPy-vs-FD {m['e_fd']:.3e}  "
              f"min |g| {m['amin']:.3e} (coord {m['kmin']})  D-017 NumPy {m['d017_np']!r}  "
              f"pair diff {m.get('d_pair', nan):.3e}")
        for _, dm in PAIRS:
            ex, dv = m.get(f"{dm}_trk", (-1, -1))
            print(f"    {dm:8s} out {m.get(f'{dm}_ez', nan):.3e}  pred {m.get(f'{dm}_ep', nan):.3e}  "
                  f"loss {m.get(f'{dm}_el', nan):.3e}  grad abs {m.get(f'{dm}_eg', nan):.3e} "
                  f"rel {m.get(f'{dm}_relg', nan):.3e}  vsFD {m.get(f'{dm}_egf', nan):.3e}  "
                  f"exec {ex} deriv {dv}  D-017 PL {m.get(f'{dm}_un', nan)!r}")
    print("AGGREGATE MAXIMA OVER ALL POINTS (summary only, not a pass criterion)")

    def agg(key):
        vals = [m[key] for m in metrics if key in m]
        return (max(vals) if len(vals) == len(metrics) else nan), len(vals)

    print(f"    NumPy-vs-FD {agg('e_fd')[0]:.3e}   min over points of min |g| "
          f"{min(m['amin'] for m in metrics):.3e}   pair diff {agg('d_pair')[0]:.3e}")
    for _, dm in PAIRS:
        print(f"    {dm:8s} out {agg(f'{dm}_ez')[0]:.3e}  pred {agg(f'{dm}_ep')[0]:.3e}  "
              f"loss {agg(f'{dm}_el')[0]:.3e}  grad abs {agg(f'{dm}_eg')[0]:.3e} "
              f"rel {agg(f'{dm}_relg')[0]:.3e}  vsFD {agg(f'{dm}_egf')[0]:.3e}  "
              f"(points with results: {agg(f'{dm}_eg')[1]}/{len(metrics)})")
    for m in metrics:
        fps = "  ".join(f"{k[3:]} {m[k]}" for k in ("fp_numpy", "fp_fd", "fp_backprop", "fp_adjoint")
                        if k in m)
        print(f"fingerprint {m['point']} sha256[:16]  {fps}")
    print("fingerprints cover: numpy/backprop/adjoint = [loss] + 25-coordinate gradient; "
          "fd = 25-coordinate FD gradient only. Outputs and predictions are not fingerprinted.")
    elapsed = time.perf_counter() - t0
    print(f"runtime: {elapsed:.2f} s")
    print(LABEL)
    print(f"{sum(results)}/{len(results)} checks passed")
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
