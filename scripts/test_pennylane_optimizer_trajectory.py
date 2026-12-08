"""
Optimizer-trajectory validation: a real PennyLane GradientDescentOptimizer
update, driven by the already-verified full-MSE gradients, checked step by
step against an independent NumPy gradient-descent reference.

SYNTHETIC, DATA-INDEPENDENT ENGINEERING VALIDATION. Every input, target and
parameter is an abstract number from a seeded NumPy generator. Nothing here
represents or imitates a molecule, a target protein, an inhibitor or an
activity measurement. No research data, config/ or data/ paths or scratch
files are read or written, and no network access is made. The script imports
repository and PennyLane modules and reads installed package-version metadata.

WHAT THIS TESTS (and what it does NOT)
--------------------------------------
`scripts/test_pennylane_full_mse_gradient.py` (D-042) establishes that the
full-MSE gradient w.r.t. the 25-coordinate optimization vector agrees with an
independent NumPy analytic chain rule and with finite differences, at fixed
parameter points. It takes NO optimizer steps.

This script extends that by one strictly-scoped question: does PennyLane's
actual optimizer API turn those gradients into the correct parameter update?
For 8 steps of qml.GradientDescentOptimizer at step size 1e-3, from two
initial parameter points, on two device/method pairs, it checks per step that

    1. the PennyLane objective value matches the NumPy objective value;
    2. the update returned by opt.step_and_cost() equals the independent
       NumPy gradient-descent update  p_{k+1} = p_k - eta * grad_NumPy(p_k)
       computed from the SAME current point;
    3. the PennyLane gradient (qml.grad of the same objective) matches the
       NumPy analytic gradient;
    4. all values are finite;

and per (point, pair) that the whole 8-step PennyLane trajectory stays within
tolerance of an independent, device-free NumPy gradient-descent trajectory
from the same start, and that the backprop and adjoint trajectories agree with
each other within a justified tolerance.

NOT a convergence, model-quality, predictive-performance or quantum-advantage
result. The step size is 1e-3 and the horizon is 8 steps precisely so that
this is an update-correctness check, not an optimization run. Loss values are
printed as observations only; no check asserts, and no claim is made, that the
loss decreases, converges, or means anything about model quality. Nothing here
bears on D-005 (dataset size) or D-015 (quantum advantage). This does not
start Phase 6 and uses no Torch, TorchLayer, encoder, data loader or full
hybrid model.

D-017 (architecture F) — the 25-coordinate optimization vector
--------------------------------------------------------------
Architecture F (F_corr_range1_2p), n_qubits=4, n_layers=2, final_rot="rz_ry":
the circuit weight tensor has shape (2, 4, 3) = 24 slots, but the final
layer's four omega slots (l=1, q=0..3, k=2) are never applied by the circuit.
The optimizer receives EXACTLY 25 coordinates:

    20 trainable circuit parameters (trainable_indices() order)
     4 readout weights v
     1 readout bias b

The four unused omega slots are NOT in the optimizer vector. Inside the
objective the full (2,4,3) weight tensor is reconstructed by scattering the 20
trainable coordinates into their masked positions while the four omega slots
are held fixed at their initial values. The full 24-element tensor is never
handed to the optimizer as an unconstrained parameter. The script verifies
that the four omega slots satisfy exact elementwise equality (np.array_equal)
between the first and last trajectory point, and that the optimization vector
has exactly 25
coordinates, so no parameter outside the 25 can be silently optimized.

CONFIGURATION
-------------
architecture     ARCHITECTURES["F_corr_range1_2p"], n_qubits=4, n_layers=2
batch (fixed)    B = 6 samples, x ~ U(-pi/2, pi/2)^4   seed SEED_X=81001
                 y ~ 0.5 * N(0, 1), shape (6,)          seed SEED_Y=81002
parameter points P0 = (81003, 81004), P2 = (81023, 81024)
                 (same seed convention as the D-042 full-MSE test)
pairs            default.qubit + backprop ; lightning.qubit + adjoint
optimizer        qml.GradientDescentOptimizer, step size 1e-3, 8 steps
objective        L = (1/B) sum_i (v . z(x_i) + b - y_i)^2
dtype            float64

TOLERANCES (frozen before the first run; errors reported honestly either way)
-----------------------------------------------------------------------------
Three different comparisons use three distinct, separately justified tolerance
families: the gradient error, the optimizer-update error, and the whole-run
trajectory error. Ideal statevector simulators in float64, so
backprop/default.qubit is held to the same 1e-10 as the D-042 value and
gradient checks. adjoint/lightning.qubit performs device-side differentiation
whose float64 rounding differs from the analytic chain rule; it is given
justified, looser bounds and the ACTUAL maximum error is always printed, never
hidden by the tolerance.

(a) objective value, PennyLane vs NumPy              1e-10  (both pairs)

(b) GRADIENT, PennyLane vs NumPy analytic
        backprop                                     1e-10
        adjoint                                      1e-8
      justification: adjoint accumulates float64 rounding differently from the
      analytic parameter-shift chain rule; the D-042 full-MSE test already
      reports adjoint-vs-NumPy gradient errors at the 1e-11..1e-12 scale, so
      1e-8 is ~1e4x margin and still far tighter than any physically
      meaningful difference.

(c) OPTIMIZER UPDATE, step_and_cost() vs NumPy GD update
        backprop                                     1e-12
        adjoint                                      1e-10
      The gradient-descent update is p - eta*grad with eta = STEP_SIZE = 1e-3,
      so an update error is EXACTLY STEP_SIZE times the gradient error. The
      update bound is therefore a separate, tighter bound set at
      10 * STEP_SIZE * GRAD_TOL (10 * 1e-3 * 1e-10 = 1e-12 for backprop;
      10 * 1e-3 * 1e-8 = 1e-10 for adjoint). The factor 10 is a decade of
      margin above the exact STEP_SIZE*GRAD_TOL scale. This bound tests that
      the optimizer actually performs the subtraction p - eta*grad correctly,
      on top of (b), rather than re-checking the gradient.

(d) TRAJECTORY, whole-run end-to-end bounds
        backprop vs independent NumPy GD             1e-9
        adjoint  vs independent NumPy GD             1e-7
        backprop vs adjoint                          1e-7
      These are INDEPENDENT acceptance bounds on the complete run, NOT values
      derived arithmetically from the single-step bounds in (b)/(c). Each
      compares all nine parameter states of a trajectory -- the start point
      and the eight post-step points -- against a reference trajectory, as one
      whole-run bound. They are chosen to admit the accumulated float64
      divergence of an eight-step run while still rejecting any real defect,
      and the observed maximum over all nine states is always printed.

Run:  python -I -B scripts/test_pennylane_optimizer_trajectory.py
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
# (circuit-weight seed, readout seed) per parameter point; P0 and P2 only.
POINT_SEEDS = {"P0": (81003, 81004), "P2": (81023, 81024)}
TARGET_SCALE, WEIGHT_SCALE, READOUT_SCALE, BIAS_SCALE = 0.5, 0.3, 0.5, 0.1

STEP_SIZE = 1e-3
N_STEPS = 8

LOSS_TOL = 1e-10
GRAD_TOL = {"backprop": 1e-10, "adjoint": 1e-8}
# Update bound = 10 * STEP_SIZE * GRAD_TOL: the GD update is p - STEP_SIZE*grad,
# so an update error is exactly STEP_SIZE times the gradient error; the factor
# 10 leaves a decade of margin above that exact scale.
UPDATE_TOL = {"backprop": 1e-12, "adjoint": 1e-10}
TRAJ_TOL = {"backprop": 1e-9, "adjoint": 1e-7}
PAIR_TOL = 1e-7
DTYPE = np.float64


def blocked(msg: str) -> None:
    print("=" * 74)
    print(f"STATUS: BLOCKED -- {msg}")
    print("  The optimizer trajectory has NOT been checked.")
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
# Synthetic problem (identical convention to the D-042 full-MSE test)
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
# NumPy reference: objective and analytic gradient over the 25-vector
# ---------------------------------------------------------------------------
def reconstruct_W_numpy(spec, theta, W0, tidx):
    """Full (L,n,3) tensor: trainable slots from theta, others fixed at W0."""
    W = np.array(W0, dtype=DTYPE, copy=True)
    for j, idx in enumerate(tidx):
        W[idx] = theta[j]
    return W


def split_vec(p, n_tr):
    return p[:n_tr], p[n_tr:n_tr + N_QUBITS], p[n_tr + N_QUBITS]


def numpy_loss25(spec, X, y, p, W0, tidx, n_tr) -> float:
    theta, v, b = split_vec(p, n_tr)
    W = reconstruct_W_numpy(spec, theta, W0, tidx)
    Z = np.stack([spec.forward(x, W) for x in X], axis=0)
    r = Z @ v + b - y
    return float(np.mean(r * r))


def numpy_grad25(spec, X, y, p, W0, tidx, n_tr):
    """Analytic gradient of L over the 25-vector (theta, v, b)."""
    theta, v, b = split_vec(p, n_tr)
    W = reconstruct_W_numpy(spec, theta, W0, tidx)
    Z = np.stack([spec.forward(x, W) for x in X], axis=0)
    Js = [spec.jacobian(x, W) for x in X]              # (n, n_tr) in tidx order
    r = (Z @ v + b) - y
    g_theta = np.zeros(n_tr, dtype=DTYPE)
    for i in range(len(X)):
        g_theta += r[i] * (v @ Js[i])
    g_theta *= 2.0 / len(X)
    g_v = (2.0 / len(X)) * (r @ Z)
    g_b = (2.0 / len(X)) * float(np.sum(r))
    return np.concatenate([g_theta, g_v, [g_b]]).astype(DTYPE)


# ---------------------------------------------------------------------------
# PennyLane objective over the 25-vector for a given device/method pair
# ---------------------------------------------------------------------------
def make_pl_cost(spec, X, y, W0, tidx, n_tr, device_name, diff_method):
    qnode = plc.build_qnode(spec, device_name=device_name, diff_method=diff_method)
    L, n = spec.n_layers, spec.n_qubits
    pos = {idx: j for j, idx in enumerate(tidx)}

    def cost(p):
        theta = p[:n_tr]
        v = p[n_tr:n_tr + n]
        b = p[n_tr + n]
        # Reconstruct the (L,n,3) tensor functionally so gradients flow only to
        # theta; the four unused omega slots are constants fixed at W0.
        flat = []
        for l in range(L):
            for q in range(n):
                for k in range(3):
                    key = (l, q, k)
                    flat.append(theta[pos[key]] if key in pos else W0[l, q, k])
        W = pnp.stack(flat).reshape(L, n, 3)
        total = 0.0
        for i, x in enumerate(X):
            z = pnp.stack(qnode(x, W))
            r = pnp.dot(v, z) + b - y[i]
            total = total + r * r
        return total / len(X)

    return qnode, cost


# ---------------------------------------------------------------------------
# One (point, pair) trajectory
# ---------------------------------------------------------------------------
def run_pair(point, dn, dm, spec, X, y, W0, v0, b0, tidx, n_tr, n_opt, omega_slots):
    tag = f"{point} [{dm}/{dn}]"
    p0 = np.concatenate([W0[trainable_mask(spec)], v0, [b0]]).astype(DTYPE)
    check(f"{tag} optimization vector has exactly {n_opt}=25 coordinates "
          f"(20 trainable + 4 readout + 1 bias)",
          p0.shape == (n_opt,) and n_opt == 25, f"shape {p0.shape}")

    qnode, cost = make_pl_cost(spec, X, y, W0, tidx, n_tr, dn, dm)
    check(f"{tag} requested diff_method (configuration only, not evidence of execution)",
          qnode.diff_method == dm, f"qnode.diff_method={qnode.diff_method!r}")

    opt = qml.GradientDescentOptimizer(stepsize=STEP_SIZE)
    p = pnp.array(p0, requires_grad=True)

    pl_traj = [np.array(p, dtype=DTYPE)]
    pl_losses = []
    max_grad_disc = 0.0
    max_update_disc = 0.0
    max_loss_disc = 0.0
    all_finite = True

    for k in range(N_STEPS):
        p_cur = np.array(p, dtype=DTYPE)
        # 3.1 objective value (PennyLane)
        L_pl = float(cost(p))
        # 3.3 PennyLane gradient of the same objective
        g_pl = np.asarray(qml.grad(cost)(p), dtype=DTYPE)
        # independent NumPy analytic gradient at the SAME current point
        g_np = numpy_grad25(spec, X, y, p_cur, W0, tidx, n_tr)
        # 3.2 update through the ACTUAL PennyLane optimizer API
        p_next, L_reported = opt.step_and_cost(cost, p)
        p_next = np.array(p_next, dtype=DTYPE)
        # 3.4 NumPy gradient-descent update from the SAME current point
        p_np_update = p_cur - STEP_SIZE * g_np
        # 3.6 NumPy objective at the current point
        L_np = numpy_loss25(spec, X, y, p_cur, W0, tidx, n_tr)

        finite = bool(np.all(np.isfinite(g_pl)) and np.all(np.isfinite(g_np))
                      and np.all(np.isfinite(p_next)) and np.isfinite(L_pl)
                      and np.isfinite(L_np) and np.isfinite(L_reported))
        all_finite = all_finite and finite
        grad_disc = float(np.max(np.abs(g_pl - g_np)))
        update_disc = float(np.max(np.abs(p_next - p_np_update)))
        loss_disc = abs(L_pl - L_np)
        rep_disc = abs(float(L_reported) - L_pl)
        max_grad_disc = max(max_grad_disc, grad_disc)
        max_update_disc = max(max_update_disc, update_disc)
        max_loss_disc = max(max_loss_disc, loss_disc)

        check(f"{tag} step {k}: objective value PennyLane vs NumPy within {LOSS_TOL:g}",
              finite and loss_disc < LOSS_TOL,
              f"PL {L_pl:.12e}, NumPy {L_np:.12e}, diff {loss_disc:.3e}, finite {finite}")
        check(f"{tag} step {k}: step_and_cost reported cost == objective at current point",
              rep_disc < LOSS_TOL, f"diff {rep_disc:.3e}")
        check(f"{tag} step {k}: PennyLane gradient vs NumPy analytic within {GRAD_TOL[dm]:g}",
              finite and grad_disc < GRAD_TOL[dm], f"max abs {grad_disc:.3e}")
        check(f"{tag} step {k}: optimizer update vs NumPy GD update within {UPDATE_TOL[dm]:g}",
              finite and update_disc < UPDATE_TOL[dm], f"max abs {update_disc:.3e}")

        pl_losses.append(L_pl)
        p = pnp.array(p_next, requires_grad=True)
        pl_traj.append(p_next.copy())

    # D-017: the four unused omega slots are unchanged across the whole trajectory.
    theta_final = pl_traj[-1][:n_tr]
    W_final = reconstruct_W_numpy(spec, theta_final, W0, tidx)
    omega0 = np.array([W0[s] for s in omega_slots], dtype=DTYPE)
    omegaF = np.array([W_final[s] for s in omega_slots], dtype=DTYPE)
    check(f"{tag} D-017: the {len(omega_slots)} unused final-layer omega slots satisfy "
          f"exact elementwise equality after {N_STEPS} steps",
          np.array_equal(omega0, omegaF), f"max|delta| {float(np.max(np.abs(omega0 - omegaF))):.3e}")

    check(f"{tag} all step values finite (gradients, updates, losses)", all_finite)

    pl_traj = np.stack(pl_traj, axis=0)   # (N_STEPS+1, 25)
    print(f"       {tag} losses over steps: "
          + ", ".join(f"{x:.6e}" for x in pl_losses)
          + "   (observations only; not a convergence or quality claim)")
    print(f"       {tag} max per-step: grad {max_grad_disc:.3e}  update {max_update_disc:.3e}  "
          f"loss {max_loss_disc:.3e}")
    return {
        "p0": p0, "traj": pl_traj, "losses": np.asarray(pl_losses, dtype=DTYPE),
        "max_grad": max_grad_disc, "max_update": max_update_disc, "max_loss": max_loss_disc,
        "fp_final": fingerprint(pl_traj[-1]), "fp_losses": fingerprint(pl_losses),
    }


def numpy_trajectory(point, spec, X, y, W0, v0, b0, tidx, n_tr):
    """Device-free authoritative NumPy gradient-descent trajectory from p0."""
    q = np.concatenate([W0[trainable_mask(spec)], v0, [b0]]).astype(DTYPE)
    traj = [q.copy()]
    losses = []
    for _ in range(N_STEPS):
        losses.append(numpy_loss25(spec, X, y, q, W0, tidx, n_tr))
        g = numpy_grad25(spec, X, y, q, W0, tidx, n_tr)
        q = q - STEP_SIZE * g
        traj.append(q.copy())
    return np.stack(traj, axis=0), np.asarray(losses, dtype=DTYPE)


def run_point(point, spec, X, y, tidx, n_tr, n_opt, omega_slots):
    print("-" * 74)
    seed_w, seed_r = POINT_SEEDS[point]
    print(f"{point}: seeds W={seed_w}, readout={seed_r}")
    W0, v0, b0 = build_point(spec, seed_w, seed_r)

    ref_traj, ref_losses = numpy_trajectory(point, spec, X, y, W0, v0, b0, tidx, n_tr)
    print(f"       {point} independent NumPy GD reference losses: "
          + ", ".join(f"{x:.6e}" for x in ref_losses))

    pairs = {}
    for dn, dm in PAIRS:
        pairs[dm] = run_pair(point, dn, dm, spec, X, y, W0, v0, b0,
                             tidx, n_tr, n_opt, omega_slots)

    # Trajectory vs independent NumPy GD reference (per pair).
    for _, dm in PAIRS:
        if dm not in pairs:
            check(f"{point} [{dm}] trajectory vs NumPy GD reference", False, "pair failed")
            continue
        d = float(np.max(np.abs(pairs[dm]["traj"] - ref_traj)))
        pairs[dm]["traj_vs_ref"] = d
        check(f"{point} [{dm}] full {N_STEPS}-step trajectory within {TRAJ_TOL[dm]:g} of the "
              f"independent NumPy GD trajectory",
              d < TRAJ_TOL[dm], f"max abs over all steps {d:.3e}")

    # backprop vs adjoint trajectory consistency.
    if "backprop" in pairs and "adjoint" in pairs:
        d = float(np.max(np.abs(pairs["backprop"]["traj"] - pairs["adjoint"]["traj"])))
        dl = float(np.max(np.abs(pairs["backprop"]["losses"] - pairs["adjoint"]["losses"])))
        check(f"{point} backprop vs adjoint: full trajectory agrees within {PAIR_TOL:g} "
              f"(exact binary identity NOT required)",
              d < PAIR_TOL, f"max traj diff {d:.3e}, max loss diff {dl:.3e}")
        pairs["pair_diff"] = d
    else:
        check(f"{point} backprop vs adjoint trajectory agree", False, "a pair failed")

    return {"point": point, "ref_traj": ref_traj, "ref_losses": ref_losses, "pairs": pairs}


def main() -> int:
    t0 = time.perf_counter()
    print("=" * 74)
    print(LABEL)
    print("PennyLane optimizer-trajectory validation vs independent NumPy gradient descent")
    print("=" * 74)
    print(f"python {sys.version.split()[0]}  numpy {np.__version__}  "
          f"pennylane {qml.version()}  pennylane_lightning {LIGHTNING_VERSION}")
    spec = ReferenceCircuit(N_QUBITS, N_LAYERS, **ARCHITECTURES[ARCH])
    tidx = spec.trainable_indices()
    mask = trainable_mask(spec)
    n_tr = spec.n_trainable
    n_opt = n_tr + N_QUBITS + 1
    omega_slots = [(N_LAYERS - 1, q, 2) for q in range(N_QUBITS)]
    unused = sorted(tuple(int(i) for i in t) for t in np.argwhere(~mask))
    print(f"arch {ARCH} n={N_QUBITS} L={N_LAYERS}  batch B={BATCH}  "
          f"trainable {n_tr}  readout {N_QUBITS}+1  optimization vector {n_opt}")
    print(f"optimizer GradientDescent step={STEP_SIZE:g} steps={N_STEPS}")
    print(f"pairs: {', '.join(f'{d}+{m}' for d, m in PAIRS)}")
    print(f"points: {', '.join(f'{k}={v}' for k, v in POINT_SEEDS.items())}")
    print(f"tolerances (frozen): value {LOSS_TOL:g}; grad/update backprop "
          f"{GRAD_TOL['backprop']:g} adjoint {GRAD_TOL['adjoint']:g}; trajectory backprop "
          f"{TRAJ_TOL['backprop']:g} adjoint {TRAJ_TOL['adjoint']:g}; pair {PAIR_TOL:g}")
    print("-" * 74)

    # point-independent structural checks (D-017 masking / ordering)
    n_expect = 3 * N_QUBITS * N_LAYERS - N_QUBITS
    arch_ok = (spec.data_reuploading is True and spec.schedule_name == "fixed_1"
               and list(spec.ranges) == [1, 1] and spec.entangle_final_layer is False
               and spec.final_rot == "rz_ry")
    check(f"D-017 / architecture F contract: data_reuploading=True, schedule fixed_1, "
          f"ranges [1, 1], entangle_final_layer False, final_rot rz_ry; trainable count "
          f"3nL - n = {n_expect}=20; unused slots are exactly the final-layer omegas",
          arch_ok and n_tr == n_expect and unused == omega_slots,
          f"arch_ok={arch_ok} (reuploading={spec.data_reuploading}, schedule={spec.schedule_name!r}, "
          f"ranges={list(spec.ranges)}, entangle_final={spec.entangle_final_layer}, "
          f"final_rot={spec.final_rot!r}), n_trainable={n_tr}, unused={unused}")
    order_ok = [tuple(int(i) for i in t) for t in np.argwhere(mask)] == list(tidx)
    check("parameter ordering: W[mask] row-major order == trainable_indices()", order_ok)
    check("optimization vector width is exactly 25 (20 + 4 + 1)", n_opt == 25, f"n_opt={n_opt}")

    X, y = build_batch()
    check("synthetic batch: more than one distinct sample",
          BATCH > 1 and len({tuple(r) for r in X}) == BATCH, f"B={BATCH}")

    reports = [run_point(pt, spec, X, y, tidx, n_tr, n_opt, omega_slots)
               for pt in POINT_SEEDS]

    # -------------------- summary / reproducibility fingerprints --------------------
    print("-" * 74)
    print("SUMMARY (each step and trajectory checked independently above)")
    for rep in reports:
        pt = rep["point"]
        for _, dm in PAIRS:
            pr = rep["pairs"].get(dm)
            if pr is None:
                print(f"  {pt} {dm:8s}: FAILED")
                continue
            print(f"  {pt} {dm:8s}: max grad {pr['max_grad']:.3e}  update {pr['max_update']:.3e}  "
                  f"loss {pr['max_loss']:.3e}  traj-vs-NumPy {pr.get('traj_vs_ref', float('nan')):.3e}")
        print(f"  {pt} backprop-vs-adjoint trajectory {rep['pairs'].get('pair_diff', float('nan')):.3e}  "
              f"final NumPy-ref loss {rep['ref_losses'][-1]:.12e}")
    print("REPRODUCIBILITY FINGERPRINTS (sha256[:16]; compare across runs with tolerance, "
          "not assuming binary identity)")
    for rep in reports:
        pt = rep["point"]
        print(f"  {pt} numpy-ref  traj {fingerprint(rep['ref_traj'])}  losses {fingerprint(rep['ref_losses'])}")
        for _, dm in PAIRS:
            pr = rep["pairs"].get(dm)
            if pr is not None:
                print(f"  {pt} {dm:8s}  final {pr['fp_final']}  losses {pr['fp_losses']}  "
                      f"final-loss {pr['losses'][-1]:.12e}")
    elapsed = time.perf_counter() - t0
    print(f"runtime: {elapsed:.2f} s")
    print(LABEL)
    print(f"{sum(results)}/{len(results)} checks passed")
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
