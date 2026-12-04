"""
Synthetic hybrid regression smoke test -- SYNTHETIC, NON-BIOLOGICAL
ENGINEERING VALIDATION ONLY.

SYNTHETIC — NOT BIOLOGICAL DATA. Every input and label in this script is an
abstract number drawn from a seeded NumPy generator. Nothing here represents,
encodes or imitates a molecule, a molecular structure, a target, an inhibitor
or an activity measurement. No external data files are read or written, and no
network access is made. The script imports the repository's ReferenceCircuit
implementation.

WHAT THIS TESTS (software mechanics only)
-----------------------------------------
A minimal training loop around the existing NumPy `ReferenceCircuit`
(architecture F, n=4, L=2) followed by a Linear(4, 1) readout:
  1. parameter accounting (trainable entries vs tensor entries);
  2. the analytic full-loss gradient (parameter-shift Jacobian + chain rule)
     against central finite differences;
  3. the unused final-layer omega slots of architecture F: zero gradient and
     bit-identical values after training (D-042 caveat 7);
  4. 40 full-batch gradient-descent updates reduce the training MSE;
  5. finite validation loss, printed beside two sanity baselines;
  6. bit-for-bit reproducibility of the whole experiment in one process;
  7. input validation (non-finite features, wrong feature count);
  8. synthetic labelling of the output.

WHAT THIS DOES NOT ESTABLISH
----------------------------
- Nothing about D-005, the research question, or any biological or
  predictive performance. It does not start Phase 1, 3, 5 or 6.
- No quantum-advantage claim (D-015) and no model comparison. The labels are
  produced by the same circuit family as the student, which deliberately
  favours the student; the baselines are sanity references only and no check
  compares the student against them.
- Nothing about PennyLane, Torch, TorchLayer, backprop/adjoint, shots, noise,
  hardware, depth 4, n > 4, or the encoder (D-037). D-042's caveats stand.

FROZEN PROTOCOL (fixed before the first run; do not tune to make a check pass)
------------------------------------------------------------------------------
dtype            float64 throughout (complex128 inside the simulator)
architecture     ARCHITECTURES["F_corr_range1_2p"], n_qubits=4, n_layers=2
features         X ~ U(-pi/2, pi/2), shape (48, 4)          seed SEED_FEATURES
teacher circuit  W_T ~ 0.3 * N(0, 1), shape (2, 4, 3)       seed SEED_TEACHER
teacher readout  v_T ~ N(0, 1), shape (4,), b_T = 0.0       seed SEED_TEACHER
                 (drawn after W_T from the same generator)
labels           y = v_T . z_T(x) + b_T + eps, eps ~ N(0, 0.01**2)
                                                            seed SEED_NOISE
split            permutation of 48 -> first 36 train, last 12 validation
                                                            seed SEED_SPLIT
student circuit  W_0 ~ 0.01 * N(0, 1), shape (2, 4, 3)      seed SEED_STUDENT
                 (all 24 entries drawn; the 4 unused slots keep their draw)
student readout  v_0 ~ 0.1 * N(0, 1), shape (4,), b_0 = 0.0 seed SEED_READOUT
loss             MSE = mean((pred - y)**2) over the batch
optimizer        full-batch gradient descent, LR = 0.1 for every trainable
                 parameter, exactly 40 updates
quantum gradient parameter-shift Jacobian from ReferenceCircuit.jacobian()
                 combined with the readout by the chain rule
ridge baseline   closed form on the raw angles, alpha = 1.0, intercept fitted
                 and NOT penalised (centre X and y on the training set)
mean baseline    constant prediction = mean of training labels
FD check         central differences, h = 1e-6, at the initial student point,
                 pass if max |analytic - FD| < 1e-6
training check   final train MSE <= 0.5 * initial train MSE

Why the training criterion is not expected to be brittle (reasoning done
before the first run, not a guarantee): with the circuit near its initial
point, the loss is quadratic in the readout with Hessian 2*E[z z^T], whose
eigenvalues are at most 2*sum_q E[z_q^2] <= 8, so LR = 0.1 is stable. A loss
component along an eigen-direction with eigenvalue lam shrinks by
(1 - 0.1*lam)^80 over 40 steps, and components with small lam carry little
loss in the first place. The small-scale teacher keeps the teacher features
close to the student's initial features, so a readout fit alone should remove
most of the initial loss; the noise floor (1e-4) is negligible. If the check
fails anyway, that is reported, not tuned away.

Run:  python -I -B scripts/test_synthetic_hybrid_smoke.py
Exit: 0 if every check passes, 1 otherwise.
"""
from __future__ import annotations

import pathlib
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.quantum.reference_circuit import ARCHITECTURES, ReferenceCircuit  # noqa: E402

# ---------------------------------------------------------------------------
# Frozen protocol constants
# ---------------------------------------------------------------------------
DATA_LABEL = "SYNTHETIC — NOT BIOLOGICAL DATA"
ARCH = "F_corr_range1_2p"
N_QUBITS, N_LAYERS = 4, 2
N_SAMPLES, N_TRAIN, N_VAL = 48, 36, 12

SEED_FEATURES = 20261204
SEED_TEACHER = 20261205
SEED_NOISE = 20261206
SEED_SPLIT = 20261207
SEED_STUDENT = 20261208
SEED_READOUT = 20261209

TEACHER_SCALE = 0.3
TEACHER_BIAS = 0.0
NOISE_SIGMA = 0.01
STUDENT_SCALE = 0.01
READOUT_SCALE = 0.1
READOUT_BIAS_INIT = 0.0

LEARNING_RATE = 0.1
N_STEPS = 40
RIDGE_ALPHA = 1.0
FD_H = 1e-6
FD_TOL = 1e-6
TRAIN_RATIO_MAX = 0.5

DTYPE = np.float64

# Expected accounting for architecture F, n=4, L=2.
EXP_TRAINABLE_CIRCUIT = 3 * N_QUBITS * N_LAYERS - N_QUBITS   # 20
EXP_TENSOR_ENTRIES = 3 * N_QUBITS * N_LAYERS                 # 24
EXP_READOUT = N_QUBITS + 1                                   # 5
EXP_TOTAL = EXP_TRAINABLE_CIRCUIT + EXP_READOUT              # 25

results: list[bool] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    results.append(bool(ok))
    tag = "PASS" if ok else "FAIL"
    print(f"[{tag}] {name}" + (f"  -- {detail}" if detail else ""))


# ---------------------------------------------------------------------------
# Input validation (runs BEFORE any circuit evaluation)
# ---------------------------------------------------------------------------
def validate_features(X: np.ndarray, n_features: int) -> np.ndarray:
    """Return X as a 2-D float64 array, or raise ValueError.

    Rejects: non-2-D input, a wrong feature count, and any NaN or infinity.
    The existing ReferenceCircuit checks shapes only, so the finiteness check
    lives here, in front of the circuit.
    """
    X = np.asarray(X, dtype=DTYPE)
    if X.ndim != 2:
        raise ValueError(f"features must be 2-D, got ndim={X.ndim}")
    if X.shape[1] != n_features:
        raise ValueError(f"expected {n_features} features per row, got {X.shape[1]}")
    if not np.all(np.isfinite(X)):
        raise ValueError("features contain NaN or infinity")
    return X


# ---------------------------------------------------------------------------
# Model pieces: explicit and independently inspectable
# ---------------------------------------------------------------------------
def make_circuit() -> ReferenceCircuit:
    return ReferenceCircuit(N_QUBITS, N_LAYERS, **ARCHITECTURES[ARCH])


def trainable_mask(circ: ReferenceCircuit) -> np.ndarray:
    """Boolean mask over the (L, n, 3) tensor: True exactly at trainable_indices()."""
    mask = np.zeros(circ.weight_shape, dtype=bool)
    for idx in circ.trainable_indices():
        mask[idx] = True
    return mask


def circuit_outputs(circ: ReferenceCircuit, X: np.ndarray, W: np.ndarray) -> np.ndarray:
    """Z[i] = full measurement vector for sample i, shape (N, n)."""
    X = validate_features(X, circ.n_qubits)
    return np.stack([circ.forward(x, W) for x in X], axis=0)


def predictions(circ, X, W, v, b) -> np.ndarray:
    return circuit_outputs(circ, X, W) @ v + b


def mse(pred: np.ndarray, y: np.ndarray) -> float:
    r = pred - y
    return float(np.mean(r * r))


def loss_and_grad(circ, X, y, W, v, b):
    """MSE and its analytic gradient.

    L = (1/N) sum_i r_i^2,  r_i = v . z_i + b - y_i
    dL/dv        = (2/N) sum_i r_i z_i
    dL/db        = (2/N) sum_i r_i
    dL/dtheta_p  = (2/N) sum_i r_i (v^T J_i)[p],  J_i = circ.jacobian(x_i, W)
                   (parameter shift; columns in trainable_indices() order)
    Returns gW as a full (L, n, 3) tensor; unused slots are left at exactly 0.
    """
    X = validate_features(X, circ.n_qubits)
    N = X.shape[0]
    Z = np.empty((N, circ.n_qubits), dtype=DTYPE)
    G = np.zeros(circ.n_trainable, dtype=DTYPE)
    J_all = []
    for i, x in enumerate(X):
        Z[i] = circ.forward(x, W)
        J = circ.jacobian(x, W)
        if J.shape != (circ.n_qubits, circ.n_trainable):
            raise RuntimeError(f"unexpected Jacobian shape {J.shape}")
        J_all.append(J)
    r = Z @ v + b - y
    for i in range(N):
        G += r[i] * (v @ J_all[i])
    G *= 2.0 / N
    gv = (2.0 / N) * (r @ Z)
    gb = (2.0 / N) * float(np.sum(r))
    gW = np.zeros(circ.weight_shape, dtype=DTYPE)
    for p, idx in enumerate(circ.trainable_indices()):
        gW[idx] = G[p]
    return float(np.mean(r * r)), gW, gv, gb


def pack(W, v, b, mask) -> np.ndarray:
    """The 25 trainable values: W[mask] (trainable_indices order), v, b."""
    return np.concatenate([W[mask], v, [b]]).astype(DTYPE)


def ridge_fit(Xtr, ytr, alpha):
    """Closed-form ridge with an unpenalised intercept (centre on train)."""
    xm, ym = Xtr.mean(axis=0), ytr.mean()
    Xc, yc = Xtr - xm, ytr - ym
    A = Xc.T @ Xc + alpha * np.eye(Xtr.shape[1], dtype=DTYPE)
    w = np.linalg.solve(A, Xc.T @ yc)
    return w, float(ym - xm @ w)


# ---------------------------------------------------------------------------
# The complete synthetic experiment
# ---------------------------------------------------------------------------
def build_data(circ):
    rng_x = np.random.default_rng(SEED_FEATURES)
    X = rng_x.uniform(-np.pi / 2, np.pi / 2, size=(N_SAMPLES, N_QUBITS)).astype(DTYPE)

    rng_t = np.random.default_rng(SEED_TEACHER)
    W_T = (TEACHER_SCALE * rng_t.standard_normal(circ.weight_shape)).astype(DTYPE)
    v_T = rng_t.standard_normal(N_QUBITS).astype(DTYPE)

    rng_n = np.random.default_rng(SEED_NOISE)
    eps = (NOISE_SIGMA * rng_n.standard_normal(N_SAMPLES)).astype(DTYPE)
    y = predictions(circ, X, W_T, v_T, TEACHER_BIAS) + eps

    rng_s = np.random.default_rng(SEED_SPLIT)
    perm = rng_s.permutation(N_SAMPLES)
    tr, va = perm[:N_TRAIN], perm[N_TRAIN:]
    return X, y, tr, va


def init_student(circ):
    rng_w = np.random.default_rng(SEED_STUDENT)
    W0 = (STUDENT_SCALE * rng_w.standard_normal(circ.weight_shape)).astype(DTYPE)
    rng_v = np.random.default_rng(SEED_READOUT)
    v0 = (READOUT_SCALE * rng_v.standard_normal(N_QUBITS)).astype(DTYPE)
    return W0, v0, DTYPE(READOUT_BIAS_INIT)


def run_experiment() -> dict:
    circ = make_circuit()
    mask = trainable_mask(circ)
    X, y, tr, va = build_data(circ)
    Xtr, ytr, Xva, yva = X[tr], y[tr], X[va], y[va]
    W, v, b = init_student(circ)
    W_init = W.copy()

    losses, n_updates, all_finite = [], 0, True
    loss, gW, gv, gb = loss_and_grad(circ, Xtr, ytr, W, v, b)
    losses.append(loss)
    unused_grad_max = float(np.max(np.abs(gW[~mask])))
    for _ in range(N_STEPS):
        # Explicit masked update: only trainable_indices() entries move.
        W = W.copy()
        W[mask] = W[mask] - LEARNING_RATE * gW[mask]
        v = v - LEARNING_RATE * gv
        b = b - LEARNING_RATE * gb
        n_updates += 1
        loss, gW, gv, gb = loss_and_grad(circ, Xtr, ytr, W, v, b)
        losses.append(loss)
        unused_grad_max = max(unused_grad_max, float(np.max(np.abs(gW[~mask]))))
        all_finite &= bool(np.isfinite(loss) and np.all(np.isfinite(W))
                           and np.all(np.isfinite(v)) and np.isfinite(b))

    pred_tr = predictions(circ, Xtr, W, v, b)
    pred_va = predictions(circ, Xva, W, v, b)
    rw, rb = ridge_fit(Xtr, ytr, RIDGE_ALPHA)
    return dict(
        circ=circ, mask=mask, X=X, y=y, tr=tr, va=va,
        W_init=W_init, W=W, v=v, b=np.array([b], dtype=DTYPE),
        losses=np.array(losses, dtype=DTYPE), n_updates=n_updates,
        all_finite=all_finite, unused_grad_max=unused_grad_max,
        pred_tr=pred_tr, pred_va=pred_va,
        val_mse=mse(pred_va, yva),
        mean_val_mse=mse(np.full_like(yva, ytr.mean()), yva),
        mean_train_mse=mse(np.full_like(ytr, ytr.mean()), ytr),
        ridge_val_mse=mse(Xva @ rw + rb, yva),
        ridge_train_mse=mse(Xtr @ rw + rb, ytr),
    )


# ---------------------------------------------------------------------------
# Checks
# ---------------------------------------------------------------------------
def main() -> int:
    print("=" * 74)
    print(DATA_LABEL)
    print("Synthetic hybrid regression smoke test: engineering validation only.")
    print("Abstract numbers; no molecules, targets or activity values. No D-005")
    print("evidence, no predictive or quantum-advantage claim.")
    print("=" * 74)
    print(f"numpy {np.__version__}  python {sys.version.split()[0]}  arch {ARCH}  "
          f"n={N_QUBITS} L={N_LAYERS}")
    t0 = time.perf_counter()

    # 1. Parameter accounting --------------------------------------------
    circ = make_circuit()
    mask = trainable_mask(circ)
    n_tr = circ.n_trainable
    n_tensor = int(np.prod(circ.weight_shape))
    n_read = N_QUBITS + 1
    unused = sorted(tuple(int(i) for i in t) for t in np.argwhere(~mask))
    expected_unused = [(N_LAYERS - 1, q, 2) for q in range(N_QUBITS)]
    check("accounting: 20 trainable circuit parameters",
          n_tr == EXP_TRAINABLE_CIRCUIT and int(mask.sum()) == n_tr, f"n_trainable={n_tr}")
    check("accounting: 24 circuit tensor entries", n_tensor == EXP_TENSOR_ENTRIES,
          f"weight_shape={circ.weight_shape}")
    check("accounting: 5 readout parameters", n_read == EXP_READOUT)
    check("accounting: 25 total trainable parameters (unused slots not counted)",
          n_tr + n_read == EXP_TOTAL, f"total={n_tr + n_read}")
    check("accounting: unused entries are exactly the final-layer omegas",
          unused == expected_unused, str(unused))

    # 2. Full-loss gradient vs central finite differences -----------------
    X, y, tr, va = build_data(circ)
    Xtr, ytr = X[tr], y[tr]
    W0, v0, b0 = init_student(circ)
    L0, gW, gv, gb = loss_and_grad(circ, Xtr, ytr, W0, v0, b0)
    analytic = pack(gW, gv, gb, mask)

    def loss_at(theta: np.ndarray) -> float:
        W = W0.copy()
        W[mask] = theta[:n_tr]
        return mse(predictions(circ, Xtr, W, theta[n_tr:n_tr + N_QUBITS],
                               theta[-1]), ytr)

    theta0 = pack(W0, v0, b0, mask)
    fd = np.empty_like(theta0)
    for p in range(theta0.size):
        tp, tm = theta0.copy(), theta0.copy()
        tp[p] += FD_H
        tm[p] -= FD_H
        fd[p] = (loss_at(tp) - loss_at(tm)) / (2.0 * FD_H)
    err = float(np.max(np.abs(analytic - fd)))
    check("gradient: analytic vs central FD, all 25 parameters, max abs err < 1e-6",
          analytic.size == EXP_TOTAL and err < FD_TOL,
          f"max abs err {err:.3e} over {analytic.size} parameters")
    gq = float(np.max(np.abs(analytic[:n_tr])))
    check("gradient: check is non-degenerate (circuit part not identically zero)",
          gq > 1e-8, f"max |dL/dtheta_circuit| {gq:.3e}")

    # 3. Unused slots: zero gradient (parameter shift and FD) -------------
    ps_unused = max(float(np.max(np.abs(circ.grad_observables(x, W0, idx))))
                    for x in Xtr for idx in expected_unused)
    fd_unused = 0.0
    for idx in expected_unused:
        Wp, Wm = W0.copy(), W0.copy()
        Wp[idx] += FD_H
        Wm[idx] -= FD_H
        d = (mse(predictions(circ, Xtr, Wp, v0, b0), ytr)
             - mse(predictions(circ, Xtr, Wm, v0, b0), ytr)) / (2.0 * FD_H)
        fd_unused = max(fd_unused, abs(d))
    check("unused slots: loss gradient exactly zero (analytic, parameter shift, FD)",
          float(np.max(np.abs(gW[~mask]))) == 0.0 and ps_unused == 0.0 and fd_unused == 0.0,
          f"analytic {np.max(np.abs(gW[~mask])):.1e}, dz/domega {ps_unused:.1e}, "
          f"FD {fd_unused:.1e}")

    # 4-5. Training run 1 --------------------------------------------------
    t_run = time.perf_counter()
    r1 = run_experiment()
    t_run1 = time.perf_counter() - t_run
    check("unused slots: bit-identical after all updates",
          r1["W_init"][~r1["mask"]].tobytes() == r1["W"][~r1["mask"]].tobytes(),
          f"values {np.array2string(r1['W'][~r1['mask']], precision=6)}; "
          f"max |grad| seen during training {r1['unused_grad_max']:.1e}")
    check("training: exactly 40 updates", r1["n_updates"] == N_STEPS
          and r1["losses"].size == N_STEPS + 1, f"updates={r1['n_updates']}")
    check("training: loss finite at every step", bool(np.all(np.isfinite(r1["losses"]))))
    init_mse, final_mse = float(r1["losses"][0]), float(r1["losses"][-1])
    check("training: final train MSE <= 0.5 x initial train MSE",
          final_mse <= TRAIN_RATIO_MAX * init_mse,
          f"initial {init_mse:.6e}, final {final_mse:.6e}, ratio {final_mse / init_mse:.4f}")
    check("training: no NaN/inf in parameters or predictions",
          r1["all_finite"] and bool(np.all(np.isfinite(r1["pred_tr"])))
          and bool(np.all(np.isfinite(r1["pred_va"]))))
    check("validation: loss finite", bool(np.isfinite(r1["val_mse"])),
          f"val MSE {r1['val_mse']:.6e}")
    print(f"       sanity references only (no comparison is a pass condition):")
    print(f"       student  train {final_mse:.6e}  val {r1['val_mse']:.6e}")
    print(f"       mean     train {r1['mean_train_mse']:.6e}  val {r1['mean_val_mse']:.6e}")
    print(f"       ridge    train {r1['ridge_train_mse']:.6e}  val {r1['ridge_val_mse']:.6e}"
          f"  (alpha={RIDGE_ALPHA}, raw angles, unpenalised intercept)")
    print("       loss history (train MSE) at steps 0,10,20,30,40: "
          + ", ".join(f"{r1['losses'][k]:.4e}" for k in (0, 10, 20, 30, 40)))

    # 6. Reproducibility ----------------------------------------------------
    r2 = run_experiment()
    keys = ("W", "v", "b", "losses", "pred_tr", "pred_va", "X", "y", "tr", "va")
    same = {k: r1[k].tobytes() == r2[k].tobytes() for k in keys}
    same["scalars"] = all(r1[k] == r2[k] for k in
                          ("val_mse", "mean_val_mse", "ridge_val_mse"))
    check("reproducibility: two full runs byte-identical (params, losses, data)",
          all(same.values()), ", ".join(k for k, ok in same.items() if not ok) or "all equal")

    # 7. Input validation ----------------------------------------------------
    calls = {"n": 0}

    class _CountingCircuit(ReferenceCircuit):
        def forward(self, features, weights):
            calls["n"] += 1
            return super().forward(features, weights)

    cc = _CountingCircuit(N_QUBITS, N_LAYERS, **ARCHITECTURES[ARCH])
    bad_cases = {
        "NaN feature": np.where(np.arange(N_QUBITS) == 1, np.nan, 0.1)[None, :],
        "+inf feature": np.where(np.arange(N_QUBITS) == 2, np.inf, 0.1)[None, :],
        "-inf feature": np.where(np.arange(N_QUBITS) == 0, -np.inf, 0.1)[None, :],
        "3 features": np.zeros((1, 3)),
        "5 features": np.zeros((1, 5)),
        "1-D input": np.zeros(N_QUBITS),
    }
    rejected = []
    for name, Xbad in bad_cases.items():
        try:
            predictions(cc, Xbad, W0, v0, b0)
        except ValueError:
            rejected.append(name)
    check("input validation: NaN/inf and wrong dimensions rejected before the circuit",
          len(rejected) == len(bad_cases) and calls["n"] == 0,
          f"rejected {len(rejected)}/{len(bad_cases)}, circuit calls {calls['n']}")

    own = []
    for name, fn in {
        "circuit rejects 3 features": lambda: circ.forward(np.zeros(3), W0),
        "circuit rejects wrong weight shape": lambda: circ.forward(np.zeros(4), np.zeros((2, 4, 2))),
    }.items():
        try:
            fn()
        except ValueError:
            own.append(name)
    check("input validation: existing circuit shape errors preserved", len(own) == 2,
          "; ".join(own))
    nan_out = circ.forward(np.array([np.nan, 0.1, 0.1, 0.1]), W0)
    print(f"       info: ReferenceCircuit.forward itself does not reject NaN "
          f"(returned {np.array2string(nan_out, precision=3)}); the finiteness "
          f"check above sits in front of it")

    # 8. Synthetic labelling ---------------------------------------------
    doc = __doc__ or ""
    check("labelling: header and docstring state synthetic, non-biological",
          DATA_LABEL in doc and "NON-BIOLOGICAL" in doc and "SYNTHETIC" in DATA_LABEL)

    elapsed = time.perf_counter() - t0
    print("-" * 74)
    print(f"runtime: total {elapsed:.2f} s (one training run {t_run1:.2f} s)")
    print(DATA_LABEL)
    print(f"{sum(results)}/{len(results)} checks passed")
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
