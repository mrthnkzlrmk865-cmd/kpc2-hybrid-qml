"""
Parameter-matched classical control for the D-071 training protocol.

Architecture (D-071, matched to architecture F's n=4 quantum block):

    x (4 scaled descriptors)
      -> Linear(4, 2, bias=False)   W1 : (2, 4)                 8 params
      -> tanh
      -> Linear(2, 4, bias=True)    W2 : (4, 2), b2 : (4,)     12 params
      -> tanh                        (output in [-1, 1]^4, matching the
                                      <Z_q> range of the 4-qubit arm, D-038)
      -> SHARED readout Linear(4,1)  Wr : (1, 4), br : (1,)      5 params
      -> yhat (scalar pIC50 prediction)

    block trainable params = 8 + 12      = 20   (== quantum block, D-071)
    shared readout         = 4 + 1       =  5   (identical structure both arms)
    per-arm total          = 20 + 5      = 25

This module is NEW (not one of the frozen sources). It implements:
  * a pure-NumPy forward pass,
  * an exact analytic backward pass (verified against finite differences in
    scripts/test_classical_baselines.py),
  * a from-scratch Adam optimizer, and
  * the D-071 training loop (full-batch, inner-validation early stopping with
    best-weight restoration).

Determinism: every source of randomness (init, inner-val split) is driven by an
explicit integer seed via numpy.random.default_rng. No global RNG state is used.

All numbers here are abstract engineering quantities; this file contains no
biological data and never reads the fixed test set.
"""
from __future__ import annotations

import dataclasses
from typing import Optional

import numpy as np

# Trainable-parameter budget (D-071, proven in scripts/test_classical_baselines.py).
N_BLOCK_PARAMS = 20
N_READOUT_PARAMS = 5
N_TOTAL_PARAMS = 25


@dataclasses.dataclass
class Params:
    """The 25 trainable parameters, grouped by layer."""
    W1: np.ndarray  # (2, 4)  Linear(4->2, bias=False)
    W2: np.ndarray  # (4, 2)  Linear(2->4, bias=True) weight
    b2: np.ndarray  # (4,)    Linear(2->4) bias
    Wr: np.ndarray  # (1, 4)  shared readout Linear(4->1) weight
    br: np.ndarray  # (1,)    shared readout bias

    def copy(self) -> "Params":
        return Params(self.W1.copy(), self.W2.copy(), self.b2.copy(),
                      self.Wr.copy(), self.br.copy())

    def count(self) -> int:
        return int(self.W1.size + self.W2.size + self.b2.size
                   + self.Wr.size + self.br.size)

    def block_count(self) -> int:
        return int(self.W1.size + self.W2.size + self.b2.size)

    def readout_count(self) -> int:
        return int(self.Wr.size + self.br.size)

    def ravel(self) -> np.ndarray:
        return np.concatenate([self.W1.ravel(), self.W2.ravel(), self.b2.ravel(),
                               self.Wr.ravel(), self.br.ravel()])

    @staticmethod
    def from_ravel(v: np.ndarray) -> "Params":
        v = np.asarray(v, dtype=np.float64)
        assert v.size == N_TOTAL_PARAMS, f"expected {N_TOTAL_PARAMS} params, got {v.size}"
        i = 0
        W1 = v[i:i + 8].reshape(2, 4); i += 8
        W2 = v[i:i + 8].reshape(4, 2); i += 8
        b2 = v[i:i + 4].reshape(4); i += 4
        Wr = v[i:i + 4].reshape(1, 4); i += 4
        br = v[i:i + 1].reshape(1); i += 1
        return Params(W1, W2, b2, Wr, br)


def init_params(seed: int, scheme: str = "glorot") -> Params:
    """D-071 initialization.

    `scheme="glorot"` (the D-071 PRIMARY, default, unchanged): block Linear
    layers use Glorot/Xavier UNIFORM weights, the Linear(2,4) bias is zero
    (standard Glorot convention). Shared readout (weight AND bias) is
    0.01 * N(0,1) in BOTH arms (D-071 `readout_both_arms`).

    `scheme="small_angle"` (the D-072 confound-control sensitivity ONLY): the two
    block Linear weights are drawn 0.01 * N(0,1) instead of Glorot, matching the
    quantum arm's small-angle init; the readout is unchanged. Used only in the
    D-072 analysis, never in the primary protocol.
    """
    if scheme not in ("glorot", "small_angle"):
        raise ValueError("scheme must be 'glorot' or 'small_angle'")
    rng = np.random.default_rng(seed)

    def glorot(fan_out: int, fan_in: int) -> np.ndarray:
        limit = np.sqrt(6.0 / (fan_in + fan_out))
        return rng.uniform(-limit, limit, size=(fan_out, fan_in))

    if scheme == "glorot":
        W1 = glorot(2, 4)          # Linear(4 -> 2), bias=False
        W2 = glorot(4, 2)          # Linear(2 -> 4) weight
    else:                           # small_angle (D-072)
        W1 = 0.01 * rng.standard_normal((2, 4))
        W2 = 0.01 * rng.standard_normal((4, 2))
    b2 = np.zeros(4)               # zero bias in both schemes
    Wr = 0.01 * rng.standard_normal((1, 4))   # shared readout weight
    br = 0.01 * rng.standard_normal((1,))      # shared readout bias
    return Params(W1, W2, b2, Wr, br)


def forward(p: Params, X: np.ndarray, *, cache: bool = False):
    """Batched forward pass. X: (N, 4). Returns yhat: (N,).

    If cache=True, also returns the activations needed for backward().
    """
    X = np.asarray(X, dtype=np.float64)
    z1 = X @ p.W1.T                 # (N, 2)
    a1 = np.tanh(z1)
    z2 = a1 @ p.W2.T + p.b2         # (N, 4)
    a2 = np.tanh(z2)                # (N, 4) in [-1, 1]^4
    yhat = (a2 @ p.Wr.T + p.br).ravel()   # (N,)
    if cache:
        return yhat, (X, a1, a2)
    return yhat


def mse_loss(yhat: np.ndarray, y: np.ndarray) -> float:
    d = np.asarray(yhat) - np.asarray(y)
    return float(np.mean(d * d))


def backward(p: Params, y: np.ndarray, yhat: np.ndarray, acts) -> Params:
    """Exact analytic gradient of the MSE loss w.r.t. all 25 parameters.

    Verified to machine precision against central finite differences in
    scripts/test_classical_baselines.py.
    """
    X, a1, a2 = acts
    y = np.asarray(y, dtype=np.float64)
    N = X.shape[0]

    dyhat = (2.0 / N) * (yhat - y)          # (N,)  d L / d yhat
    # readout
    dWr = dyhat[:, None] * a2               # (N, 4)
    dWr = dWr.sum(0).reshape(1, 4)          # (1, 4)
    dbr = np.array([dyhat.sum()])           # (1,)
    da2 = dyhat[:, None] * p.Wr             # (N, 4)
    dz2 = da2 * (1.0 - a2 * a2)             # (N, 4) tanh'
    dW2 = dz2.T @ a1                        # (4, 2)
    db2 = dz2.sum(0)                        # (4,)
    da1 = dz2 @ p.W2                        # (N, 2)
    dz1 = da1 * (1.0 - a1 * a1)             # (N, 2) tanh'
    dW1 = dz1.T @ X                         # (2, 4)
    return Params(dW1, dW2, db2, dWr, dbr)


class Adam:
    """From-scratch Adam (D-071: beta1=0.9, beta2=0.999, eps=1e-8)."""

    def __init__(self, lr: float = 1e-2, beta1: float = 0.9,
                 beta2: float = 0.999, eps: float = 1e-8):
        self.lr = lr
        self.b1 = beta1
        self.b2 = beta2
        self.eps = eps
        self.t = 0
        self.m: Optional[np.ndarray] = None
        self.v: Optional[np.ndarray] = None

    def step(self, theta: np.ndarray, grad: np.ndarray) -> np.ndarray:
        if self.m is None:
            self.m = np.zeros_like(theta)
            self.v = np.zeros_like(theta)
        self.t += 1
        self.m = self.b1 * self.m + (1 - self.b1) * grad
        self.v = self.b2 * self.v + (1 - self.b2) * (grad * grad)
        mhat = self.m / (1 - self.b1 ** self.t)
        vhat = self.v / (1 - self.b2 ** self.t)
        return theta - self.lr * mhat / (np.sqrt(vhat) + self.eps)


@dataclasses.dataclass
class TrainResult:
    params: Params                  # best-inner-val weights (restored)
    best_inner_val_mse: float
    best_epoch: int
    epochs_run: int
    stopped_early: bool
    n_inner_train: int
    n_inner_val: int


def inner_split(n: int, seed: int, val_frac: float = 0.20,
                min_val: int = 4) -> tuple[np.ndarray, np.ndarray]:
    """20% seeded inner-validation split of a training subsample (D-071).

    At least `min_val` compounds are held in inner-val. Returns (train_idx,
    val_idx) as positional indices into the subsample arrays.
    """
    rng = np.random.default_rng(seed)
    perm = rng.permutation(n)
    n_val = max(min_val, int(round(val_frac * n)))
    n_val = min(n_val, n - 1)       # keep at least one inner-train point
    val_idx = np.sort(perm[:n_val])
    train_idx = np.sort(perm[n_val:])
    return train_idx, val_idx


def train(X: np.ndarray, y: np.ndarray, *, init_seed: int, split_seed: int,
          lr: float = 1e-2, max_epochs: int = 3000, patience: int = 200,
          val_frac: float = 0.20, init_scheme: str = "glorot") -> TrainResult:
    """D-071 training loop for the classical control.

    Full-batch Adam on the inner-train portion; early stopping on inner-val MSE
    with patience and best-weight restoration. `X` is the ALREADY-SCALED
    training subsample (scaling is fit by the caller within the subsample,
    D-067b). The fixed test set is never passed here. `init_scheme` is "glorot"
    (D-071 primary, default) or "small_angle" (D-072 sensitivity only).
    """
    X = np.asarray(X, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    n = X.shape[0]
    tr_idx, va_idx = inner_split(n, split_seed, val_frac=val_frac)
    Xtr, ytr = X[tr_idx], y[tr_idx]
    Xva, yva = X[va_idx], y[va_idx]

    p = init_params(init_seed, scheme=init_scheme)
    opt = Adam(lr=lr)

    best = p.copy()
    best_mse = float("inf")
    best_epoch = -1
    since_improve = 0
    epochs_run = 0
    stopped_early = False

    for epoch in range(max_epochs):
        epochs_run = epoch + 1
        yhat_tr, acts = forward(p, Xtr, cache=True)
        grad = backward(p, ytr, yhat_tr, acts)
        theta = opt.step(p.ravel(), grad.ravel())
        p = Params.from_ravel(theta)

        va_mse = mse_loss(forward(p, Xva), yva)
        if va_mse < best_mse - 1e-12:
            best_mse = va_mse
            best = p.copy()
            best_epoch = epoch
            since_improve = 0
        else:
            since_improve += 1
            if since_improve >= patience:
                stopped_early = True
                break

    return TrainResult(params=best, best_inner_val_mse=best_mse,
                       best_epoch=best_epoch, epochs_run=epochs_run,
                       stopped_early=stopped_early,
                       n_inner_train=len(tr_idx), n_inner_val=len(va_idx))
