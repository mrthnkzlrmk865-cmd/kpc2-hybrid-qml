"""
n-parameterized parameter-matched classical control (Phase 7, D-074 n=8 extension).

GENERALIZES the frozen-by-merge n=4 control in `src/classical/mlp.py` to an
arbitrary descriptor count d = n, with ZERO change to its behaviour at n=4. It
is a NEW module (not one of the frozen sources). It contains no biological data
and never reads the fixed test set.

Architecture (matched to architecture F's n-qubit block, L layers):

    x (n scaled descriptors)
      -> Linear(n, h, bias=False)   W1 : (h, n)                 h*n params
      -> tanh
      -> Linear(h, n, bias=True)    W2 : (n, h), b2 : (n,)      n*h + n params
      -> tanh                        (output in [-1, 1]^n, matching the
                                      <Z_q> range of the n-qubit arm)
      -> SHARED readout Linear(n,1)  Wr : (1, n), br : (1,)      n + 1 params
      -> yhat

    block trainable = 2*n*h + n   ;   readout = n + 1   ;   total = 2nh + 2n + 1

The matched hidden width is forced (NOT chosen for performance): equating the
total to the hybrid's 3nL + 1 gives 2nh + 2n = 3nL, i.e.

    h = (3L - 2) / 2

which is 2 for L = 2, independent of n. So BOTH the n=4 control (d=4, h=2,
total 25) and the n=8 control (d=8, h=2, total 49) use the same bottleneck
width the frozen mlp.py uses; only the input/output width changes. A non-integer
h (e.g. odd L) is rejected.

Equivalence to the frozen n=4 control is asserted in
scripts/test_control_nq_equivalence.py (init params, forward, and full-MSE
gradient are bit-/machine-identical at n=4).
"""
from __future__ import annotations

import dataclasses
from typing import Optional

import numpy as np

# Adam / inner_split / mse_loss / TrainResult-style loop reuse the frozen module.
from src.classical.mlp import Adam, inner_split, mse_loss


def hidden_width(n_layers: int) -> int:
    """Matched bottleneck width h = (3L - 2)/2 (integer required)."""
    num = 3 * int(n_layers) - 2
    if num % 2 != 0:
        raise ValueError(f"no integer matched hidden width for L={n_layers} "
                         f"(h=(3L-2)/2={num/2})")
    return num // 2


@dataclasses.dataclass
class ParamsNQ:
    W1: np.ndarray  # (h, n)  Linear(n->h, bias=False)
    W2: np.ndarray  # (n, h)  Linear(h->n, bias=True) weight
    b2: np.ndarray  # (n,)    Linear(h->n) bias
    Wr: np.ndarray  # (1, n)  shared readout Linear(n->1) weight
    br: np.ndarray  # (1,)    shared readout bias

    def copy(self) -> "ParamsNQ":
        return ParamsNQ(self.W1.copy(), self.W2.copy(), self.b2.copy(),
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


class Control:
    """Parameter-matched classical control for arbitrary n descriptors."""

    def __init__(self, n_features: int, n_layers: int = 2) -> None:
        self.n = int(n_features)
        self.L = int(n_layers)
        self.h = hidden_width(self.L)
        self.n_block = 2 * self.n * self.h + self.n
        self.n_readout = self.n + 1
        self.n_total = self.n_block + self.n_readout

    def from_ravel(self, v: np.ndarray) -> ParamsNQ:
        v = np.asarray(v, dtype=np.float64)
        assert v.size == self.n_total, f"expected {self.n_total} params, got {v.size}"
        n, h = self.n, self.h
        i = 0
        W1 = v[i:i + h * n].reshape(h, n); i += h * n
        W2 = v[i:i + n * h].reshape(n, h); i += n * h
        b2 = v[i:i + n].reshape(n); i += n
        Wr = v[i:i + n].reshape(1, n); i += n
        br = v[i:i + 1].reshape(1); i += 1
        return ParamsNQ(W1, W2, b2, Wr, br)

    def init_params(self, seed: int, scheme: str = "glorot") -> ParamsNQ:
        """D-071 init. Draw ORDER (W1, W2, [b2 zeros], Wr, br) matches the frozen
        mlp.py, so n=4/h=2 is bit-identical. `scheme="glorot"` is the D-071
        primary; `scheme="small_angle"` matches the quantum small-angle init
        (used only if a D-072-style control is ever requested)."""
        if scheme not in ("glorot", "small_angle"):
            raise ValueError("scheme must be 'glorot' or 'small_angle'")
        n, h = self.n, self.h
        rng = np.random.default_rng(seed)

        def glorot(fan_out: int, fan_in: int) -> np.ndarray:
            limit = np.sqrt(6.0 / (fan_in + fan_out))
            return rng.uniform(-limit, limit, size=(fan_out, fan_in))

        if scheme == "glorot":
            W1 = glorot(h, n)          # Linear(n -> h), bias=False
            W2 = glorot(n, h)          # Linear(h -> n) weight
        else:
            W1 = 0.01 * rng.standard_normal((h, n))
            W2 = 0.01 * rng.standard_normal((n, h))
        b2 = np.zeros(n)               # zero bias in both schemes
        Wr = 0.01 * rng.standard_normal((1, n))
        br = 0.01 * rng.standard_normal((1,))
        return ParamsNQ(W1, W2, b2, Wr, br)

    def forward(self, p: ParamsNQ, X: np.ndarray, *, cache: bool = False):
        X = np.asarray(X, dtype=np.float64)
        z1 = X @ p.W1.T                 # (N, h)
        a1 = np.tanh(z1)
        z2 = a1 @ p.W2.T + p.b2         # (N, n)
        a2 = np.tanh(z2)                # (N, n) in [-1, 1]^n
        yhat = (a2 @ p.Wr.T + p.br).ravel()
        if cache:
            return yhat, (X, a1, a2)
        return yhat

    def backward(self, p: ParamsNQ, y: np.ndarray, yhat: np.ndarray, acts) -> ParamsNQ:
        X, a1, a2 = acts
        y = np.asarray(y, dtype=np.float64)
        N = X.shape[0]
        dyhat = (2.0 / N) * (yhat - y)          # (N,)
        dWr = (dyhat[:, None] * a2).sum(0).reshape(1, self.n)
        dbr = np.array([dyhat.sum()])
        da2 = dyhat[:, None] * p.Wr             # (N, n)
        dz2 = da2 * (1.0 - a2 * a2)             # (N, n)
        dW2 = dz2.T @ a1                        # (n, h)
        db2 = dz2.sum(0)                        # (n,)
        da1 = dz2 @ p.W2                        # (N, h)
        dz1 = da1 * (1.0 - a1 * a1)             # (N, h)
        dW1 = dz1.T @ X                         # (h, n)
        return ParamsNQ(dW1, dW2, db2, dWr, dbr)


@dataclasses.dataclass
class TrainResultNQ:
    params: ParamsNQ
    best_inner_val_mse: float
    best_epoch: int
    epochs_run: int
    stopped_early: bool
    n_inner_train: int
    n_inner_val: int


def train(X: np.ndarray, y: np.ndarray, *, n_features: int, init_seed: int,
          split_seed: int, lr: float = 1e-2, max_epochs: int = 3000,
          patience: int = 200, val_frac: float = 0.20,
          init_scheme: str = "glorot") -> TrainResultNQ:
    """D-071 training loop for the classical control at arbitrary n — identical
    structure to the frozen src.classical.mlp.train. `X` is already scaled; the
    fixed test set is never passed here."""
    X = np.asarray(X, dtype=np.float64); y = np.asarray(y, dtype=np.float64)
    n = X.shape[0]
    ctrl = Control(n_features)
    tr_idx, va_idx = inner_split(n, split_seed, val_frac=val_frac)
    Xtr, ytr = X[tr_idx], y[tr_idx]
    Xva, yva = X[va_idx], y[va_idx]

    p = ctrl.init_params(init_seed, scheme=init_scheme)
    opt = Adam(lr=lr)

    best = p.copy(); best_mse = float("inf"); best_epoch = -1
    since = 0; epochs_run = 0; stopped_early = False

    for epoch in range(max_epochs):
        epochs_run = epoch + 1
        yhat_tr, acts = ctrl.forward(p, Xtr, cache=True)
        grad = ctrl.backward(p, ytr, yhat_tr, acts)
        theta = opt.step(p.ravel(), grad.ravel())
        p = ctrl.from_ravel(theta)
        va_mse = mse_loss(ctrl.forward(p, Xva), yva)
        if va_mse < best_mse - 1e-12:
            best_mse = va_mse; best = p.copy(); best_epoch = epoch; since = 0
        else:
            since += 1
            if since >= patience:
                stopped_early = True
                break

    return TrainResultNQ(params=best, best_inner_val_mse=best_mse,
                         best_epoch=best_epoch, epochs_run=epochs_run,
                         stopped_early=stopped_early,
                         n_inner_train=len(tr_idx), n_inner_val=len(va_idx))
