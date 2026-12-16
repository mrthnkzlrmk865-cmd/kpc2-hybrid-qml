"""
Hybrid quantum-classical model for the D-071 training protocol (Phase 6).

Architecture (D-071, architecture F n=4/L=2):

    x (4 scaled descriptors)
      -> AngleEmbedding(RY) -> architecture F circuit (20 trainable params)
      -> z = [<Z_0>, <Z_1>, <Z_2>, <Z_3>]          (each in [-1, 1])
      -> SHARED readout Linear(4,1)  Wr:(1,4), br:(1,)   5 params
      -> yhat (scalar pIC50 prediction)

    trainable = 20 (circuit) + 5 (shared readout) = 25  (== classical control)

The circuit forward and parameter-shift Jacobian come from the batch-vectorized
fast path (src/hybrid/vectorized_circuit.py), which is parity-checked to machine
precision against the frozen ReferenceCircuit and PennyLane
(scripts/test_hybrid_vectorized_parity.py). The optimizer (Adam) and the
inner-validation early-stopping split are REUSED from src/classical/mlp.py, so
the hybrid and classical arms run the IDENTICAL D-071 protocol and differ only
in the block (quantum circuit vs tanh/tanh) and the init scheme.

This module is NEW (not a frozen source). It contains no biological data.
"""
from __future__ import annotations

import dataclasses

import numpy as np

from src.classical.mlp import Adam, inner_split, mse_loss
from src.quantum.reference_circuit import ARCHITECTURES, ReferenceCircuit
from src.hybrid.vectorized_circuit import VectorizedCircuit

N_QUBITS = 4
N_LAYERS = 2
N_CIRCUIT_TRAINABLE = 20
N_READOUT_PARAMS = 5
N_TOTAL_PARAMS = 25


def architecture_F() -> ReferenceCircuit:
    return ReferenceCircuit(N_QUBITS, N_LAYERS, **ARCHITECTURES["F_corr_range1_2p"])


@dataclasses.dataclass
class HybridParams:
    w_full: np.ndarray   # (L, n, 3) full weight tensor; only trainable slots are updated
    Wr: np.ndarray       # (1, 4) shared readout weight
    br: np.ndarray       # (1,)   shared readout bias

    def copy(self) -> "HybridParams":
        return HybridParams(self.w_full.copy(), self.Wr.copy(), self.br.copy())


class HybridModel:
    """25-parameter hybrid model (20 circuit + 5 shared readout)."""

    def __init__(self) -> None:
        self.spec = architecture_F()
        self.vec = VectorizedCircuit(self.spec)
        self.trainable = self.spec.trainable_indices()   # 20 (l,q,k) triples
        assert len(self.trainable) == N_CIRCUIT_TRAINABLE

    # -- parameter <-> flat vector --------------------------------------
    def ravel(self, p: HybridParams) -> np.ndarray:
        theta = np.array([p.w_full[idx] for idx in self.trainable], dtype=np.float64)
        return np.concatenate([theta, p.Wr.ravel(), p.br.ravel()])

    def unravel(self, v: np.ndarray, template: HybridParams) -> HybridParams:
        v = np.asarray(v, dtype=np.float64)
        w_full = template.w_full.copy()
        for i, idx in enumerate(self.trainable):
            w_full[idx] = v[i]
        Wr = v[20:24].reshape(1, 4)
        br = v[24:25].reshape(1)
        return HybridParams(w_full, Wr, br)

    def init_params(self, seed: int) -> HybridParams:
        """D-071 init: circuit 0.01*N(0,1) (small-angle), readout 0.01*N(0,1) both arms."""
        rng = np.random.default_rng(seed)
        w_full = 0.01 * rng.standard_normal((N_LAYERS, N_QUBITS, 3))
        Wr = 0.01 * rng.standard_normal((1, 4))
        br = 0.01 * rng.standard_normal((1,))
        return HybridParams(w_full, Wr, br)

    # -- forward / loss / grad ------------------------------------------
    def expectations(self, p: HybridParams, X: np.ndarray) -> np.ndarray:
        return self.vec.forward(X, p.w_full)             # (B, 4)

    def predict(self, p: HybridParams, X: np.ndarray) -> np.ndarray:
        z = self.expectations(p, X)
        return (z @ p.Wr.T + p.br).ravel()               # (B,)

    def grad(self, p: HybridParams, X: np.ndarray, y: np.ndarray) -> np.ndarray:
        """Flat gradient of the MSE loss over all 25 trainable params."""
        X = np.asarray(X, dtype=np.float64); y = np.asarray(y, dtype=np.float64)
        N = X.shape[0]
        z = self.expectations(p, X)                      # (B, 4)
        yhat = (z @ p.Wr.T + p.br).ravel()               # (B,)
        dyhat = (2.0 / N) * (yhat - y)                   # (B,)
        grad_Wr = (dyhat[:, None] * z).sum(0)            # (4,)
        grad_br = np.array([dyhat.sum()])                # (1,)
        # circuit params: exact reverse-mode VJP with cotangent dL/dz = dyhat * Wr
        cotangent = dyhat[:, None] * p.Wr.reshape(1, 4)  # (B, 4)
        grad_theta = self.vec.vjp(X, p.w_full, cotangent)       # (20,)
        return np.concatenate([grad_theta, grad_Wr, grad_br])


@dataclasses.dataclass
class HybridTrainResult:
    params: HybridParams
    best_inner_val_mse: float
    best_epoch: int
    epochs_run: int
    stopped_early: bool
    n_inner_train: int
    n_inner_val: int


def train(X: np.ndarray, y: np.ndarray, *, init_seed: int, split_seed: int,
          lr: float = 1e-2, max_epochs: int = 3000, patience: int = 200,
          val_frac: float = 0.20, init_params: HybridParams | None = None
          ) -> HybridTrainResult:
    """D-071 training loop for the hybrid arm — identical structure to
    src.classical.mlp.train (same Adam, same inner split, same early stopping).
    `X` is the already-scaled training subsample. The fixed test set is never
    passed here. `init_params` overrides the default init (used for the
    small-angle/sensitivity arms)."""
    X = np.asarray(X, dtype=np.float64); y = np.asarray(y, dtype=np.float64)
    n = X.shape[0]
    model = HybridModel()
    tr_idx, va_idx = inner_split(n, split_seed, val_frac=val_frac)
    Xtr, ytr = X[tr_idx], y[tr_idx]
    Xva, yva = X[va_idx], y[va_idx]

    p = model.init_params(init_seed) if init_params is None else init_params.copy()
    opt = Adam(lr=lr)

    best = p.copy(); best_mse = float("inf"); best_epoch = -1
    since = 0; epochs_run = 0; stopped_early = False

    for epoch in range(max_epochs):
        epochs_run = epoch + 1
        g = model.grad(p, Xtr, ytr)
        theta = opt.step(model.ravel(p), g)
        p = model.unravel(theta, p)
        va_mse = mse_loss(model.predict(p, Xva), yva)
        if va_mse < best_mse - 1e-12:
            best_mse = va_mse; best = p.copy(); best_epoch = epoch; since = 0
        else:
            since += 1
            if since >= patience:
                stopped_early = True
                break

    return HybridTrainResult(params=best, best_inner_val_mse=best_mse,
                             best_epoch=best_epoch, epochs_run=epochs_run,
                             stopped_early=stopped_early,
                             n_inner_train=len(tr_idx), n_inner_val=len(va_idx))
