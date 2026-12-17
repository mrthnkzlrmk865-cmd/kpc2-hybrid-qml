"""
n-qubit-parameterized hybrid quantum-classical model (Phase 7, D-074 n=8 extension).

This GENERALIZES the frozen-by-merge n=4 model in `src/hybrid/model.py` to an
arbitrary number of qubits/descriptors, with ZERO change to its behaviour at
n=4. It is a NEW module (not one of the frozen sources). It contains no
biological data and never reads the fixed test set.

Architecture (architecture F, n qubits, L layers, final_rot="rz_ry"):

    x (n scaled descriptors)
      -> AngleEmbedding(RY) -> architecture F circuit (3nL - n trainable params)
      -> z = [<Z_0>, ..., <Z_{n-1}>]            (each in [-1, 1])
      -> SHARED readout Linear(n, 1)  Wr:(1,n), br:(1,)   (n + 1) params
      -> yhat (scalar pIC50 prediction)

    trainable = (3nL - n)  (circuit)  +  (n + 1)  (readout)  =  3nL + 1

For n=4, L=2: 20 + 5 = 25 (identical to the frozen model.py).
For n=8, L=2: 40 + 9 = 49 (the D-074 extension; matched to the n=8 control).

The circuit forward and exact reverse-mode VJP come from the batch-vectorized
fast path `src/hybrid/vectorized_circuit.VectorizedCircuit`, which is
parity-checked to machine precision against the frozen `ReferenceCircuit` and
PennyLane at n=4 (scripts/test_hybrid_vectorized_parity.py) AND at n=8
(scripts/test_hybrid_vectorized_parity_n8.py). The optimizer (Adam) and the
inner-validation early-stopping split are REUSED verbatim from
`src/classical/mlp.py`, so the hybrid and classical arms run the IDENTICAL
D-071 protocol and differ only in the block and the init scheme.

Equivalence to the frozen n=4 model is asserted in
scripts/test_model_nq_equivalence.py (init params, forward, and full-MSE
gradient are bit-/machine-identical at n=4).
"""
from __future__ import annotations

import dataclasses

import numpy as np

from src.classical.mlp import Adam, inner_split, mse_loss
from src.quantum.reference_circuit import ARCHITECTURES, ReferenceCircuit
from src.hybrid.vectorized_circuit import VectorizedCircuit


def architecture_F(n_qubits: int, n_layers: int = 2) -> ReferenceCircuit:
    """Architecture F (range-1 ring, rz_ry 2-param final layer) at the given size."""
    return ReferenceCircuit(n_qubits, n_layers, **ARCHITECTURES["F_corr_range1_2p"])


@dataclasses.dataclass
class HybridParamsNQ:
    w_full: np.ndarray   # (L, n, 3) full weight tensor; only trainable slots updated
    Wr: np.ndarray       # (1, n) shared readout weight
    br: np.ndarray       # (1,)   shared readout bias

    def copy(self) -> "HybridParamsNQ":
        return HybridParamsNQ(self.w_full.copy(), self.Wr.copy(), self.br.copy())


class HybridModelNQ:
    """(3nL + 1)-parameter hybrid model for arbitrary n qubits / descriptors."""

    def __init__(self, n_qubits: int, n_layers: int = 2) -> None:
        self.n = int(n_qubits)
        self.L = int(n_layers)
        self.spec = architecture_F(self.n, self.L)
        self.vec = VectorizedCircuit(self.spec)
        self.trainable = self.spec.trainable_indices()        # 3nL - n triples
        self.n_circuit = len(self.trainable)
        self.n_readout = self.n + 1
        self.n_total = self.n_circuit + self.n_readout
        assert self.n_circuit == 3 * self.n * self.L - self.n
        assert self.n_total == 3 * self.n * self.L + 1

    # -- parameter <-> flat vector --------------------------------------
    def ravel(self, p: HybridParamsNQ) -> np.ndarray:
        theta = np.array([p.w_full[idx] for idx in self.trainable], dtype=np.float64)
        return np.concatenate([theta, p.Wr.ravel(), p.br.ravel()])

    def unravel(self, v: np.ndarray, template: HybridParamsNQ) -> HybridParamsNQ:
        v = np.asarray(v, dtype=np.float64)
        w_full = template.w_full.copy()
        for i, idx in enumerate(self.trainable):
            w_full[idx] = v[i]
        c = self.n_circuit
        Wr = v[c:c + self.n].reshape(1, self.n)
        br = v[c + self.n:c + self.n + 1].reshape(1)
        return HybridParamsNQ(w_full, Wr, br)

    def init_params(self, seed: int) -> HybridParamsNQ:
        """D-071 init: circuit 0.01*N(0,1) (small-angle), readout 0.01*N(0,1).
        The draw ORDER (w_full, then Wr, then br) matches the frozen n=4
        `HybridModel.init_params`, so n=4 is bit-identical."""
        rng = np.random.default_rng(seed)
        w_full = 0.01 * rng.standard_normal((self.L, self.n, 3))
        Wr = 0.01 * rng.standard_normal((1, self.n))
        br = 0.01 * rng.standard_normal((1,))
        return HybridParamsNQ(w_full, Wr, br)

    # -- forward / loss / grad ------------------------------------------
    def expectations(self, p: HybridParamsNQ, X: np.ndarray) -> np.ndarray:
        return self.vec.forward(X, p.w_full)                  # (B, n)

    def predict(self, p: HybridParamsNQ, X: np.ndarray) -> np.ndarray:
        z = self.expectations(p, X)
        return (z @ p.Wr.T + p.br).ravel()                    # (B,)

    def grad(self, p: HybridParamsNQ, X: np.ndarray, y: np.ndarray) -> np.ndarray:
        """Flat gradient of the MSE loss over all (3nL+1) trainable params."""
        X = np.asarray(X, dtype=np.float64); y = np.asarray(y, dtype=np.float64)
        N = X.shape[0]
        z = self.expectations(p, X)                           # (B, n)
        yhat = (z @ p.Wr.T + p.br).ravel()                    # (B,)
        dyhat = (2.0 / N) * (yhat - y)                        # (B,)
        grad_Wr = (dyhat[:, None] * z).sum(0)                 # (n,)
        grad_br = np.array([dyhat.sum()])                     # (1,)
        cotangent = dyhat[:, None] * p.Wr.reshape(1, self.n)  # (B, n)
        grad_theta = self.vec.vjp(X, p.w_full, cotangent)     # (3nL - n,)
        return np.concatenate([grad_theta, grad_Wr, grad_br])


@dataclasses.dataclass
class HybridTrainResultNQ:
    params: HybridParamsNQ
    best_inner_val_mse: float
    best_epoch: int
    epochs_run: int
    stopped_early: bool
    n_inner_train: int
    n_inner_val: int


def train(X: np.ndarray, y: np.ndarray, *, n_qubits: int, init_seed: int,
          split_seed: int, lr: float = 1e-2, max_epochs: int = 3000,
          patience: int = 200, val_frac: float = 0.20,
          init_params: HybridParamsNQ | None = None) -> HybridTrainResultNQ:
    """D-071 training loop for the hybrid arm at arbitrary n — identical
    structure to src.classical.mlp.train and src.hybrid.model.train (same Adam,
    same inner split, same early stopping). `X` is the already-scaled training
    subsample; the fixed test set is never passed here."""
    X = np.asarray(X, dtype=np.float64); y = np.asarray(y, dtype=np.float64)
    n = X.shape[0]
    model = HybridModelNQ(n_qubits)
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

    return HybridTrainResultNQ(params=best, best_inner_val_mse=best_mse,
                               best_epoch=best_epoch, epochs_run=epochs_run,
                               stopped_early=stopped_early,
                               n_inner_train=len(tr_idx), n_inner_val=len(va_idx))
