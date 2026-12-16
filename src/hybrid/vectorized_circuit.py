"""
Batch-vectorized statevector forward + parameter-shift Jacobian for the hybrid
quantum layer (Phase 6 FAST PATH).

Why this exists
---------------
The frozen `src/quantum/reference_circuit.ReferenceCircuit` evaluates ONE sample
at a time (its statevector is a single 2**n vector). Training the hybrid arm
under D-071 means up to 3000 full-batch epochs over as many as 6452 compounds,
each epoch needing the circuit Jacobian — a per-sample Python loop (let alone
per-sample PennyLane QNode calls) is far too slow.

This module runs the SAME architecture F circuit with a leading BATCH axis, so
all B samples propagate through one set of NumPy array ops: the statevector is
(B, 2**n). It reuses the frozen `ReferenceCircuit` only for its architecture
decisions (n, L, ranges, data_reuploading, final_rot, entangle_final_layer and
`trainable_indices`); it does NOT modify any frozen source. Numerical parity
with `ReferenceCircuit` (and, transitively and directly, with PennyLane) is
proven in `scripts/test_hybrid_vectorized_parity.py`.

Conventions are inherited verbatim from the frozen modules:
  - qubit 0 is the most significant bit of the state index;
  - Rot(phi,theta,omega) = RZ(omega) @ RY(theta) @ RZ(phi);
  - CNOT ring control q -> target (q+r)%n;
  - AngleEmbedding = RY(x_q) on qubit q.

Gradients use the parameter-shift rule (exact for the RZ/RY/Rot angles), the
identical rule `ReferenceCircuit` uses, so the two agree to machine precision.
"""
from __future__ import annotations

import numpy as np

from src.quantum.reference_circuit import ReferenceCircuit

__all__ = ["VectorizedCircuit"]


def _ry_batch(angles: np.ndarray) -> np.ndarray:
    """RY gate per sample. angles: (B,) -> (B,2,2) complex."""
    a = np.asarray(angles, dtype=np.float64)
    c = np.cos(a / 2.0)
    s = np.sin(a / 2.0)
    g = np.zeros((a.shape[0], 2, 2), dtype=np.complex128)
    g[:, 0, 0] = c
    g[:, 0, 1] = -s
    g[:, 1, 0] = s
    g[:, 1, 1] = c
    return g


def _ry(theta: float) -> np.ndarray:
    c, s = np.cos(theta / 2.0), np.sin(theta / 2.0)
    return np.array([[c, -s], [s, c]], dtype=np.complex128)


def _rz(theta: float) -> np.ndarray:
    e = np.exp(-0.5j * theta)
    return np.array([[e, 0.0], [0.0, np.conj(e)]], dtype=np.complex128)


def _rot(phi: float, theta: float, omega: float) -> np.ndarray:
    return _rz(omega) @ _ry(theta) @ _rz(phi)


def _apply_1q_batched(state: np.ndarray, gate: np.ndarray, wire: int, n: int) -> np.ndarray:
    """Apply a 2x2 gate (shared, (2,2)) or per-sample ((B,2,2)) to `wire`.
    state: (B, 2**n) complex. Returns the same shape."""
    B = state.shape[0]
    st = state.reshape((B,) + (2,) * n)
    st = np.moveaxis(st, wire + 1, 1)          # (B, 2, rest...)
    shp = st.shape
    st2 = st.reshape(B, 2, -1)
    if gate.ndim == 2:
        out = np.einsum("ij,bjr->bir", gate, st2, optimize=True)
    else:
        out = np.einsum("bij,bjr->bir", gate, st2, optimize=True)
    out = out.reshape(shp)
    out = np.moveaxis(out, 1, wire + 1)
    return out.reshape(B, 2 ** n)


def _apply_cnot_batched(state: np.ndarray, control: int, target: int, n: int) -> np.ndarray:
    if control == target:
        raise ValueError("CNOT control and target must differ")
    B = state.shape[0]
    st = state.reshape((B,) + (2,) * n)
    idx = [slice(None)] * (n + 1)
    idx[control + 1] = 1
    block = st[tuple(idx)].copy()              # copy avoids in-place aliasing
    t_axis = target if target < control else target - 1
    st[tuple(idx)] = np.flip(block, axis=t_axis + 1)   # +1 for the batch axis
    return st.reshape(B, 2 ** n)


def _expval_z_batched(state: np.ndarray, wire: int, n: int) -> np.ndarray:
    """<Z_wire> per sample. Returns (B,)."""
    B = state.shape[0]
    probs = np.abs(state.reshape((B,) + (2,) * n)) ** 2
    axes = tuple(a + 1 for a in range(n) if a != wire)
    p = probs.sum(axis=axes)                   # (B, 2)
    return p[:, 0] - p[:, 1]


def _apply_Z_batched(state: np.ndarray, wire: int, n: int) -> np.ndarray:
    """Z_wire |state> : negate amplitudes whose bit on `wire` is 1. (B, 2**n)."""
    B = state.shape[0]
    st = state.reshape((B,) + (2,) * n).copy()
    idx = [slice(None)] * (n + 1)
    idx[wire + 1] = 1
    st[tuple(idx)] *= -1.0
    return st.reshape(B, 2 ** n)


# Generator matrices (-i * Pauli/2) for the adjoint derivative d/dtheta of a
# single-qubit rotation U(theta) = exp(-i theta P / 2): dU/dtheta = (-iP/2) U.
_GEN_RY = np.array([[0.0, -0.5], [0.5, 0.0]], dtype=np.complex128)        # -i Y/2
_GEN_RZ = np.array([[-0.5j, 0.0], [0.0, 0.5j]], dtype=np.complex128)      # -i Z/2


class VectorizedCircuit:
    """Batch-vectorized architecture-F circuit, defined by a frozen ReferenceCircuit."""

    def __init__(self, spec: ReferenceCircuit) -> None:
        self.spec = spec
        self.n = spec.n_qubits
        self.L = spec.n_layers
        self.ranges = spec.ranges
        self.data_reuploading = spec.data_reuploading
        self.final_rot = spec.final_rot
        self.entangle_final_layer = spec.entangle_final_layer
        self.trainable = spec.trainable_indices()
        self.n_trainable = len(self.trainable)

    def forward(self, X: np.ndarray, weights: np.ndarray) -> np.ndarray:
        """z = [<Z_0>..<Z_{n-1}>] for a batch. X: (B,n); weights: (L,n,3).
        Returns (B, n)."""
        X = np.asarray(X, dtype=np.float64)
        if X.ndim == 1:
            X = X[None, :]
        B, n = X.shape
        if n != self.n:
            raise ValueError(f"expected {self.n} features, got {n}")
        w = np.asarray(weights, dtype=np.float64)
        if w.shape != (self.L, self.n, 3):
            raise ValueError(f"expected weights {(self.L, self.n, 3)}, got {w.shape}")

        state = np.zeros((B, 2 ** n), dtype=np.complex128)
        state[:, 0] = 1.0
        for l in range(self.L):
            last = (l == self.L - 1)
            if l == 0 or self.data_reuploading:
                for q in range(n):
                    state = _apply_1q_batched(state, _ry_batch(X[:, q]), q, n)
            if last and self.final_rot == "rz_ry":
                for q in range(n):
                    state = _apply_1q_batched(state, _rz(w[l, q, 0]), q, n)
                    state = _apply_1q_batched(state, _ry(w[l, q, 1]), q, n)
            else:
                for q in range(n):
                    state = _apply_1q_batched(state, _rot(*w[l, q]), q, n)
            if (not last) or self.entangle_final_layer:
                r = self.ranges[l]
                for q in range(n):
                    state = _apply_cnot_batched(state, q, (q + r) % n, n)
        return np.stack([_expval_z_batched(state, q, n) for q in range(n)], axis=1)

    def jacobian(self, X: np.ndarray, weights: np.ndarray) -> np.ndarray:
        """dz/dtheta for every trainable param, by parameter shift.
        Returns (B, n, n_trainable); columns follow spec.trainable_indices().

        EXACT but SLOW (2*n_trainable batched forwards). Kept as the reference
        that `jacobian_adjoint` is parity-checked against; training uses the
        adjoint method."""
        X = np.asarray(X, dtype=np.float64)
        if X.ndim == 1:
            X = X[None, :]
        w = np.asarray(weights, dtype=np.float64)
        h = np.pi / 2.0
        cols = []
        for idx in self.trainable:
            wp = w.copy(); wp[idx] += h
            wm = w.copy(); wm[idx] -= h
            cols.append(0.5 * (self.forward(X, wp) - self.forward(X, wm)))
        return np.stack(cols, axis=2)

    # -- elementary-op decomposition (shared by the adjoint path) ---------
    def _op_list(self) -> list:
        """Circuit as an ordered list of ELEMENTARY ops, exactly matching
        `forward`. Each op is one of:
            ('ryf', wire, feat_index)      data-encoding RY(x_feat) (not trainable)
            ('rz',  wire, (l,q,k))         trainable RZ(weight)
            ('ry',  wire, (l,q,k))         trainable RY(weight)
            ('cnot', control, target)      CNOT
        A full Rot(phi,theta,omega)=RZ(omega)@RY(theta)@RZ(phi) is emitted as
        RZ(phi), RY(theta), RZ(omega) in application order, so the composed
        unitary is identical to `forward`'s single `_rot` matrix."""
        n = self.n
        ops: list = []
        for l in range(self.L):
            last = (l == self.L - 1)
            if l == 0 or self.data_reuploading:
                for q in range(n):
                    ops.append(("ryf", q, q))
            if last and self.final_rot == "rz_ry":
                for q in range(n):
                    ops.append(("rz", q, (l, q, 0)))
                    ops.append(("ry", q, (l, q, 1)))
            else:
                for q in range(n):
                    ops.append(("rz", q, (l, q, 0)))
                    ops.append(("ry", q, (l, q, 1)))
                    ops.append(("rz", q, (l, q, 2)))
            if (not last) or self.entangle_final_layer:
                r = self.ranges[l]
                for q in range(n):
                    ops.append(("cnot", q, (q + r) % n))
        return ops

    def _forward_state_ops(self, X: np.ndarray, w: np.ndarray, ops: list) -> np.ndarray:
        B, n = X.shape
        state = np.zeros((B, 2 ** n), dtype=np.complex128)
        state[:, 0] = 1.0
        for op in ops:
            kind = op[0]
            if kind == "ryf":
                state = _apply_1q_batched(state, _ry_batch(X[:, op[2]]), op[1], n)
            elif kind == "rz":
                state = _apply_1q_batched(state, _rz(w[op[2]]), op[1], n)
            elif kind == "ry":
                state = _apply_1q_batched(state, _ry(w[op[2]]), op[1], n)
            else:  # cnot
                state = _apply_cnot_batched(state, op[1], op[2], n)
        return state

    def jacobian_adjoint(self, X: np.ndarray, weights: np.ndarray) -> np.ndarray:
        """dz/dtheta for every trainable param by EXACT adjoint differentiation.

        Returns (B, n, n_trainable); columns follow spec.trainable_indices(),
        identical to `jacobian`. Cost is O(1) backward sweeps (a few
        forward-equivalents) regardless of the number of parameters, rather than
        the 2*n_trainable forwards of parameter shift. Parity with `jacobian`
        and with PennyLane is proven to machine precision in
        scripts/test_hybrid_vectorized_parity.py."""
        X = np.asarray(X, dtype=np.float64)
        if X.ndim == 1:
            X = X[None, :]
        w = np.asarray(weights, dtype=np.float64)
        B, n = X.shape
        P = self.n_trainable
        col = {idx: i for i, idx in enumerate(self.trainable)}
        ops = self._op_list()

        psi = self._forward_state_ops(X, w, ops)          # (B, 2**n)
        # phi[o] = Z_o |psi>, one bra-side state per observable
        phi = np.stack([_apply_Z_batched(psi, o, n) for o in range(n)], axis=0)  # (n,B,2^n)
        lam = psi.copy()
        J = np.zeros((B, n, P), dtype=np.float64)

        for op in reversed(ops):
            kind = op[0]
            if kind == "ryf":
                g = _ry_batch(-X[:, op[2]])               # U^dagger of RY(x)
                lam = _apply_1q_batched(lam, g, op[1], n)
                for o in range(n):
                    phi[o] = _apply_1q_batched(phi[o], g, op[1], n)
            elif kind in ("rz", "ry"):
                idx = op[2]; wire = op[1]
                gen = _GEN_RZ if kind == "rz" else _GEN_RY
                mu = _apply_1q_batched(lam, gen, wire, n)  # (-iP/2)|lam>
                ip = np.einsum("obi,bi->ob", np.conj(phi), mu, optimize=True)  # (n,B)
                J[:, :, col[idx]] = 2.0 * ip.real.T       # (B,n)
                udag = _rz(-w[idx]) if kind == "rz" else _ry(-w[idx])
                lam = _apply_1q_batched(lam, udag, wire, n)
                for o in range(n):
                    phi[o] = _apply_1q_batched(phi[o], udag, wire, n)
            else:  # cnot (self-inverse)
                lam = _apply_cnot_batched(lam, op[1], op[2], n)
                for o in range(n):
                    phi[o] = _apply_cnot_batched(phi[o], op[1], op[2], n)
        return J

    def vjp(self, X: np.ndarray, weights: np.ndarray,
            cotangent: np.ndarray) -> np.ndarray:
        """Reverse-mode vector-Jacobian product: given cotangent g[b,q] = dL/dz[b,q],
        return grad[p] = sum_{b,q} g[b,q] * dz[b,q]/dtheta_p, shape (n_trainable,).

        Single adjoint sweep with ONE combined bra-state phi_b = sum_q g[b,q] Z_q|psi_b>,
        so the cost is ~2 forward-equivalents regardless of n_qubits or n_params
        (vs the n-observable `jacobian_adjoint`). Equivalent to
        np.einsum('bq,bqp->p', cotangent, jacobian_adjoint(X, weights)); this
        identity is asserted in scripts/test_hybrid_vectorized_parity.py."""
        X = np.asarray(X, dtype=np.float64)
        if X.ndim == 1:
            X = X[None, :]
        w = np.asarray(weights, dtype=np.float64)
        g = np.asarray(cotangent, dtype=np.float64)
        B, n = X.shape
        P = self.n_trainable
        col = {idx: i for i, idx in enumerate(self.trainable)}
        ops = self._op_list()

        psi = self._forward_state_ops(X, w, ops)                 # (B, 2**n)
        # combined bra-state: phi_b = sum_q g[b,q] * Z_q |psi_b>
        phi = np.zeros_like(psi)
        for q in range(n):
            phi += g[:, q][:, None] * _apply_Z_batched(psi, q, n)
        lam = psi.copy()
        grad = np.zeros(P, dtype=np.float64)

        for op in reversed(ops):
            kind = op[0]
            if kind == "ryf":
                gm = _ry_batch(-X[:, op[2]])
                lam = _apply_1q_batched(lam, gm, op[1], n)
                phi = _apply_1q_batched(phi, gm, op[1], n)
            elif kind in ("rz", "ry"):
                idx = op[2]; wire = op[1]
                gen = _GEN_RZ if kind == "rz" else _GEN_RY
                mu = _apply_1q_batched(lam, gen, wire, n)
                ip = np.einsum("bi,bi->", np.conj(phi), mu, optimize=True)
                grad[col[idx]] = 2.0 * ip.real
                udag = _rz(-w[idx]) if kind == "rz" else _ry(-w[idx])
                lam = _apply_1q_batched(lam, udag, wire, n)
                phi = _apply_1q_batched(phi, udag, wire, n)
            else:  # cnot
                lam = _apply_cnot_batched(lam, op[1], op[2], n)
                phi = _apply_cnot_batched(phi, op[1], op[2], n)
        return grad
