"""
Dependency-free statevector simulator for the hybrid QNN's quantum layer.

PURPOSE
-------
This module exists for two reasons:

1. Phase 8 (barren-plateau / gradient diagnostics) does **not** require any
   dataset. Gradient variance at initialization is a property of the circuit
   ansatz, the observable and the initialization distribution only. It can
   therefore be measured before any ChEMBL data exists.
2. It is an *independent reference implementation*. When PennyLane becomes
   available, the PennyLane circuit must be cross-checked against this module
   (see `tests/test_against_pennylane.py` in the project plan). Agreement
   between two independent implementations is evidence against silent
   implementation bugs, which are the most common source of bogus QML results.

SCOPE AND LIMITS
----------------
- Pure state, noiseless, exact expectation values (no shot noise).
- Intended for n_qubits <= 12. Memory is 2**n complex128.
- This is NOT a replacement for PennyLane in the main training pipeline;
  it has no autodiff. Gradients here use the parameter-shift rule, which is
  exact for the single-qubit rotation gates used below.

CONVENTIONS (chosen to match PennyLane so results are comparable)
-----------------------------------------------------------------
- Qubit 0 is the most significant bit of the state index, matching
  PennyLane's `wires=[0,1,...]` ordering.
- `Rot(phi, theta, omega) = RZ(omega) @ RY(theta) @ RZ(phi)`, i.e. RZ(phi) is
  applied first. This is PennyLane's `qml.Rot` convention.
- `StronglyEntanglingLayers(weights)` with `weights.shape == (L, n, 3)`:
  for each layer l, apply `Rot(*weights[l, q])` to every qubit q, then apply
  a ring of CNOTs with control q and target (q + r_l) % n, where r_l is the
  layer's range. Default ranges are `r_l = (l % (n - 1)) + 1`, which is
  PennyLane's default.
- `AngleEmbedding(features, rotation='Y')` applies RY(f_q) to qubit q.

REFERENCES (for the methods used, not for any claimed result)
-------------------------------------------------------------
- Schuld et al., "Circuit-centric quantum classifiers" (strongly entangling ansatz).
- Mitarai et al. / Schuld et al., parameter-shift rule.
- Cerezo et al., "Cost function dependent barren plateaus" (local vs global observables).
- Perez-Salinas et al., "Data re-uploading for a universal quantum classifier".
"""

from __future__ import annotations

import numpy as np

__all__ = [
    "QuantumLayer",
    "default_ranges",
    "small_angle_init",
    "uniform_init",
]


# --------------------------------------------------------------------------
# Single-qubit gate matrices
# --------------------------------------------------------------------------

def _ry(theta: float) -> np.ndarray:
    c, s = np.cos(theta / 2.0), np.sin(theta / 2.0)
    return np.array([[c, -s], [s, c]], dtype=np.complex128)


def _rz(theta: float) -> np.ndarray:
    e = np.exp(-0.5j * theta)
    return np.array([[e, 0.0], [0.0, np.conj(e)]], dtype=np.complex128)


def _rot(phi: float, theta: float, omega: float) -> np.ndarray:
    """PennyLane qml.Rot convention: RZ(omega) @ RY(theta) @ RZ(phi)."""
    return _rz(omega) @ _ry(theta) @ _rz(phi)


# --------------------------------------------------------------------------
# Statevector primitives
# --------------------------------------------------------------------------

def _apply_1q(state: np.ndarray, gate: np.ndarray, wire: int, n: int) -> np.ndarray:
    """Apply a 2x2 gate to `wire`, treating qubit 0 as the most significant bit."""
    state = state.reshape([2] * n)
    state = np.tensordot(gate, state, axes=([1], [wire]))
    # tensordot puts the contracted result axis first; move it back into place.
    state = np.moveaxis(state, 0, wire)
    return state.reshape(-1)


def _apply_cnot(state: np.ndarray, control: int, target: int, n: int) -> np.ndarray:
    if control == target:
        raise ValueError("CNOT control and target must differ")
    state = state.reshape([2] * n)
    # Select the control==1 subspace and swap target amplitudes within it.
    idx_c1 = [slice(None)] * n
    idx_c1[control] = 1
    block = state[tuple(idx_c1)]              # shape: 2**(n-1) spread over n-1 axes
    t_axis = target if target < control else target - 1
    state[tuple(idx_c1)] = np.flip(block, axis=t_axis)
    return state.reshape(-1)


def _expval_z(state: np.ndarray, wire: int, n: int) -> float:
    """<Z_wire> for a normalized state."""
    probs = np.abs(state.reshape([2] * n)) ** 2
    axes = tuple(a for a in range(n) if a != wire)
    p = probs.sum(axis=axes)                  # [p(0), p(1)] on `wire`
    return float(p[0] - p[1])


def _expval_z_global(state: np.ndarray, n: int) -> float:
    """<Z_0 ⊗ Z_1 ⊗ ... ⊗ Z_{n-1}> = sum_k (-1)^{popcount(k)} |amp_k|^2."""
    probs = np.abs(state) ** 2
    k = np.arange(probs.size, dtype=np.uint64)
    parity = np.zeros(probs.size, dtype=np.int64)
    for b in range(n):
        parity ^= ((k >> np.uint64(b)) & np.uint64(1)).astype(np.int64)
    signs = 1 - 2 * parity
    return float(np.dot(signs, probs))


# --------------------------------------------------------------------------
# Initializers
# --------------------------------------------------------------------------

def default_ranges(n_qubits: int, n_layers: int) -> list[int]:
    """PennyLane's default StronglyEntanglingLayers ranges."""
    if n_qubits < 2:
        return [0] * n_layers
    return [(l % (n_qubits - 1)) + 1 for l in range(n_layers)]


def small_angle_init(n_layers: int, n_qubits: int, scale: float,
                     rng: np.random.Generator) -> np.ndarray:
    """Near-identity initialization: weights ~ scale * N(0, 1)."""
    return scale * rng.standard_normal((n_layers, n_qubits, 3))


def uniform_init(n_layers: int, n_qubits: int,
                 rng: np.random.Generator) -> np.ndarray:
    """Haar-like / 'textbook' initialization: weights ~ U(0, 2*pi)."""
    return rng.uniform(0.0, 2.0 * np.pi, size=(n_layers, n_qubits, 3))


# --------------------------------------------------------------------------
# The quantum layer
# --------------------------------------------------------------------------

class QuantumLayer:
    """
    Circuit:

        for l in range(n_layers):
            if data_reuploading or l == 0:
                AngleEmbedding(features, rotation='Y')
            StronglyEntanglingLayers(weights[l])
        measure observable

    Parameters
    ----------
    n_qubits : int
    n_layers : int
    data_reuploading : bool
        If True, re-encode `features` before every entangling layer
        (Perez-Salinas et al.). If False, encode once at the start.
    observable : {"local", "global"}
        "local"  -> returns the vector [<Z_0>, ..., <Z_{n-1}>]; the scalar cost
                    used for gradient diagnostics is <Z_0>.
        "global" -> returns the single value <Z_0 ⊗ ... ⊗ Z_{n-1}>.
        This distinction is the subject of the Phase 8 experiment: global
        observables are the ones associated with cost-function-induced
        barren plateaus (Cerezo et al.).
    ranges : list[int] | None
        CNOT ring ranges per layer. Defaults to PennyLane's scheme.
    """

    def __init__(self, n_qubits: int, n_layers: int, *,
                 data_reuploading: bool = True,
                 observable: str = "local",
                 ranges: list[int] | None = None) -> None:
        if observable not in ("local", "global"):
            raise ValueError("observable must be 'local' or 'global'")
        if n_qubits < 2:
            raise ValueError("n_qubits must be >= 2")
        self.n_qubits = int(n_qubits)
        self.n_layers = int(n_layers)
        self.data_reuploading = bool(data_reuploading)
        self.observable = observable
        self.ranges = ranges if ranges is not None else default_ranges(n_qubits, n_layers)
        if len(self.ranges) != self.n_layers:
            raise ValueError("len(ranges) must equal n_layers")

    # -- shapes -----------------------------------------------------------
    @property
    def weight_shape(self) -> tuple[int, int, int]:
        return (self.n_layers, self.n_qubits, 3)

    @property
    def n_params(self) -> int:
        return self.n_layers * self.n_qubits * 3

    # -- forward ----------------------------------------------------------
    def state(self, features: np.ndarray, weights: np.ndarray) -> np.ndarray:
        n = self.n_qubits
        features = np.asarray(features, dtype=np.float64).reshape(-1)
        if features.size != n:
            raise ValueError(f"expected {n} features, got {features.size}")
        weights = np.asarray(weights, dtype=np.float64)
        if weights.shape != self.weight_shape:
            raise ValueError(f"expected weights {self.weight_shape}, got {weights.shape}")

        state = np.zeros(2 ** n, dtype=np.complex128)
        state[0] = 1.0

        for l in range(self.n_layers):
            if l == 0 or self.data_reuploading:
                for q in range(n):
                    state = _apply_1q(state, _ry(features[q]), q, n)
            for q in range(n):
                state = _apply_1q(state, _rot(*weights[l, q]), q, n)
            r = self.ranges[l]
            if r % n != 0:
                for q in range(n):
                    state = _apply_cnot(state, q, (q + r) % n, n)
        return state

    def forward(self, features: np.ndarray, weights: np.ndarray) -> np.ndarray:
        """Return the measured observable(s) as a 1-D array."""
        state = self.state(features, weights)
        if self.observable == "local":
            return np.array([_expval_z(state, q, self.n_qubits)
                             for q in range(self.n_qubits)])
        return np.array([_expval_z_global(state, self.n_qubits)])

    def cost(self, features: np.ndarray, weights: np.ndarray) -> float:
        """
        Scalar cost used for gradient diagnostics.

        local  -> <Z_0>            (a single-qubit, i.e. local, observable)
        global -> <Z_0...Z_{n-1}>  (an n-body, i.e. global, observable)

        Note: this is deliberately the raw expectation value, not a training
        loss. Gradient-variance scaling with n and depth is a property of the
        observable and ansatz; wrapping it in MSE against a label rescales the
        gradient but does not change the concentration behaviour being studied.
        """
        return float(self.forward(features, weights)[0])

    # -- gradients --------------------------------------------------------
    def grad_param(self, features: np.ndarray, weights: np.ndarray,
                   index: tuple[int, int, int]) -> float:
        """
        Exact derivative of `cost` w.r.t. a single weight, by parameter shift.

        For a gate generated by a Pauli (eigenvalues +-1/2):
            d<O>/dtheta = [ <O>(theta + pi/2) - <O>(theta - pi/2) ] / 2
        """
        shift = np.pi / 2.0
        wp = np.array(weights, dtype=np.float64, copy=True)
        wm = np.array(weights, dtype=np.float64, copy=True)
        wp[index] += shift
        wm[index] -= shift
        return 0.5 * (self.cost(features, wp) - self.cost(features, wm))

    def grad_all(self, features: np.ndarray, weights: np.ndarray) -> np.ndarray:
        """Full parameter-shift gradient. Costs 2 * n_params circuit evaluations."""
        g = np.zeros(self.weight_shape, dtype=np.float64)
        for l in range(self.n_layers):
            for q in range(self.n_qubits):
                for k in range(3):
                    g[l, q, k] = self.grad_param(features, weights, (l, q, k))
        return g
