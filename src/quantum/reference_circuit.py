"""
Phase 8B — corrected reference circuit for the proposed hybrid architecture.

RELATIONSHIP TO `numpy_sim.QuantumLayer`
----------------------------------------
`numpy_sim.QuantumLayer` is PRESERVED UNCHANGED for reproducibility of the
Phase 8 results. It has two properties that make it unsuitable as the
project's reference implementation going forward:

  1. It returns a single scalar cost (<Z_0> or the global parity), not the
     full measurement vector the architecture actually uses.
  2. It can only disable entanglement by setting a layer's range to a
     multiple of n_qubits. PennyLane REJECTS such a range
     ("Ranges must not be zero nor divisible by the number of wires"),
     so that configuration is not expressible in PennyLane and must not be
     used as the definition of the corrected ansatz.

This module implements the architecture explicitly, with the final layer's
entanglement controlled by a boolean rather than by an out-of-range value.
It is verified to reproduce `QuantumLayer` exactly when configured to match.

CIRCUIT
-------
    for l in range(n_layers):
        if l == 0 or data_reuploading:
            AngleEmbedding(x, rotation='Y')        # RY(x_q) on each qubit q
        apply trainable single-qubit rotations     # see `final_rot`
        if l < n_layers - 1 or entangle_final_layer:
            CNOT ring: control q, target (q + ranges[l]) % n, for all q
    measure z = [<Z_0>, <Z_1>, ..., <Z_{n-1}>]            # FULL vector

Classical readout (outside the circuit):
    prediction = readout_w . z + readout_b          # Linear(n_qubits, 1)

PARAMETER ORDERING (must match the PennyLane implementation exactly)
--------------------------------------------------------------------
Weights are stored as an array of shape (n_layers, n_qubits, 3). Entry
[l, q, :] = (phi, theta, omega) for the rotation on qubit q in layer l.

  final_rot="full"    every layer applies Rot(phi, theta, omega)
                      = RZ(omega) @ RY(theta) @ RZ(phi), PennyLane's
                      convention (RZ(phi) applied FIRST).
                      Trainable parameters: 3 * n_layers * n_qubits.

  final_rot="rz_ry"   all but the final layer apply the full Rot; the FINAL
                      layer applies only RZ(phi) then RY(theta). The final
                      layer's omega slot still exists in the array (so array
                      shapes and indices are stable across variants) but is
                      NOT applied and NOT counted as trainable.
                      Trainable parameters: 3*n_layers*n_qubits - n_qubits.

`trainable_indices()` returns the (l, q, k) triples that are actually
trainable, in a fixed, documented order.

CONVENTIONS INHERITED FROM `numpy_sim` (verified against PennyLane source)
---------------------------------------------------------------------------
- Qubit 0 is the most significant bit of the state index.
- Rot(phi, theta, omega) = RZ(omega) @ RY(theta) @ RZ(phi).
- The CNOT ring runs control q -> target (q + r) % n for q = 0..n-1.
- Default range schedule r_l = (l mod (n-1)) + 1, which matches PennyLane's
  SOURCE (its docstring states "r = l mod M", which the source contradicts).

The gate primitives are imported from `numpy_sim` rather than reimplemented,
so both modules share the same validated building blocks.
"""

from __future__ import annotations

import numpy as np

from .numpy_sim import _apply_1q, _apply_cnot, _expval_z, _ry, _rot, _rz

__all__ = [
    "ReferenceCircuit",
    "pennylane_default_ranges",
    "fixed_ranges",
    "validate_ranges",
    "ARCHITECTURES",
]


# ---------------------------------------------------------------------------
# Entanglement schedules
# ---------------------------------------------------------------------------

def pennylane_default_ranges(n_qubits: int, n_layers: int) -> list[int]:
    """
    PennyLane's default StronglyEntanglingLayers schedule, per its SOURCE:

        ranges = tuple((l % (len(wires) - 1)) + 1 for l in range(L))

    Note the PennyLane docstring says "r = l mod M", which disagrees with the
    implementation. The implementation is authoritative.
    """
    if n_qubits < 2:
        return [0] * n_layers
    return [(l % (n_qubits - 1)) + 1 for l in range(n_layers)]


def fixed_ranges(n_qubits: int, n_layers: int, r: int = 1) -> list[int]:
    """A constant range for every layer (e.g. the nearest-neighbour ring)."""
    return [int(r)] * n_layers


def validate_ranges(ranges: list[int], n_qubits: int) -> None:
    """
    Reject range schedules PennyLane would reject.

    PennyLane raises when `r % n_wires == 0`:
        "Ranges must not be zero nor divisible by the number of wires"

    Enforcing the same rule here guarantees that any configuration this
    simulator accepts is expressible in PennyLane. This is what prevents a
    repeat of the Phase 8 situation, where entanglement was disabled with
    `ranges=[n]` — valid in the old simulator, invalid in PennyLane.
    """
    for r in ranges:
        if n_qubits > 1 and r % n_qubits == 0:
            raise ValueError(
                f"range {r} is divisible by n_qubits={n_qubits}; PennyLane "
                f"rejects this. To omit entanglement use "
                f"entangle_final_layer=False, not an out-of-range value."
            )


# ---------------------------------------------------------------------------
# The circuit
# ---------------------------------------------------------------------------

class ReferenceCircuit:
    """
    Parameters
    ----------
    n_qubits, n_layers : int
    data_reuploading : bool
        Re-encode the features before every layer's rotations.
    schedule : {"pennylane_default", "fixed_1"} or explicit list[int]
        Entanglement ranges. An explicit list is validated against
        PennyLane's rule.
    entangle_final_layer : bool
        If False, no entangling gates are applied after the final rotation
        layer. This is the Phase 8B correction, expressed explicitly.
    final_rot : {"full", "rz_ry"}
        Rotation parameterization of the FINAL layer. See module docstring.
    """

    def __init__(self, n_qubits: int, n_layers: int, *,
                 data_reuploading: bool = True,
                 schedule: str | list[int] = "pennylane_default",
                 entangle_final_layer: bool = False,
                 final_rot: str = "full") -> None:
        if n_qubits < 2:
            raise ValueError("n_qubits must be >= 2")
        if n_layers < 1:
            raise ValueError("n_layers must be >= 1")
        if final_rot not in ("full", "rz_ry"):
            raise ValueError("final_rot must be 'full' or 'rz_ry'")

        self.n_qubits = int(n_qubits)
        self.n_layers = int(n_layers)
        self.data_reuploading = bool(data_reuploading)
        self.entangle_final_layer = bool(entangle_final_layer)
        self.final_rot = final_rot

        if isinstance(schedule, str):
            if schedule == "pennylane_default":
                self.ranges = pennylane_default_ranges(n_qubits, n_layers)
            elif schedule == "fixed_1":
                self.ranges = fixed_ranges(n_qubits, n_layers, 1)
            else:
                raise ValueError(f"unknown schedule {schedule!r}")
            self.schedule_name = schedule
        else:
            self.ranges = [int(r) for r in schedule]
            self.schedule_name = "explicit"
            if len(self.ranges) != self.n_layers:
                raise ValueError("len(schedule) must equal n_layers")
        validate_ranges(self.ranges, self.n_qubits)

    # -- shapes and parameter bookkeeping ---------------------------------
    @property
    def weight_shape(self) -> tuple[int, int, int]:
        return (self.n_layers, self.n_qubits, 3)

    def trainable_indices(self) -> list[tuple[int, int, int]]:
        """
        (l, q, k) triples that actually affect the circuit, in fixed order:
        layer-major, then qubit, then k = 0(phi), 1(theta), 2(omega).

        With final_rot="rz_ry" the final layer's k=2 entries are omitted.
        """
        idx = []
        for l in range(self.n_layers):
            last = (l == self.n_layers - 1)
            ks = (0, 1) if (last and self.final_rot == "rz_ry") else (0, 1, 2)
            for q in range(self.n_qubits):
                for k in ks:
                    idx.append((l, q, k))
        return idx

    @property
    def n_trainable(self) -> int:
        return len(self.trainable_indices())

    def describe(self) -> dict:
        return {
            "n_qubits": self.n_qubits,
            "n_layers": self.n_layers,
            "data_reuploading": self.data_reuploading,
            "schedule_name": self.schedule_name,
            "ranges": list(self.ranges),
            "entangle_final_layer": self.entangle_final_layer,
            "final_rot": self.final_rot,
            "n_trainable": self.n_trainable,
            "n_weight_slots": int(np.prod(self.weight_shape)),
        }

    # -- forward ----------------------------------------------------------
    def state(self, features: np.ndarray, weights: np.ndarray) -> np.ndarray:
        n = self.n_qubits
        x = np.asarray(features, dtype=np.float64).reshape(-1)
        if x.size != n:
            raise ValueError(f"expected {n} features, got {x.size}")
        w = np.asarray(weights, dtype=np.float64)
        if w.shape != self.weight_shape:
            raise ValueError(f"expected weights {self.weight_shape}, got {w.shape}")

        state = np.zeros(2 ** n, dtype=np.complex128)
        state[0] = 1.0

        for l in range(self.n_layers):
            last = (l == self.n_layers - 1)
            if l == 0 or self.data_reuploading:
                for q in range(n):
                    state = _apply_1q(state, _ry(x[q]), q, n)

            if last and self.final_rot == "rz_ry":
                # RZ(phi) then RY(theta); NO trailing RZ(omega).
                for q in range(n):
                    state = _apply_1q(state, _rz(w[l, q, 0]), q, n)
                    state = _apply_1q(state, _ry(w[l, q, 1]), q, n)
            else:
                for q in range(n):
                    state = _apply_1q(state, _rot(*w[l, q]), q, n)

            if (not last) or self.entangle_final_layer:
                r = self.ranges[l]
                for q in range(n):
                    state = _apply_cnot(state, q, (q + r) % n, n)
        return state

    def forward(self, features: np.ndarray, weights: np.ndarray) -> np.ndarray:
        """FULL measurement vector z = [<Z_0>, ..., <Z_{n-1}>], shape (n,)."""
        s = self.state(features, weights)
        return np.array([_expval_z(s, q, self.n_qubits)
                         for q in range(self.n_qubits)])

    def predict(self, features: np.ndarray, weights: np.ndarray,
                readout_w: np.ndarray, readout_b: float = 0.0) -> float:
        """Scalar output of Linear(n_qubits, 1) applied to the full z vector."""
        return float(np.dot(np.asarray(readout_w, dtype=np.float64),
                            self.forward(features, weights)) + readout_b)

    # -- gradients --------------------------------------------------------
    def _shifted(self, features, weights, index, shift):
        w = np.array(weights, dtype=np.float64, copy=True)
        w[index] += shift
        return self.forward(features, w)

    def grad_observables(self, features: np.ndarray, weights: np.ndarray,
                         index: tuple[int, int, int]) -> np.ndarray:
        """
        d z / d theta_index, shape (n_qubits,), by the parameter-shift rule.

        Exact for RZ/RY/Rot angles (Pauli generators, eigenvalues +-1/2):
            df/dtheta = [f(theta + pi/2) - f(theta - pi/2)] / 2
        Costs 2 circuit evaluations regardless of n_qubits, because one
        evaluation yields the whole measurement vector.
        """
        h = np.pi / 2.0
        return 0.5 * (self._shifted(features, weights, index, h)
                      - self._shifted(features, weights, index, -h))

    def jacobian(self, features: np.ndarray, weights: np.ndarray) -> np.ndarray:
        """
        Full Jacobian dz_i/dtheta_p, shape (n_qubits, n_trainable).
        Columns follow `trainable_indices()` order.
        """
        cols = [self.grad_observables(features, weights, idx)
                for idx in self.trainable_indices()]
        return np.stack(cols, axis=1)

    def readout_gradient(self, features: np.ndarray, weights: np.ndarray,
                         readout_w: np.ndarray) -> np.ndarray:
        """
        d(prediction)/d theta_p for every trainable p, shape (n_trainable,).

        Since prediction = w . z + b, this is w^T J. The bias does not appear.
        """
        return np.asarray(readout_w, dtype=np.float64) @ self.jacobian(
            features, weights)


# ---------------------------------------------------------------------------
# The architecture variants compared in Phase 8B
# ---------------------------------------------------------------------------
# A controlled 2x3 factorial:
#   entanglement schedule  x  final-layer treatment
# Changing one factor at a time is what licenses attributing a difference to
# that factor.
ARCHITECTURES: dict[str, dict] = {
    # --- historical: entangling ring after EVERY layer, full Rot ---
    "A_hist_default_ring": dict(schedule="pennylane_default",
                                entangle_final_layer=True, final_rot="full"),
    "B_hist_range1_ring": dict(schedule="fixed_1",
                               entangle_final_layer=True, final_rot="full"),
    # --- corrected: no entanglement after the final rotation layer ---
    "C_corr_default_3p": dict(schedule="pennylane_default",
                              entangle_final_layer=False, final_rot="full"),
    "D_corr_range1_3p": dict(schedule="fixed_1",
                             entangle_final_layer=False, final_rot="full"),
    # --- corrected + 2-parameter final rotation (drops the final omega) ---
    "E_corr_default_2p": dict(schedule="pennylane_default",
                              entangle_final_layer=False, final_rot="rz_ry"),
    "F_corr_range1_2p": dict(schedule="fixed_1",
                             entangle_final_layer=False, final_rot="rz_ry"),
}
