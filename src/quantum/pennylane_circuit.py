"""
PennyLane implementation of the Phase 8B corrected circuit.

STATUS: numerical parity with the NumPy reference is CONFIRMED within a
narrow scope (D-042, closing D-023): `scripts/test_pennylane_parity.py`
passed 208/208 on statevector simulators with parameter-shift gradients,
under the recorded configurations (evidence in `reports/phase9b_d023/`).
`backprop`/`adjoint`, shots, noise, hardware, TorchLayer, batching and
training remain untested. This is not a hardware, model-performance or
quantum-advantage result.

The circuit is built from ELEMENTARY operations (RY, RZ, Rot, CNOT) rather
than from `qml.StronglyEntanglingLayers`, for two reasons:

  1. The architecture omits entangling gates after the final rotation layer.
     `StronglyEntanglingLayers` has no option for that, and the trick of
     passing a range divisible by the wire count is REJECTED by PennyLane
     ("Ranges must not be zero nor divisible by the number of wires").
  2. Data re-uploading requires re-encoding the features between layers,
     which the template does not express either.

The layer structure, gate order and parameter ordering are identical to
`src/quantum/reference_circuit.ReferenceCircuit`, so the two can be compared
element by element:

    weights[l, q] = (phi, theta, omega)
    Rot(phi, theta, omega) = RZ(omega) @ RY(theta) @ RZ(phi)
    entangler: CNOT(control=q, target=(q + ranges[l]) % n) for q = 0..n-1

When `final_rot="rz_ry"` the final layer applies RZ(phi) then RY(theta) and
ignores weights[L-1, :, 2] entirely; those slots stay in the array so that
index bookkeeping is identical across variants.
"""

from __future__ import annotations

from typing import Callable

try:
    import pennylane as qml
    HAVE_PENNYLANE = True
    IMPORT_ERROR = None
except Exception as exc:  # pragma: no cover - exercised only when installed
    qml = None
    HAVE_PENNYLANE = False
    IMPORT_ERROR = exc

from .reference_circuit import ReferenceCircuit

__all__ = ["HAVE_PENNYLANE", "IMPORT_ERROR", "build_qnode", "apply_circuit",
           "preferred_device_name"]


def preferred_device_name() -> str:
    """
    'lightning.qubit' when the plugin is importable, else 'default.qubit'.

    Documented fallback required by the project plan. Both give identical
    ideal statevector results; lightning is faster for batched training.
    """
    if not HAVE_PENNYLANE:
        raise ImportError(f"PennyLane is not installed: {IMPORT_ERROR}")
    try:
        import pennylane_lightning  # noqa: F401
        return "lightning.qubit"
    except Exception:
        return "default.qubit"


def apply_circuit(spec: ReferenceCircuit, features, weights) -> None:
    """
    Queue the circuit's operations. `spec` carries the architecture; this
    function contains no architecture decisions of its own, which is what
    keeps the two implementations from drifting apart.
    """
    if not HAVE_PENNYLANE:
        raise ImportError(f"PennyLane is not installed: {IMPORT_ERROR}")
    n, L = spec.n_qubits, spec.n_layers

    for l in range(L):
        last = (l == L - 1)

        # AngleEmbedding(features, rotation='Y') == RY(x_q) on each wire q.
        # Written explicitly so the gate order is unambiguous.
        if l == 0 or spec.data_reuploading:
            for q in range(n):
                qml.RY(features[q], wires=q)

        if last and spec.final_rot == "rz_ry":
            for q in range(n):
                qml.RZ(weights[l, q, 0], wires=q)
                qml.RY(weights[l, q, 1], wires=q)
        else:
            for q in range(n):
                qml.Rot(weights[l, q, 0], weights[l, q, 1], weights[l, q, 2],
                        wires=q)

        if (not last) or spec.entangle_final_layer:
            r = spec.ranges[l]
            for q in range(n):
                qml.CNOT(wires=[q, (q + r) % n])


def build_qnode(spec: ReferenceCircuit, *, device_name: str | None = None,
                diff_method: str = "parameter-shift") -> Callable:
    """
    Return a QNode producing the FULL measurement vector
    [<Z_0>, ..., <Z_{n-1}>], matching `ReferenceCircuit.forward`.

    `diff_method="parameter-shift"` is the default here so the comparison
    against the NumPy reference tests the same differentiation rule. For
    training, "backprop" (default.qubit) or "adjoint" (lightning.qubit) are
    faster and should be selected there.
    """
    if not HAVE_PENNYLANE:
        raise ImportError(f"PennyLane is not installed: {IMPORT_ERROR}")
    dev = qml.device(device_name or preferred_device_name(),
                     wires=spec.n_qubits)

    @qml.qnode(dev, diff_method=diff_method)
    def qnode(features, weights):
        apply_circuit(spec, features, weights)
        return [qml.expval(qml.PauliZ(q)) for q in range(spec.n_qubits)]

    return qnode
