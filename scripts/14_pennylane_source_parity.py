"""
Phase 9A - gate-sequence parity between the PennyLane module and the NumPy
reference, WITHOUT PennyLane installed.

WHAT THIS DOES AND DOES NOT ESTABLISH
-------------------------------------
`src/quantum/pennylane_circuit.py` emits an ordered list of gate calls. This
script substitutes a recording shim for the `qml` module, captures that exact
list, and then REPLAYS it using the validated NumPy primitives. If the
replayed state equals `ReferenceCircuit.state()` exactly, then the PennyLane
module's control flow, gate ordering, wire assignment and parameter ordering
match the reference.

ESTABLISHED: the PennyLane code path builds the intended circuit.
NOT ESTABLISHED: that PennyLane's own RY / RZ / Rot / CNOT implementations
agree numerically with ours, that `qml.jacobian` agrees with parameter-shift,
or that any device executes it correctly.

Therefore this is a SUPPLEMENT to scripts/test_pennylane_parity.py, NOT a
substitute. D-023 stays OPEN. Nothing here licenses the claim that the
reference has been cross-validated against PennyLane.

Run:  python3 -I scripts/14_pennylane_source_parity.py
"""
from __future__ import annotations

import json
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.quantum import pennylane_circuit as plc  # noqa: E402
from src.quantum.numpy_sim import _apply_1q, _apply_cnot, _ry, _rz, _rot  # noqa: E402
from src.quantum.reference_circuit import ARCHITECTURES, ReferenceCircuit  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


class QmlRecorder:
    """Minimal stand-in for the `qml` module: records calls, does nothing else."""

    def __init__(self):
        self.ops: list[tuple] = []

    def RY(self, theta, wires=None):
        self.ops.append(("RY", (float(theta),), int(wires)))

    def RZ(self, theta, wires=None):
        self.ops.append(("RZ", (float(theta),), int(wires)))

    def Rot(self, phi, theta, omega, wires=None):
        self.ops.append(("Rot", (float(phi), float(theta), float(omega)), int(wires)))

    def CNOT(self, wires=None):
        self.ops.append(("CNOT", (), (int(wires[0]), int(wires[1]))))


def record(spec, x, w) -> list[tuple]:
    rec = QmlRecorder()
    real_qml, real_flag = plc.qml, plc.HAVE_PENNYLANE
    plc.qml, plc.HAVE_PENNYLANE = rec, True
    try:
        plc.apply_circuit(spec, x, w)
    finally:
        plc.qml, plc.HAVE_PENNYLANE = real_qml, real_flag
    return rec.ops


def replay(ops, n) -> np.ndarray:
    """Execute a recorded op list with the validated NumPy primitives."""
    s = np.zeros(2 ** n, dtype=np.complex128)
    s[0] = 1.0
    for name, params, wires in ops:
        if name == "RY":
            s = _apply_1q(s, _ry(params[0]), wires, n)
        elif name == "RZ":
            s = _apply_1q(s, _rz(params[0]), wires, n)
        elif name == "Rot":
            s = _apply_1q(s, _rot(*params), wires, n)
        elif name == "CNOT":
            s = _apply_cnot(s, wires[0], wires[1], n)
        else:
            raise AssertionError(f"unexpected op {name}")
    return s


print("=" * 74)
print("GATE-SEQUENCE PARITY (PennyLane module vs NumPy reference)")
print("PennyLane itself is NOT installed; this checks the emitted gate list only.")
print("=" * 74)
print(f"pennylane importable: {plc.HAVE_PENNYLANE}\n")

rng = np.random.default_rng(90104)
summary = {}

# -- 1. replayed state must equal the reference state exactly --------------
worst = 0.0
for name, arch in ARCHITECTURES.items():
    for n, L in ((4, 1), (4, 2), (5, 3), (6, 4)):
        spec = ReferenceCircuit(n, L, **arch)
        x = rng.uniform(-np.pi / 2, np.pi / 2, n)
        w = rng.uniform(0, 2 * np.pi, spec.weight_shape)
        s_replay = replay(record(spec, x, w), n)
        worst = max(worst, float(np.max(np.abs(s_replay - spec.state(x, w)))))
check("replayed PennyLane op list reproduces the reference statevector",
      worst < 1e-12, f"max err {worst:.2e}")

# -- 2. final-layer rotation convention ------------------------------------
# NOTE: an earlier version of this check inspected the ops AFTER the last
# CNOT. That was wrong for the variants that KEEP the final ring, where the
# final rotation block precedes it, and it reported a false failure. Gate
# COUNTS are unambiguous and are used instead.
ok_conv = True
for name, arch in ARCHITECTURES.items():
    for n, L in ((6, 3), (4, 2)):
        spec = ReferenceCircuit(n, L, **arch)
        ops = record(spec, np.zeros(n), np.zeros(spec.weight_shape))
        n_rot = sum(1 for o in ops if o[0] == "Rot")
        n_rz = sum(1 for o in ops if o[0] == "RZ")
        if spec.final_rot == "rz_ry":
            exp_rot, exp_rz = n * (L - 1), n      # final layer: RZ+RY, no Rot
        else:
            exp_rot, exp_rz = n * L, 0            # every layer uses Rot
        if (n_rot, n_rz) != (exp_rot, exp_rz):
            ok_conv = False
            print(f"       {name} n={n} L={L}: Rot={n_rot} RZ={n_rz}, "
                  f"expected Rot={exp_rot} RZ={exp_rz}")
check("final-layer rotation convention matches final_rot in every variant",
      ok_conv)

# -- 3. final-layer entanglement flag --------------------------------------
ok_flag = True
for name, arch in ARCHITECTURES.items():
    for L in (1, 2, 4):
        spec = ReferenceCircuit(6, L, **arch)
        ops = record(spec, np.zeros(6), np.zeros(spec.weight_shape))
        n_cnot = sum(1 for o in ops if o[0] == "CNOT")
        expected = 6 * (L if spec.entangle_final_layer else L - 1)
        if n_cnot != expected:
            ok_flag = False
            print(f"       {name} L={L}: got {n_cnot} CNOTs, expected {expected}")
check("CNOT count matches entangle_final_layer flag across all variants", ok_flag)

# -- 4. entanglement schedule (fixed_1 vs pennylane_default) ---------------
ok_sched = True
for name, arch in ARCHITECTURES.items():
    spec = ReferenceCircuit(6, 4, **arch)
    ops = record(spec, np.zeros(6), np.zeros(spec.weight_shape))
    cnots = [o[2] for o in ops if o[0] == "CNOT"]
    emitted_ranges = []
    for i in range(0, len(cnots), 6):
        blk = cnots[i:i + 6]
        rs = {(b - a) % 6 for a, b in blk}
        emitted_ranges.append(rs.pop() if len(rs) == 1 else None)
    n_ent = 4 if spec.entangle_final_layer else 3
    if emitted_ranges != spec.ranges[:n_ent]:
        ok_sched = False
        print(f"       {name}: emitted {emitted_ranges} vs spec {spec.ranges[:n_ent]}")
    summary[name] = {"emitted_ranges": emitted_ranges,
                     "spec_ranges": spec.ranges[:n_ent]}
check("emitted CNOT ranges match the declared schedule", ok_sched)

# -- 5. data re-uploading --------------------------------------------------
spec_on = ReferenceCircuit(6, 3, data_reuploading=True, entangle_final_layer=False)
spec_off = ReferenceCircuit(6, 3, data_reuploading=False, entangle_final_layer=False)
ry_on = sum(1 for o in record(spec_on, np.zeros(6), np.zeros((3, 6, 3)))
            if o[0] == "RY")
ry_off = sum(1 for o in record(spec_off, np.zeros(6), np.zeros((3, 6, 3)))
             if o[0] == "RY")
check("re-uploading emits an encoding block per layer",
      ry_on - ry_off == 6 * 2, f"RY count on={ry_on} off={ry_off}")

# -- 6. parameter ordering: weights[l,q,:] -> (phi, theta, omega) ----------
spec = ReferenceCircuit(4, 2, **ARCHITECTURES["C_corr_default_3p"])
w = np.zeros(spec.weight_shape)
w[0, 2] = [0.11, 0.22, 0.33]
ops = record(spec, np.zeros(4), w)
rot_q2 = [o for o in ops if o[0] == "Rot" and o[2] == 2][0]
check("Rot receives (phi, theta, omega) from weights[l,q,0..2] in order",
      rot_q2[1] == (0.11, 0.22, 0.33), str(rot_q2[1]))

print(f"\n{sum(results)}/{len(results)} gate-sequence checks passed")
print()
print("SCOPE: this verifies the PennyLane module's emitted circuit, not")
print("PennyLane's numerics. D-023 remains OPEN and the parity test remains")
print("BLOCKED until scripts/test_pennylane_parity.py actually runs.")

out = ROOT / "reports/phase9a/pennylane_source_parity.json"
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps({
    "pennylane_installed": plc.HAVE_PENNYLANE,
    "checks_passed": int(sum(results)), "checks_total": len(results),
    "max_statevector_error": worst,
    "schedules": summary,
    "establishes": "PennyLane module emits the intended gate sequence",
    "does_not_establish": "numerical parity with PennyLane; D-023 stays OPEN",
}, indent=2))
print(f"wrote {out.relative_to(ROOT)}")
sys.exit(0 if all(results) else 1)
