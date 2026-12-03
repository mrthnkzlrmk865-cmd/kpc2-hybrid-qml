"""
Cross-validation of the NumPy reference circuit against PennyLane.

THIS TEST IS CONDITIONAL. If PennyLane is not installed it reports BLOCKED and
exits with code 77 (a conventional "skipped" code). It must never be reported
as a pass in that case: the project may not claim cross-validation against
PennyLane until this script has actually run and printed PASS.

Acceptance tolerance: 1e-10 for ideal noiseless statevector calculations.
Relaxing it requires a documented numerical justification.

Compared, as required by the Phase 8B brief:
  1. measurement vectors
  2. individual parameter gradients
  3. full-readout gradients

Run:  python3 -I scripts/test_pennylane_parity.py
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.quantum.reference_circuit import ARCHITECTURES, ReferenceCircuit  # noqa: E402
from src.quantum import pennylane_circuit as plc  # noqa: E402

TOL = 1e-10

if not plc.HAVE_PENNYLANE:
    print("=" * 70)
    print("STATUS: BLOCKED -- PennyLane is not installed in this environment.")
    print(f"  import error: {plc.IMPORT_ERROR}")
    print()
    print("  The NumPy reference circuit has NOT been cross-validated against")
    print("  PennyLane. Do not state anywhere that it has.")
    print()
    print("  To unblock: build the environment from environment.yml, then")
    print("  re-run this script. It compares measurement vectors, individual")
    print("  parameter gradients and full-readout gradients at tol=1e-10.")
    print("=" * 70)
    sys.exit(77)

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


import pennylane as qml  # noqa: E402

print(f"PennyLane {qml.version()}  device: {plc.preferred_device_name()}")
rng = np.random.default_rng(31337)

for name, arch in ARCHITECTURES.items():
    for n, L in ((4, 1), (4, 2), (5, 3), (6, 2)):
        spec = ReferenceCircuit(n, L, **arch)
        qnode = plc.build_qnode(spec)
        x = rng.uniform(-np.pi / 2, np.pi / 2, n)
        w = rng.uniform(0, 2 * np.pi, spec.weight_shape)
        ro = rng.standard_normal(n)

        # 1. measurement vectors
        z_np = spec.forward(x, w)
        z_pl = np.array(qnode(x, w), dtype=float).reshape(-1)
        check(f"{name} n={n} L={L}: measurement vector",
              np.max(np.abs(z_np - z_pl)) < TOL,
              f"max err {np.max(np.abs(z_np - z_pl)):.2e}")

        # 2. individual parameter gradients (d z_i / d theta_p)
        jac_pl = np.array(qml.jacobian(lambda ww: np.array(qnode(x, ww)))(w))
        worst = 0.0
        for j, idx in enumerate(spec.trainable_indices()):
            g_np = spec.grad_observables(x, w, idx)
            g_pl = jac_pl[(slice(None),) + idx]
            worst = max(worst, float(np.max(np.abs(g_np - g_pl))))
        check(f"{name} n={n} L={L}: per-parameter gradients",
              worst < TOL, f"max err {worst:.2e}")

        # 3. full-readout gradient (d (w . z) / d theta_p)
        g_np = spec.readout_gradient(x, w, ro)
        g_pl = np.array([np.dot(ro, jac_pl[(slice(None),) + idx])
                         for idx in spec.trainable_indices()])
        check(f"{name} n={n} L={L}: full-readout gradient",
              np.max(np.abs(g_np - g_pl)) < TOL,
              f"max err {np.max(np.abs(g_np - g_pl)):.2e}")

        # 4. parameters the NumPy model declares untrainable must be
        #    untrainable in PennyLane too (final omegas under rz_ry).
        if spec.final_rot == "rz_ry":
            dead = np.max(np.abs(jac_pl[:, L - 1, :, 2]))
            check(f"{name} n={n} L={L}: dropped final omegas inert in PennyLane",
                  dead < TOL, f"max |grad| {dead:.2e}")

print(f"\n{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
