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

D-023C (Jacobian harness correction, validated first in D-023B):
  The PennyLane Jacobian is taken w.r.t. a trainable pennylane.numpy copy of
  the SAME weights, and the QNode's list output is stacked with pnp.stack so
  autograd can trace it. The earlier expression returned an empty (0,) array
  for a plain ndarray, and silent all-zeros for a trainable array wrapped in
  plain np.array (D-023A). Guards now require, per configuration: shape
  (n, L, n, 3), finite values, a non-zero Jacobian, a full-array match against
  the reference, and a zero pattern equal to D-017 (final-layer omega
  unobservable) in both implementations. Checks that depend on a valid
  Jacobian are reported FAIL ("NOT EVALUABLE") when a guard fails.
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, '/tmp/claude-0/-home-user-deneyap-final-app/cb51387f-8fdd-5c3b-8443-0704e6a5b142/scratchpad/run_copy')  # D-023D: copy lives outside the project root

from src.quantum.reference_circuit import ARCHITECTURES, ReferenceCircuit  # noqa: E402
from src.quantum import pennylane_circuit as plc  # noqa: E402

TOL = 1e-10
DEVICE = "default.qubit"  # D-023D: device selection only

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
from pennylane import numpy as pnp  # noqa: E402

print(f"PennyLane {qml.version()}  device: {DEVICE}  (D-023D copy; canonical default would be {plc.preferred_device_name()})")
rng = np.random.default_rng(31337)

for name, arch in ARCHITECTURES.items():
    for n, L in ((4, 1), (4, 2), (5, 3), (6, 2)):
        spec = ReferenceCircuit(n, L, **arch)
        qnode = plc.build_qnode(spec, device_name=DEVICE)
        assert qnode.device.name == DEVICE, qnode.device.name  # D-023D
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
        # Trainable copy of the same weight values; the reference keeps `w`.
        wt = pnp.array(w, requires_grad=True)
        jac_pl = np.asarray(qml.jacobian(lambda ww: pnp.stack(qnode(x, ww)))(wt))

        # Jacobian guards: dependent comparisons run only on a valid Jacobian.
        tag = f"{name} n={n} L={L}"
        exp_shape = (n,) + spec.weight_shape                       # (n, L, n, 3)
        shape_ok = jac_pl.shape == exp_shape
        check(f"{tag}: GUARD jacobian shape == {exp_shape}", shape_ok, f"got {jac_pl.shape}")
        finite_ok = shape_ok and bool(np.all(np.isfinite(jac_pl)))
        check(f"{tag}: GUARD jacobian finite", finite_ok)
        jmax = float(np.max(np.abs(jac_pl))) if jac_pl.size else 0.0
        check(f"{tag}: GUARD max|jac_pl| > 0", finite_ok and jmax > TOL, f"max|jac_pl| {jmax:.3e}")
        if not (shape_ok and finite_ok and jmax > TOL):
            for c in ("full-array jacobian diff", "zero pattern vs D-017",
                      "per-parameter gradients", "full-readout gradient"):
                check(f"{tag}: {c}", False, "NOT EVALUABLE: invalid Jacobian")
            if spec.final_rot == "rz_ry":
                for c in ("dropped final omegas inert in PennyLane",
                          "GUARD every trainable parameter has non-zero gradient"):
                    check(f"{tag}: {c}", False, "NOT EVALUABLE: invalid Jacobian")
            continue

        # Reference Jacobian over every weight slot, same (i, l, q, k) layout.
        jac_ref = np.zeros(exp_shape)
        for l in range(L):
            for q in range(n):
                for k in range(3):
                    jac_ref[:, l, q, k] = spec.grad_observables(x, w, (l, q, k))
        full_diff = float(np.max(np.abs(jac_pl - jac_ref)))
        check(f"{tag}: full-array jacobian diff (all {jac_pl.size} entries)",
              full_diff < TOL, f"max|jac_pl - jac_ref| {full_diff:.2e}")

        # Zero pattern per (l, q, k) group must equal D-017's {(L-1, q, 2)}
        # in BOTH implementations; any other all-zero group is a failure.
        grp_pl = np.max(np.abs(jac_pl), axis=0)                    # (L, n, 3)
        grp_ref = np.max(np.abs(jac_ref), axis=0)
        zeros_pl = {tuple(int(v) for v in t) for t in np.argwhere(grp_pl <= TOL)}
        zeros_ref = {tuple(int(v) for v in t) for t in np.argwhere(grp_ref <= TOL)}
        expected_zero = {(L - 1, q, 2) for q in range(n)}
        check(f"{tag}: zero pattern vs D-017",
              zeros_pl == expected_zero and zeros_ref == expected_zero,
              f"PL zero groups {sorted(zeros_pl)}; ref zero groups {sorted(zeros_ref)}")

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
        #    Runs only on a Jacobian already verified non-zero (GUARD above);
        #    the trainable parameters are also required to be non-zero so the
        #    inertness result cannot pass trivially.
        if spec.final_rot == "rz_ry":
            dead = np.max(np.abs(jac_pl[:, L - 1, :, 2]))
            check(f"{name} n={n} L={L}: dropped final omegas inert in PennyLane",
                  dead < TOL, f"max |grad| {dead:.2e}")
            act_min = float(min(np.max(np.abs(jac_pl[(slice(None),) + idx]))
                                for idx in spec.trainable_indices()))
            check(f"{tag}: GUARD every trainable parameter has non-zero gradient",
                  act_min > TOL, f"min over trainable of max|grad| {act_min:.3e}")

print(f"\n{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
