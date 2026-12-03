"""
Phase 8B validation of src/quantum/reference_circuit.py.

Independent mathematical checks with analytical reference values wherever
possible. This file ADDS to scripts/test_numpy_sim.py; it does not replace it,
and the historical simulator's tests must continue to pass unchanged.

Run:  python3 -I scripts/test_reference_circuit.py
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.quantum.numpy_sim import (  # noqa: E402
    QuantumLayer, _apply_1q, _apply_cnot, _expval_z, _ry, _rot, _rz,
)
from src.quantum.reference_circuit import (  # noqa: E402
    ARCHITECTURES, ReferenceCircuit, fixed_ranges, pennylane_default_ranges,
    validate_ranges,
)

TOL = 1e-10
results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


rng = np.random.default_rng(8080)


def rand_w(c):
    return rng.uniform(0, 2 * np.pi, c.weight_shape)


def rand_x(c):
    return rng.uniform(-np.pi / 2, np.pi / 2, c.n_qubits)


# == 1. norm preservation ===================================================
errs = []
for n in (2, 3, 4, 6):
    for L in (1, 2, 3):
        for arch in ARCHITECTURES.values():
            c = ReferenceCircuit(n, L, **arch)
            s = c.state(rand_x(c), rand_w(c))
            errs.append(abs(np.vdot(s, s).real - 1.0))
check("state norm preserved (all 6 architectures)", max(errs) < TOL,
      f"max err {max(errs):.2e}")

# == 2. Y-rotation encoding: zero weights, no entanglement -> <Z_q>=cos(x_q) =
# With weights all zero and a single layer with no entanglement, the circuit
# reduces to pure RY angle encoding.
errs = []
for n in (2, 4, 6):
    c = ReferenceCircuit(n, 1, entangle_final_layer=False, final_rot="full")
    x = rng.uniform(-np.pi, np.pi, n)
    z = c.forward(x, np.zeros(c.weight_shape))
    errs.append(np.max(np.abs(z - np.cos(x))))
check("angle encoding: z == cos(x) elementwise", max(errs) < TOL,
      f"max err {max(errs):.2e}")

# == 3. Rot gate order RZ(omega)@RY(theta)@RZ(phi) ==========================
# Single qubit, single layer, no entanglement, no re-upload beyond layer 0.
n = 2
c = ReferenceCircuit(n, 1, entangle_final_layer=False)
x = np.zeros(n)
w = np.zeros(c.weight_shape)
phi, theta, omega = 0.6, 1.1, -0.8
w[0, 0] = [phi, theta, omega]
got = c.forward(x, w)[0]
# analytic: |0> -RY(0)-> |0> -RZ(phi)-> -RY(theta)-> -RZ(omega)->, <Z> = cos(theta)
check("Rot order: <Z> == cos(theta), independent of phi/omega",
      abs(got - np.cos(theta)) < TOL, f"got {got:.12f}, cos={np.cos(theta):.12f}")

# == 4. CNOT action and entangling order ====================================
# Bell test through the circuit: x=(pi/2, 0), zero weights, range-1 ring on a
# 2-qubit circuit with entanglement enabled.
c = ReferenceCircuit(2, 1, schedule="fixed_1", entangle_final_layer=True)
z = c.forward(np.array([np.pi / 2, 0.0]), np.zeros(c.weight_shape))
# On 2 qubits a full "ring" applies CNOT(0,1) then CNOT(1,0).
s = np.zeros(4, dtype=complex); s[0] = 1
s = _apply_1q(s, _ry(np.pi / 2), 0, 2)
s = _apply_cnot(s, 0, 1, 2)
s = _apply_cnot(s, 1, 0, 2)
expect = np.array([_expval_z(s, 0, 2), _expval_z(s, 1, 2)])
check("CNOT ring order reproduces step-by-step construction",
      np.max(np.abs(z - expect)) < TOL, f"max err {np.max(np.abs(z - expect)):.2e}")

# == 5. full observable vector has the right shape and range ================
ok = True
for n in (4, 6):
    for L in (1, 3):
        c = ReferenceCircuit(n, L, **ARCHITECTURES["C_corr_default_3p"])
        z = c.forward(rand_x(c), rand_w(c))
        if z.shape != (n,) or np.any(np.abs(z) > 1 + 1e-12):
            ok = False
check("forward() returns full vector of n expectations in [-1,1]", ok)

# == 6. regression: new circuit reproduces the HISTORICAL simulator =========
# ReferenceCircuit(entangle_final_layer=True, pennylane_default, full Rot)
# must match numpy_sim.QuantumLayer (observable='local') exactly.
errs = []
for n in (4, 6):
    for L in (1, 2, 4):
        old = QuantumLayer(n, L, observable="local")       # ranges=None -> default
        new = ReferenceCircuit(n, L, **ARCHITECTURES["A_hist_default_ring"])
        x = rng.uniform(-np.pi / 2, np.pi / 2, n)
        w = rng.uniform(0, 2 * np.pi, (L, n, 3))
        errs.append(np.max(np.abs(old.forward(x, w) - new.forward(x, w))))
check("architecture A reproduces historical QuantumLayer exactly",
      max(errs) < TOL, f"max err {max(errs):.2e}")

# == 7. parameter-shift == central finite differences =======================
errs = []
for name, arch in ARCHITECTURES.items():
    for n, L in ((4, 2), (5, 3)):
        c = ReferenceCircuit(n, L, **arch)
        x, w = rand_x(c), rand_w(c)
        ro = rng.standard_normal(n)
        idxs = c.trainable_indices()
        for idx in (idxs[0], idxs[len(idxs) // 2], idxs[-1]):
            ps = float(ro @ c.grad_observables(x, w, idx))
            h = 1e-6
            wp, wm = w.copy(), w.copy()
            wp[idx] += h; wm[idx] -= h
            fd = (c.predict(x, wp, ro) - c.predict(x, wm, ro)) / (2 * h)
            errs.append(abs(ps - fd))
check("parameter-shift == finite differences (all architectures)",
      max(errs) < 1e-6, f"max err {max(errs):.2e}")

# == 8. jacobian shape and consistency with readout_gradient ================
errs = []
for name, arch in ARCHITECTURES.items():
    c = ReferenceCircuit(5, 3, **arch)
    x, w = rand_x(c), rand_w(c)
    ro = rng.standard_normal(5)
    J = c.jacobian(x, w)
    if J.shape != (5, c.n_trainable):
        check(f"jacobian shape for {name}", False, str(J.shape)); break
    errs.append(np.max(np.abs(ro @ J - c.readout_gradient(x, w, ro))))
check("jacobian shape (n_qubits, n_trainable) and w^T J == readout_gradient",
      max(errs) < TOL, f"max err {max(errs):.2e}")

# == 9. FINAL OMEGA IDENTIFIABILITY (the Phase 8B question C) ===============
# Claim: with no entangling gates after the final rotation layer, the final
# RZ(omega) commutes with every measured Pauli-Z, so the ENTIRE measurement
# vector is invariant. Test on the 3-parameter corrected architecture.
max_dz, max_grad = 0.0, 0.0
for n in (4, 6, 8):
    for L in (1, 2, 4):
        c = ReferenceCircuit(n, L, **ARCHITECTURES["C_corr_default_3p"])
        x, w = rand_x(c), rand_w(c)
        z0 = c.forward(x, w)
        for q in range(n):
            w2 = w.copy()
            w2[L - 1, q, 2] += rng.uniform(0.1, 3.0)   # perturb final omega
            max_dz = max(max_dz, np.max(np.abs(c.forward(x, w2) - z0)))
            g = c.grad_observables(x, w, (L - 1, q, 2))
            max_grad = max(max_grad, np.max(np.abs(g)))
check("final-layer omega: full measurement vector EXACTLY invariant",
      max_dz < 1e-14, f"max |delta z| = {max_dz:.2e}")
check("final-layer omega: gradient of every observable is exactly zero",
      max_grad < 1e-14, f"max |grad| = {max_grad:.2e}")

# IMPORTANT: THIS CORRECTS A HYPOTHESIS, NOT A BUG.
# The Phase 8B brief expected omega to be unobservable only when NO entangling
# gates follow it. That condition is unnecessary. CNOT is a Clifford gate that
# maps Z-type Paulis to Z-type Paulis (Z_target -> Z_control Z_target,
# Z_control -> Z_control), so an all-Z measurement back-propagated through ANY
# CNOT network stays DIAGONAL. RZ(omega) is diagonal, and diagonal operators
# commute. The trailing RZ of the FINAL rotation layer is therefore
# unobservable whether or not a final entangling ring follows.
# The original assertion here ("a final ring revives omega") was FALSIFIED by
# this very test and is replaced below by the claim that actually holds.
max_g = 0.0
for name in ("A_hist_default_ring", "B_hist_range1_ring",
             "C_corr_default_3p", "D_corr_range1_3p"):
    for n, L in ((4, 1), (4, 2), (6, 2), (6, 4)):
        c = ReferenceCircuit(n, L, **ARCHITECTURES[name])
        x, w = rand_x(c), rand_w(c)
        for q in range(n):
            max_g = max(max_g, np.max(np.abs(
                c.grad_observables(x, w, (L - 1, q, 2)))))
check("final omega unobservable in ALL CNOT variants (ring or no ring)",
      max_g < 1e-14, f"max |grad| = {max_g:.2e}")

# Non-final-layer omegas must remain observable in the corrected circuit.
c = ReferenceCircuit(4, 3, **ARCHITECTURES["C_corr_default_3p"])
x, w = rand_x(c), rand_w(c)
g_mid = max(np.max(np.abs(c.grad_observables(x, w, (l, q, 2))))
            for l in (0, 1) for q in range(4))
check("control: omegas in NON-final layers stay observable",
      g_mid > 1e-3, f"max |grad| = {g_mid:.3e}")

# == 9b. THE FULL READOUT RESCUES THE PHASE 8 "DEAD PARAMETER" =============
# Phase 8 measured only <Z_0> and found (layer 0, qubit 0, theta) exactly dead
# at depth 1. Under the architecture's ACTUAL full readout that parameter is
# alive: only its effect on <Z_0> vanishes, while other observables see it.
# This qualifies the Phase 8 result rather than retracting it.
ok_proxy_dead, ok_full_alive = True, True
for n in (4, 6, 8, 10):
    old = QuantumLayer(n, 1, observable="local")
    new_c = ReferenceCircuit(n, 1, **ARCHITECTURES["A_hist_default_ring"])
    x = rng.uniform(-np.pi / 2, np.pi / 2, n)
    w = rng.uniform(0, 2 * np.pi, (1, n, 3))
    if abs(old.grad_param(x, w, (0, 0, 1))) > 1e-13:
        ok_proxy_dead = False
    if np.max(np.abs(new_c.grad_observables(x, w, (0, 0, 1)))) < 1e-3:
        ok_full_alive = False
check("Phase 8 proxy <Z_0> reproduced as dead at depth 1", ok_proxy_dead)
check("full readout makes that same parameter ALIVE", ok_full_alive)

# == 10. parameter-disconnection census ====================================
# Every parameter declared trainable should move at least one observable for
# at least one random input. This is the check that would have caught a dead
# parameter automatically.
report = {}
for name, arch in ARCHITECTURES.items():
    dead = []
    for n, L in ((4, 1), (4, 2), (6, 3)):
        c = ReferenceCircuit(n, L, **arch)
        maxabs = np.zeros(c.n_trainable)
        for _ in range(6):
            x, w = rand_x(c), rand_w(c)
            maxabs = np.maximum(maxabs,
                                np.max(np.abs(c.jacobian(x, w)), axis=0))
        for j, idx in enumerate(c.trainable_indices()):
            if maxabs[j] < 1e-13:
                dead.append((n, L, idx))
    report[name] = dead

# Expected: every 3-parameter variant (A, B, C, D) retains exactly n_qubits
# dead parameters per configuration -- the final-layer omegas explained above.
# Only the 2-parameter variants (E, F) are completely free of dead parameters.
EXPECTED_DEAD = 4 + 4 + 6          # n_qubits summed over configs (4,1),(4,2),(6,3)
for name, dead in report.items():
    if name.endswith("_2p"):
        check(f"{name}: zero dead trainable parameters", len(dead) == 0,
              f"{len(dead)} dead: {dead[:4]}" if dead else "")
    else:
        only_final_omegas = all(k == 2 and l == L - 1
                                for (_n, L, (l, _q, k)) in dead)
        check(f"{name}: dead params are exactly the final omegas",
              len(dead) == EXPECTED_DEAD and only_final_omegas,
              f"{len(dead)} dead (expected {EXPECTED_DEAD}), "
              f"final-omegas-only={only_final_omegas}")

# == 11. range validation matches PennyLane's rule ==========================
ok = True
for n, r in ((4, 4), (4, 8), (6, 6), (6, 12)):
    try:
        validate_ranges([r], n); ok = False      # should have raised
    except ValueError:
        pass
for n, r in ((4, 1), (4, 3), (6, 5)):
    try:
        validate_ranges([r], n)
    except ValueError:
        ok = False
check("validate_ranges rejects exactly r %% n_qubits == 0", ok)
try:
    ReferenceCircuit(4, 2, schedule=[1, 4])
    check("ReferenceCircuit rejects an invalid explicit schedule", False)
except ValueError:
    check("ReferenceCircuit rejects an invalid explicit schedule", True)

# == 12. schedules match the documented formulas ============================
check("pennylane_default_ranges(4,5) == [1,2,3,1,2]",
      pennylane_default_ranges(4, 5) == [1, 2, 3, 1, 2],
      str(pennylane_default_ranges(4, 5)))
check("fixed_ranges(4,5) == [1,1,1,1,1]", fixed_ranges(4, 5) == [1] * 5)

# == 13. trainable parameter counts =========================================
c3 = ReferenceCircuit(6, 4, **ARCHITECTURES["C_corr_default_3p"])
c2 = ReferenceCircuit(6, 4, **ARCHITECTURES["E_corr_default_2p"])
check("3-param count == 3*L*n", c3.n_trainable == 3 * 4 * 6, str(c3.n_trainable))
check("2-param final count == 3*L*n - n", c2.n_trainable == 3 * 4 * 6 - 6,
      str(c2.n_trainable))
check("rz_ry final layer omits exactly the final omegas",
      all((idx[0] != 3 or idx[2] != 2) for idx in c2.trainable_indices()))

# == 14. data re-uploading actually changes the circuit =====================
c_on = ReferenceCircuit(4, 3, data_reuploading=True, entangle_final_layer=False)
c_off = ReferenceCircuit(4, 3, data_reuploading=False, entangle_final_layer=False)
x, w = rand_x(c_on), rand_w(c_on)
check("data re-uploading changes the output",
      np.max(np.abs(c_on.forward(x, w) - c_off.forward(x, w))) > 1e-6)

# == summary ================================================================
print(f"\n{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
