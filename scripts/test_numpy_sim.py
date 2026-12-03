"""
Validation of src/quantum/numpy_sim.py against analytically known values.

An unvalidated simulator invalidates every downstream result, so these checks
run before the simulator is used for any experiment. Each assertion has a
closed-form expected value that does not depend on the implementation.

Run:  python3 -I scripts/test_numpy_sim.py
"""
import sys
import pathlib

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.quantum.numpy_sim import (  # noqa: E402
    QuantumLayer, _apply_1q, _apply_cnot, _expval_z, _expval_z_global,
    _ry, _rot, default_ranges,
)

TOL = 1e-10
results = []


def check(name, ok, detail=""):
    results.append((name, bool(ok), detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


def zero_state(n):
    s = np.zeros(2 ** n, dtype=np.complex128)
    s[0] = 1.0
    return s


# -- 1. Single-qubit RY rotation: <Z> = cos(theta) -------------------------
errs = []
for theta in [0.0, 0.3, np.pi / 2, 1.9, np.pi, 4.7]:
    for n in (1, 2, 3):
        for w in range(n):
            s = _apply_1q(zero_state(n), _ry(theta), w, n)
            errs.append(abs(_expval_z(s, w, n) - np.cos(theta)))
check("RY(theta)|0>: <Z> == cos(theta)", max(errs) < TOL, f"max err {max(errs):.2e}")

# -- 2. Norm preservation across a full random circuit ---------------------
rng = np.random.default_rng(0)
errs = []
for n in (2, 3, 5):
    for L in (1, 3):
        ql = QuantumLayer(n, L)
        st = ql.state(rng.uniform(-np.pi, np.pi, n),
                      rng.uniform(0, 2 * np.pi, ql.weight_shape))
        errs.append(abs(np.vdot(st, st).real - 1.0))
check("circuit preserves norm", max(errs) < TOL, f"max err {max(errs):.2e}")

# -- 3. CNOT truth table on basis states ----------------------------------
# qubit 0 = most significant bit, so index = 2*b0 + b1 for n=2
ok = True
expect = {0b00: 0b00, 0b01: 0b01, 0b10: 0b11, 0b11: 0b10}
for src, dst in expect.items():
    s = np.zeros(4, dtype=np.complex128)
    s[src] = 1.0
    out = _apply_cnot(s, control=0, target=1, n=2)
    if abs(out[dst] - 1.0) > TOL or abs(np.linalg.norm(out) - 1.0) > TOL:
        ok = False
check("CNOT(0->1) truth table", ok)

# -- 4. Bell state: <Z0>=<Z1>=0, <Z0Z1>=+1 --------------------------------
s = _apply_1q(zero_state(2), _ry(np.pi / 2), 0, 2)   # (|0>+|1>)/sqrt(2)
s = _apply_cnot(s, 0, 1, 2)                           # (|00>+|11>)/sqrt(2)
d = [abs(_expval_z(s, 0, 2)), abs(_expval_z(s, 1, 2)),
     abs(_expval_z_global(s, 2) - 1.0)]
check("Bell state local/global expectations", max(d) < TOL, f"max err {max(d):.2e}")

# -- 5. Global ZZ factorizes on product states ----------------------------
errs = []
for _ in range(20):
    n = 4
    th = rng.uniform(0, 2 * np.pi, n)
    s = zero_state(n)
    for q in range(n):
        s = _apply_1q(s, _ry(th[q]), q, n)   # product state, no entanglement
    errs.append(abs(_expval_z_global(s, n) - np.prod(np.cos(th))))
check("<Z..Z> == prod(cos) on product states", max(errs) < TOL, f"max err {max(errs):.2e}")

# -- 6. Rot convention: RZ(omega) RY(theta) RZ(phi) ------------------------
phi, theta, omega = 0.7, 1.3, -0.4
expected = _rot(phi, theta, omega)
s_direct = expected @ np.array([1.0, 0.0], dtype=np.complex128)
s_steps = zero_state(1)
from src.quantum.numpy_sim import _rz  # noqa: E402
for g in (_rz(phi), _ry(theta), _rz(omega)):      # RZ(phi) applied first
    s_steps = _apply_1q(s_steps, g, 0, 1)
check("Rot == RZ(omega)@RY(theta)@RZ(phi)",
      np.max(np.abs(s_direct - s_steps)) < TOL,
      f"max err {np.max(np.abs(s_direct - s_steps)):.2e}")

# -- 7. Parameter-shift gradient == central finite difference -------------
errs = []
for n, L in [(2, 1), (3, 2), (4, 3)]:
    for obs in ("local", "global"):
        ql = QuantumLayer(n, L, observable=obs)
        x = rng.uniform(-np.pi / 2, np.pi / 2, n)
        w = rng.uniform(0, 2 * np.pi, ql.weight_shape)
        for idx in [(0, 0, 0), (L - 1, n - 1, 2), (0, min(1, n - 1), 1)]:
            ps = ql.grad_param(x, w, idx)
            h = 1e-6
            wp, wm = w.copy(), w.copy()
            wp[idx] += h
            wm[idx] -= h
            fd = (ql.cost(x, wp) - ql.cost(x, wm)) / (2 * h)
            errs.append(abs(ps - fd))
check("parameter-shift == finite difference", max(errs) < 1e-6, f"max err {max(errs):.2e}")

# -- 8. data_reuploading=False is independent of later-layer re-encoding ---
ql_on = QuantumLayer(4, 3, data_reuploading=True)
ql_off = QuantumLayer(4, 3, data_reuploading=False)
w = rng.uniform(0, 2 * np.pi, ql_on.weight_shape)
x = rng.uniform(-np.pi / 2, np.pi / 2, 4)
differs = abs(ql_on.cost(x, w) - ql_off.cost(x, w)) > 1e-6
check("re-uploading changes the circuit output", differs)

# -- 9. Default ranges match PennyLane's documented scheme ----------------
check("default_ranges(4,5) == [1,2,3,1,2]", default_ranges(4, 5) == [1, 2, 3, 1, 2],
      str(default_ranges(4, 5)))

# -- 10. Zero weights + no reuploading == pure angle encoding -------------
# With all weights 0 and ranges that are multiples of n (no CNOTs), the
# circuit reduces to RY encoding, so <Z_q> = cos(x_q).
n = 3
ql = QuantumLayer(n, 2, data_reuploading=False, ranges=[n, n])
x = np.array([0.4, 1.1, -0.9])
out = ql.forward(x, np.zeros(ql.weight_shape))
check("zero-weight circuit reduces to angle encoding",
      np.max(np.abs(out - np.cos(x))) < TOL,
      f"max err {np.max(np.abs(out - np.cos(x))):.2e}")

# -- summary --------------------------------------------------------------
n_pass = sum(1 for _, ok, _ in results if ok)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if n_pass == len(results) else 1)
