import sys, warnings
sys.path.insert(0, sys.argv[1])
import numpy as np
import pennylane as qml
from pennylane import numpy as pnp
from src.quantum.reference_circuit import ARCHITECTURES, ReferenceCircuit
from src.quantum import pennylane_circuit as plc

def setup(dev=None):
    rng = np.random.default_rng(31337)  # same RNG start as the test
    name = "A_hist_default_ring"; n, L = 4, 1
    spec = ReferenceCircuit(n, L, **ARCHITECTURES[name])
    qn = plc.build_qnode(spec, device_name=dev)
    x = rng.uniform(-np.pi/2, np.pi/2, n); w = rng.uniform(0, 2*np.pi, spec.weight_shape)
    return spec, qn, x, w

def describe(tag, j):
    try: a = np.asarray(j); print(f"  {tag}: type={type(j).__name__} asarray.shape={a.shape} dtype={a.dtype} max|.|={np.max(np.abs(a)) if a.dtype!=object else 'object'}")
    except Exception as e: print(f"  {tag}: describe error {type(e).__name__}: {e}")

print("PL", qml.version(), "numpy", np.__version__)
spec, qn, x, w = setup()
print("== E0 inspection (original objects)")
print("  type(x)", type(x).__name__, "type(w)", type(w).__name__, "w.shape", w.shape, "expected", spec.weight_shape)
print("  has requires_grad attr:", hasattr(w, "requires_grad"))
print("  qnode.interface:", qn.interface, "| diff_method:", qn.diff_method, "| device:", qn.device.name)
out = qn(x, w); print("  qnode output type:", type(out).__name__, "len", len(out), "elem type", type(out[0]).__name__)

print("== E1 original expression (as in test line ~75), warnings captured")
with warnings.catch_warnings(record=True) as ws:
    warnings.simplefilter("always")
    j = np.array(qml.jacobian(lambda ww: np.array(qn(x, ww)))(w))
    describe("jac_pl", j)
    print("  warnings:", [str(v.message)[:90] for v in ws])
print("  expected shape (n, L, n, 3) =", (spec.n_qubits,)+spec.weight_shape)

print("== E2 what qml.jacobian does with plain w vs trainable w")
with warnings.catch_warnings(record=True) as ws:
    warnings.simplefilter("always")
    j2 = qml.jacobian(lambda ww: np.array(qn(x, ww)))(w); describe("raw jacobian result, plain w", j2)
    print("  value:", np.asarray(j2).ravel()[:4])
wt = pnp.array(w, requires_grad=True)
print("  pnp w requires_grad:", wt.requires_grad, type(wt).__name__)
print("== E3 same lambda (plain np.array wrapper) but w trainable (pnp)")
try:
    j3 = qml.jacobian(lambda ww: np.array(qn(x, ww)))(wt); describe("E3", j3)
except Exception as e: print("  E3 error", type(e).__name__, str(e)[:200])
print("== E4 lambda returns pnp.stack (autograd-aware) with trainable w")
try:
    j4 = qml.jacobian(lambda ww: pnp.stack(qn(x, ww)))(wt); describe("E4", j4)
except Exception as e: print("  E4 error", type(e).__name__, str(e)[:200])
print("== E5 jacobian of qnode directly, trainable w")
try:
    j5 = qml.jacobian(qn, argnums=1)(pnp.array(x, requires_grad=False), wt); describe("E5", j5)
except Exception as e: print("  E5 error", type(e).__name__, str(e)[:200])
print("== E6 plain w, lambda stack (no pnp wrapping of w)")
try:
    j6 = qml.jacobian(lambda ww: pnp.stack(qn(x, ww)))(w); describe("E6", j6)
except Exception as e: print("  E6 error", type(e).__name__, str(e)[:200])

print("== E7 compare E4/E5 against NumPy reference (tol 1e-10), NOT a parity claim")
for tag, jj in (("E4", j4), ("E5", j5)):
    jj = np.asarray(jj); worst = 0.0
    if jj.shape != (spec.n_qubits,)+spec.weight_shape: print(" ", tag, "unexpected shape", jj.shape); continue
    for idx in spec.trainable_indices():
        worst = max(worst, float(np.max(np.abs(spec.grad_observables(x, w, idx) - jj[(slice(None),)+idx]))))
    print(f"  {tag}: shape {jj.shape} worst per-param abs err vs NumPy ref = {worst:.3e}")
