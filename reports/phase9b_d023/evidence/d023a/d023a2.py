import sys, warnings
sys.path.insert(0, sys.argv[1]); dev = sys.argv[2]
import numpy as np, pennylane as qml
from pennylane import numpy as pnp
from src.quantum.reference_circuit import ARCHITECTURES, ReferenceCircuit
from src.quantum import pennylane_circuit as plc
rng = np.random.default_rng(31337)
spec = ReferenceCircuit(4, 1, **ARCHITECTURES["A_hist_default_ring"])
qn = plc.build_qnode(spec, device_name=dev)
x = rng.uniform(-np.pi/2, np.pi/2, 4); w = rng.uniform(0, 2*np.pi, spec.weight_shape)
print("device:", qn.device.name, "| config A_hist_default_ring n=4 L=1 (single config, diagnostic only)")
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    j1 = np.asarray(qml.jacobian(lambda ww: np.array(qn(x, ww)))(w)); print("original expr, plain w:", j1.shape)
    wt = pnp.array(w, requires_grad=True)
    j3 = np.asarray(qml.jacobian(lambda ww: np.array(qn(x, ww)))(wt)); print("np.array wrapper, trainable w:", j3.shape, "max|.|", np.abs(j3).max())
    j4 = np.asarray(qml.jacobian(lambda ww: pnp.stack(qn(x, ww)))(wt)); print("pnp.stack, trainable w:", j4.shape, "max|.|", f"{np.abs(j4).max():.4f}")
worst = max(float(np.max(np.abs(spec.grad_observables(x, w, i) - j4[(slice(None),)+i]))) for i in spec.trainable_indices())
print(f"pnp.stack route vs NumPy ref, worst per-param err over {len(spec.trainable_indices())} params: {worst:.3e}  (tol 1e-10; single config, NOT a parity claim)")
# is parameter-shift actually invoked? count executions
cnt = {"n": 0}; orig = qn.device.execute
