import sys, hashlib
sys.path.insert(0, sys.argv[1]); dev = sys.argv[2]
import numpy as np
from src.quantum.reference_circuit import ARCHITECTURES, ReferenceCircuit
from src.quantum import pennylane_circuit as plc
rng = np.random.default_rng(31337)
spec = ReferenceCircuit(4, 2, **ARCHITECTURES["A_hist_default_ring"])
# advance RNG exactly as the test does for config 1 (n=4,L=1) then draw config 2
s1 = ReferenceCircuit(4, 1, **ARCHITECTURES["A_hist_default_ring"])
rng.uniform(-np.pi/2, np.pi/2, 4); rng.uniform(0, 2*np.pi, s1.weight_shape); rng.standard_normal(4)
x = rng.uniform(-np.pi/2, np.pi/2, 4); w = rng.uniform(0, 2*np.pi, spec.weight_shape)
print("input sha:", hashlib.sha256(x.tobytes()+w.tobytes()).hexdigest()[:16])
qn = plc.build_qnode(spec, device_name=dev)
outs = [np.array(qn(x, w), dtype=float) for _ in range(20)]
ref = spec.forward(x, w); ref2 = spec.forward(x, w)
print(dev, "distinct PL outputs over 20 calls in one process:", len({o.tobytes() for o in outs}),
      "| NumPy ref deterministic:", ref.tobytes() == ref2.tobytes(),
      "| max|PL-ref| range:", f"{min(np.max(np.abs(o-ref)) for o in outs):.2e}..{max(np.max(np.abs(o-ref)) for o in outs):.2e}")
