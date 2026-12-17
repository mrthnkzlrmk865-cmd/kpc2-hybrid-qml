#!/usr/bin/env python3
"""
Synthetic equivalence test for src/classical/control_nq.Control (Phase 7).

Proves the n-parameterized matched control reproduces the frozen-by-merge n=4
control (src/classical/mlp.py) BIT-FOR-BIT (init params, forward, full-MSE
gradient), that its gradient equals central finite differences, and that its
n=8 parameter counts match the D-074 derivation. No biological data; fully
synthetic and deterministic (python -I -B).
"""
from __future__ import annotations

import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.classical import mlp as frozen                       # noqa: E402
from src.classical.control_nq import Control, hidden_width     # noqa: E402

ok = 0
fail = 0


def check(name: str, cond: bool) -> None:
    global ok, fail
    if cond:
        ok += 1
        print(f"  PASS  {name}")
    else:
        fail += 1
        print(f"  FAIL  {name}")


# ---- matched hidden width ----------------------------------------------
check("hidden_width(2) == 2", hidden_width(2) == 2)
try:
    hidden_width(3)
    check("hidden_width(3) rejected (non-integer)", False)
except ValueError:
    check("hidden_width(3) rejected (non-integer)", True)

# ---- n=4 bit-identity vs the frozen control ----------------------------
c4 = Control(4, 2)
check("n=4 block == 20", c4.n_block == 20)
check("n=4 readout == 5", c4.n_readout == 5)
check("n=4 total == 25", c4.n_total == 25)

for scheme in ("glorot", "small_angle"):
    for seed in (0, 1, 20260201, 20260201 + 3):
        p_nq = c4.init_params(seed, scheme=scheme)
        p_fz = frozen.init_params(seed, scheme=scheme)
        same = (np.array_equal(p_nq.W1, p_fz.W1) and np.array_equal(p_nq.W2, p_fz.W2)
                and np.array_equal(p_nq.b2, p_fz.b2) and np.array_equal(p_nq.Wr, p_fz.Wr)
                and np.array_equal(p_nq.br, p_fz.br))
        check(f"init bit-identical ({scheme}, seed {seed})", same)

rng = np.random.default_rng(42)
X = rng.standard_normal((13, 4))
y = rng.standard_normal(13)
p_nq = c4.init_params(5)
p_fz = frozen.init_params(5)
check("n=4 forward identical", np.allclose(c4.forward(p_nq, X), frozen.forward(p_fz, X), rtol=0, atol=0))

yhat, acts = c4.forward(p_nq, X, cache=True)
g_nq = c4.backward(p_nq, y, yhat, acts).ravel()
yhat_fz, acts_fz = frozen.forward(p_fz, X, cache=True)
g_fz = frozen.backward(p_fz, y, yhat_fz, acts_fz).ravel()
check("n=4 full-MSE gradient identical", np.allclose(g_nq, g_fz, rtol=0, atol=0))

# ---- n=8 gradient vs central finite differences ------------------------
c8 = Control(8, 2)
check("n=8 block == 40 (2nh+n)", c8.n_block == 40)
check("n=8 readout == 9 (n+1)", c8.n_readout == 9)
check("n=8 total == 49", c8.n_total == 49)

X8 = rng.standard_normal((9, 8))
y8 = rng.standard_normal(9)
p8 = c8.init_params(11)


def loss_at(v):
    p = c8.from_ravel(v)
    return frozen.mse_loss(c8.forward(p, X8), y8)


yhat8, acts8 = c8.forward(p8, X8, cache=True)
g_an = c8.backward(p8, y8, yhat8, acts8).ravel()
v0 = p8.ravel()
eps = 1e-6
g_fd = np.zeros_like(v0)
for i in range(v0.size):
    vp = v0.copy(); vp[i] += eps
    vm = v0.copy(); vm[i] -= eps
    g_fd[i] = (loss_at(vp) - loss_at(vm)) / (2 * eps)
check("n=8 analytic grad == finite diff (<1e-7)", np.max(np.abs(g_an - g_fd)) < 1e-7)

# ---- output range matches <Z_q> in [-1,1]^n ----------------------------
a2 = np.tanh(np.tanh(X8 @ p8.W1.T) @ p8.W2.T + p8.b2)
check("n=8 block output in [-1,1]^8", a2.shape == (9, 8) and np.all(np.abs(a2) <= 1.0))

print("-" * 60)
print(f"{ok}/{ok + fail} checks passed")
print("SYNTHETIC, DATA-INDEPENDENT ENGINEERING VALIDATION (no biological data)")
sys.exit(1 if fail else 0)
