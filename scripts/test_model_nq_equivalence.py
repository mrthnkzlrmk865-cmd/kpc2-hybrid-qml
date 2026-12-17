#!/usr/bin/env python3
"""
Synthetic equivalence test for src/hybrid/model_nq.HybridModelNQ (Phase 7).

Proves the n-parameterized hybrid model reproduces the frozen-by-merge n=4
model (src/hybrid/model.py) BIT-FOR-BIT (init params, forward, full-MSE
gradient), and that its n=8 parameter counts match the D-074 derivation. No
biological data; fully synthetic and deterministic (python -I -B).
"""
from __future__ import annotations

import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.hybrid import model as frozen          # noqa: E402
from src.hybrid.model_nq import HybridModelNQ    # noqa: E402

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


# ---- n=4 bit-identity vs the frozen model -------------------------------
m4 = HybridModelNQ(4, 2)
fm = frozen.HybridModel()

check("n=4 circuit trainable == 20", m4.n_circuit == 20)
check("n=4 readout == 5", m4.n_readout == 5)
check("n=4 total == 25", m4.n_total == 25)

for seed in (0, 1, 20260201, 20260201 + 7):
    p_nq = m4.init_params(seed)
    p_fz = fm.init_params(seed)
    check(f"init w_full bit-identical (seed {seed})",
          np.array_equal(p_nq.w_full, p_fz.w_full))
    check(f"init Wr bit-identical (seed {seed})",
          np.array_equal(p_nq.Wr, p_fz.Wr))
    check(f"init br bit-identical (seed {seed})",
          np.array_equal(p_nq.br, p_fz.br))

rng = np.random.default_rng(99)
X = rng.standard_normal((11, 4))
y = rng.standard_normal(11)
p_nq = m4.init_params(123)
p_fz = fm.init_params(123)

z_nq = m4.predict(p_nq, X)
z_fz = fm.predict(p_fz, X)
check("n=4 forward identical", np.allclose(z_nq, z_fz, rtol=0, atol=0))

g_nq = m4.grad(p_nq, X, y)
g_fz = fm.grad(p_fz, X, y)
check("n=4 full-MSE gradient identical", np.allclose(g_nq, g_fz, rtol=0, atol=0))

# ---- ravel/unravel round-trip ------------------------------------------
v = m4.ravel(p_nq)
check("n=4 ravel length == 25", v.size == 25)
p_rt = m4.unravel(v, p_nq)
check("ravel/unravel round-trip", np.array_equal(m4.ravel(p_rt), v))

# ---- n=8 D-074 parameter counts ----------------------------------------
m8 = HybridModelNQ(8, 2)
check("n=8 circuit trainable == 40 (3nL-n)", m8.n_circuit == 40)
check("n=8 readout == 9 (n+1)", m8.n_readout == 9)
check("n=8 total == 49 (3nL+1)", m8.n_total == 49)

p8 = m8.init_params(7)
check("n=8 w_full shape (2,8,3)", p8.w_full.shape == (2, 8, 3))
check("n=8 Wr shape (1,8)", p8.Wr.shape == (1, 8))
X8 = rng.standard_normal((6, 8))
check("n=8 predict returns (B,)", m8.predict(p8, X8).shape == (6,))
check("n=8 grad length == 49", m8.grad(p8, X8, rng.standard_normal(6)).size == 49)

print("-" * 60)
print(f"{ok}/{ok + fail} checks passed")
print("SYNTHETIC, DATA-INDEPENDENT ENGINEERING VALIDATION (no biological data)")
sys.exit(1 if fail else 0)
