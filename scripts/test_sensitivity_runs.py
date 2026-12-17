#!/usr/bin/env python3
"""
Synthetic, offline, deterministic regression test for scripts/53_sensitivity_runs.py.
No biological data; validates the NEW wiring only (init scaling, seed/config
consistency, job-list integrity). The D-064 statistics themselves are covered by
scripts/test_paired_test.py.

Run: OMP_NUM_THREADS=1 python -I -B scripts/test_sensitivity_runs.py
"""
from __future__ import annotations

import importlib.util
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.hybrid.model import HybridModel  # noqa: E402

spec = importlib.util.spec_from_file_location(
    "s53", str(ROOT / "scripts" / "53_sensitivity_runs.py"))
S = importlib.util.module_from_spec(spec)
spec.loader.exec_module(S)

ok = 0
fail = 0


def check(name, cond):
    global ok, fail
    if cond:
        ok += 1; print(f"[PASS] {name}")
    else:
        fail += 1; print(f"[FAIL] {name}")


# 1. hybrid_init(seed, 0.01) reproduces the frozen primary init bit-for-bit
for seed in (20260201, 20261234, 777):
    a = S.hybrid_init(seed, 0.01)
    b = HybridModel().init_params(seed)
    check(f"hybrid_init q=0.01 == primary init (seed {seed}) w_full",
          np.array_equal(a.w_full, b.w_full))
    check(f"hybrid_init q=0.01 == primary init (seed {seed}) readout",
          np.array_equal(a.Wr, b.Wr) and np.array_equal(a.br, b.br))

# 2. scaling the circuit block is exactly linear; readout unchanged across scale
base = S.hybrid_init(42, 0.01)
for q in (0.005, 0.02, 0.05):
    p = S.hybrid_init(42, q)
    # compare against q*w directly (base = 0.01*w), avoiding double-rounding in the check
    w = base.w_full / 0.01
    check(f"hybrid_init circuit scales linearly (q={q})",
          np.allclose(p.w_full, q * w, rtol=1e-12, atol=1e-15))
    check(f"hybrid_init readout invariant to q (q={q})",
          np.array_equal(p.Wr, base.Wr) and np.array_equal(p.br, base.br))

# 3. CONFIGS / SENSITIVITIES consistency
check("every sensitivity is in CONFIGS", all(s in S.CONFIGS for s in S.SENSITIVITIES))
check("primary_classical trains classical only",
      S.CONFIGS["primary_classical"][3] == ("classical",))
for s in S.SENSITIVITIES:
    maxep, lr, q, arms, pair = S.CONFIGS[s]
    check(f"{s} trains the hybrid arm", "hybrid" in arms)
    # the classical pairing baseline must itself train the classical arm
    check(f"{s} classical pair '{pair}' trains classical",
          "classical" in S.CONFIGS[pair][3])
    # qinit sensitivities must not retrain classical (pair to frozen primary)
    if s.startswith("qinit"):
        check(f"{s} pairs to primary_classical", pair == "primary_classical")
        check(f"{s} does not retrain classical", "classical" not in arms)

# 4. quantum-init sensitivities vary only q; epochs/LR stay frozen
for s in ("qinit0.005", "qinit0.02"):
    maxep, lr, q, arms, pair = S.CONFIGS[s]
    check(f"{s} keeps frozen epochs/LR", maxep == S.FROZEN_EPOCHS and lr == S.FROZEN_LR)
check("epochs5000 keeps frozen LR + default q",
      S.CONFIGS["epochs5000"][0] == 5000 and S.CONFIGS["epochs5000"][1] == S.FROZEN_LR
      and S.CONFIGS["epochs5000"][2] == 0.01)
check("LR sensitivities are below the frozen LR (one-directional)",
      S.CONFIGS["lr1e-3"][1] < S.FROZEN_LR and S.CONFIGS["lr3e-3"][1] < S.FROZEN_LR)

# 5. k-index matches the primary full-grid mapping (seeds line up with 51/52)
gi = {n: k for k, n in enumerate(S.FULL_GRID)}
check("low grid maps to k=0..4", [gi[n] for n in S.N_GRID_LOW] == [0, 1, 2, 3, 4])

# 6. job-key format + uniqueness for a sample job set
jobs = [(cfg, arm, n, r)
        for cfg, (_, _, _, arms, _) in S.CONFIGS.items()
        for arm in arms for n in S.N_GRID_LOW for r in range(S.R_REPEATS)]
keys = [S._job_key(j) for j in jobs]
check("job keys unique", len(keys) == len(set(keys)))
check("job key format", S._job_key(("epochs5000", "hybrid", 100, 7)) == "epochs5000:hybrid:100:7")

# expected job count: hybrid for 5 sensitivities + classical for 4 configs (primary + epochs5000 + 2 LR)
exp = (5 * len(S.N_GRID_LOW) * S.R_REPEATS) + (4 * len(S.N_GRID_LOW) * S.R_REPEATS)
check("total job count", len(jobs) == exp)

print("-" * 60)
print(f"{ok}/{ok + fail} checks passed")
print("SYNTHETIC, DATA-INDEPENDENT ENGINEERING VALIDATION (no biological data)")
sys.exit(1 if fail else 0)
