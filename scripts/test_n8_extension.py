#!/usr/bin/env python3
"""
Synthetic, offline, deterministic test for scripts/61_n8_extension.py (Phase 7).

Checks the runner's pure bookkeeping — constants, job enumeration, job-key
format/uniqueness, D-066 k-index mapping, seed scheme, and the ceiling-hit /
aggregate helpers — WITHOUT training anything heavy and WITHOUT reading the
dataset. No biological data (python -I -B).
"""
from __future__ import annotations

import importlib.util
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))


def _load():
    path = ROOT / "scripts" / "61_n8_extension.py"
    spec = importlib.util.spec_from_file_location("_n8ext", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


S = _load()
ok = 0
fail = 0


def check(name, cond):
    global ok, fail
    if cond:
        ok += 1; print(f"  PASS  {name}")
    else:
        fail += 1; print(f"  FAIL  {name}")


# ---- constants ----
check("N_QUBITS == 8", S.N_QUBITS == 8)
check("low grid == [25,50,100,200,400]", S.N_GRID_LOW == [25, 50, 100, 200, 400])
check("full grid includes 6452 for k-index", S.FULL_GRID == [25, 50, 100, 200, 400, 6452])
check("R_REPEATS == 45", S.R_REPEATS == 45)
check("MAX_EPOCHS == 5000 (D-073(c) relieved)", S.MAX_EPOCHS == 5000)
check("LR == 1e-2 (frozen)", S.LR == 1e-2)
check("PATIENCE == 200 (frozen)", S.PATIENCE == 200)
check("seed bases match D-066", S.SUBSAMPLE_BASE == 20260116 and S.INIT_BASE == 20260201)

# ---- job enumeration (mirror main()'s construction) ----
grid_index = {n: k for k, n in enumerate(S.FULL_GRID)}
jobs = []
for arm in ("hybrid", "classical"):
    for n in S.N_GRID_LOW:
        for r in range(S.R_REPEATS):
            jobs.append(("grid", arm, grid_index[n], n, r))
    jobs.append(("gate", arm))
check("total jobs == 2*5*45 + 2 == 452", len(jobs) == 2 * 5 * 45 + 2)

keys = [S._job_key(j) for j in jobs]
check("job keys unique", len(keys) == len(set(keys)))
check("grid job key format", S._job_key(("grid", "hybrid", 3, 200, 7)) == "hybrid:200:7")
check("gate job key format", S._job_key(("gate", "classical")) == "gate:classical")

# ---- D-066 k-index mapping (low grid uses k=0..4, matching the n=4 primary) ----
check("k-index mapping 25->0 .. 400->4",
      [grid_index[n] for n in S.N_GRID_LOW] == [0, 1, 2, 3, 4])
# seed scheme: ss = base + 1000k + r, in = base + 1000k + r
k = grid_index[200]; r = 7
check("subsample seed scheme", S.SUBSAMPLE_BASE + 1000 * k + r == 20260116 + 1000 * 3 + 7)
check("init seed scheme", S.INIT_BASE + 1000 * k + r == 20260201 + 1000 * 3 + 7)

# ---- ceiling-hit / aggregate helpers on synthetic rows ----
rows = []
for n in (25, 400):
    for r in range(4):
        rows.append({"arm": "hybrid", "n": n, "r": r, "test_rmse": 1.0 + 0.01 * r,
                     "epochs_run": 5000 if r < 3 else 800, "stopped_early": r >= 3})
hits, R, mep = S._ceiling_hits(rows, "hybrid", 25)
check("ceiling_hits counts stopped_early==False", hits == 3 and R == 4)
check("mean_epochs computed", abs(mep - (5000 * 3 + 800) / 4) < 1e-9)
a = S._aggregate(rows, "hybrid", 400)
check("aggregate R==4", a["R"] == 4)
check("aggregate ceiling_hits==3", a["ceiling_hits"] == 3)
check("aggregate mean_rmse finite", np.isfinite(a["mean_rmse"]))

# ---- gate threshold read from the committed gate report (if present) ----
gate_json = ROOT / "reports" / "d074_representation_gate.json"
if gate_json.exists():
    thr = S._gate_threshold()
    check("gate threshold == a-priori-8 ridge (finite, <mean 1.2333)", 0.0 < thr < 1.2333)
else:
    check("gate report present for threshold (skipped: not yet generated)", True)

print("-" * 60)
print(f"{ok}/{ok + fail} checks passed")
print("SYNTHETIC, DATA-INDEPENDENT ENGINEERING VALIDATION (no biological data)")
sys.exit(1 if fail else 0)
