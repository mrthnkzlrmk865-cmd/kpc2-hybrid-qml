#!/usr/bin/env python3
"""Synthetic, offline, deterministic test for scripts/32_representation_gate.py.
No network, no files, no hypothesis-test model. Exercises the pure helpers:
train-only preprocessing, the gate decision logic, a-priori selection, fold rows,
and a probe on synthetic data with/without signal.

Run: python -I -B scripts/test_representation_gate.py
"""
from __future__ import annotations
import importlib.util
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import numpy as np  # noqa: E402

spec = importlib.util.spec_from_file_location("gate32", str(ROOT / "scripts" / "32_representation_gate.py"))
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

results = []
def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" — {detail}" if detail and not ok else ""))

# ---- fold_rows ----
fl = {"0": ["t0a", "t0b"], "1": ["a", "b"], "2": ["c"], "3": ["d"], "4": ["e", "f"]}
id2row = {m: i for i, m in enumerate(["a", "b", "c", "d", "e", "f", "t0a", "t0b"])}
tr = mod.fold_rows(fl, id2row, [1, 2, 3])
va = mod.fold_rows(fl, id2row, [4])
check("fold_rows train = folds 1,2,3", list(tr) == [0, 1, 2, 3])
check("fold_rows val = fold 4", list(va) == [4, 5])
check("fold_rows excludes fold 0 ids", 6 not in tr and 7 not in tr and 6 not in va)

# ---- prep: train-fit impute + z-score; no validation leakage ----
Xtr = np.array([[1.0, np.nan], [3.0, 10.0], [5.0, 20.0]])
Xva = np.array([[np.nan, 15.0]])
Ptr, Pva = mod.prep(Xtr, Xva)
check("prep no NaN out", not np.isnan(Ptr).any() and not np.isnan(Pva).any())
check("prep train col0 ~zero mean", abs(Ptr[:, 0].mean()) < 1e-9)
# val col0 NaN imputed with TRAIN median (median of 1,3,5 = 3) -> standardized to ~0
check("prep val NaN imputed with train median", abs(Pva[0, 0] - 0.0) < 1e-9, str(Pva))
# changing validation values must NOT change the train scaling (no leakage)
Ptr2, _ = mod.prep(Xtr, Xva * 1000)
check("prep train scaling independent of val", np.allclose(Ptr, Ptr2))

# ---- gate_decision logic ----
g_pass = mod.gate_decision(1.0, {"ridge": 0.97, "rf": 0.90})   # best reduction 10% >=5%
check("gate passes when best model >=5% reduction", g_pass["passed"] is True)
check("gate reports best reduction", abs(g_pass["best_relative_reduction"] - 0.10) < 1e-9)
g_fail = mod.gate_decision(1.0, {"ridge": 0.99, "rf": 0.98})   # best reduction 2% <5%
check("gate fails when below threshold", g_fail["passed"] is False)
g_worse = mod.gate_decision(1.0, {"ridge": 0.94, "rf": 1.05})  # rf worse than mean
check("gate fails when a model is worse than mean", g_worse["passed"] is False,
      str(g_worse))
g_edge = mod.gate_decision(1.0, {"ridge": 0.95, "rf": 0.96})   # exactly 5%
check("gate passes at exactly 5%", g_edge["passed"] is True)

# ---- select_apriori ----
names = ["A", "MolWt", "B", "TPSA", "MolLogP", "NumHDonors"]
desc = np.arange(6 * 6, dtype=float).reshape(6, 6)
sub, idx = mod.select_apriori(desc, names, ["MolWt", "MolLogP", "TPSA", "NumHDonors"])
check("select_apriori indices", idx == [1, 4, 3, 5])
check("select_apriori shape", sub.shape == (6, 4))
check("select_apriori picks right columns", np.array_equal(sub[:, 0], desc[:, 1]))

# ---- probe on synthetic signal vs no-signal ----
rng = np.random.default_rng(0)
n = 200
Xsig = rng.standard_normal((n, 3))
ysig = Xsig[:, 0] * 2.0 + 0.1 * rng.standard_normal(n)       # strong linear signal
Xtr_s, Xva_s = Xsig[:150], Xsig[150:]
ytr_s, yva_s = ysig[:150], ysig[150:]
Ptr_s, Pva_s = mod.prep(Xtr_s, Xva_s)
pr_sig = mod.probe_rmse(Ptr_s, Pva_s, ytr_s, yva_s)
rmse_mean_s = mod.rmse(np.full(len(yva_s), ytr_s.mean()), yva_s)
check("signal: better model beats mean by >5%",
      mod.gate_decision(rmse_mean_s, pr_sig)["passed"] is True, str(pr_sig))
ynoise = 0.1 * rng.standard_normal(n) + 5.0                  # no dependence on X
Ptr_n, Pva_n = mod.prep(Xtr_s, Xva_s)
pr_noise = mod.probe_rmse(Ptr_n, Pva_n, ynoise[:150], ynoise[150:])
rmse_mean_n = mod.rmse(np.full(50, ynoise[:150].mean()), ynoise[150:])
check("no-signal: gate does NOT pass",
      mod.gate_decision(rmse_mean_n, pr_noise)["passed"] is False, str(pr_noise))

n_pass = sum(results)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
