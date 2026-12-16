#!/usr/bin/env python3
"""Synthetic, offline, deterministic test for scripts/40_split.py.
No network, no files, no model. Exercises the pure helpers and the frozen
splitter on a tiny synthetic scaffold set.

Run: python -I -B scripts/test_split.py
"""
from __future__ import annotations
import importlib.util
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import pandas as pd  # noqa: E402

spec = importlib.util.spec_from_file_location("split40", str(ROOT / "scripts" / "40_split.py"))
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

results = []
def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" — {detail}" if detail and not ok else ""))

# ---- prepare_scaffold_labels: blanks/NaN -> single sentinel ----
s = pd.Series(["c1ccccc1", None, "", "   ", "c1ccccc1", "C1CCCCC1", float("nan")])
labs = mod.prepare_scaffold_labels(s)
check("labels length preserved", len(labs) == len(s))
check("NaN/empty/whitespace -> sentinel",
      labs[1] == mod.NO_SCAFFOLD and labs[2] == mod.NO_SCAFFOLD
      and labs[3] == mod.NO_SCAFFOLD and labs[6] == mod.NO_SCAFFOLD, str(labs))
check("real scaffolds passed through", labs[0] == "c1ccccc1" and labs[5] == "C1CCCCC1")
check("sentinel is non-blank (splitter-legal)", mod.NO_SCAFFOLD.strip() != "")

# ---- frozen splitter: scaffold-disjoint folds on a synthetic set ----
# 12 scaffolds, varied group sizes, >= n_folds distinct groups.
scaffolds = (["A"] * 5 + ["B"] * 4 + ["C"] * 3 + ["D"] * 2
             + ["E", "F", "G", "H", "I", "J", "K", "L"])
from src.preprocess.standardize import scaffold_split_indices
folds = scaffold_split_indices(scaffolds, n_folds=5)
check("folds partition all rows",
      sum(len(f) for f in folds) == len(scaffolds)
      and len({i for f in folds for i in f}) == len(scaffolds))

leak = mod.scaffold_leakage(folds, scaffolds)
check("no scaffold leakage on real split", leak["leaked"] is False, str(leak))

# ---- scaffold_leakage detects a deliberately leaked assignment ----
bad_folds = [[0, 1], [2, 3]]          # scaffold "A" (idx 0) and (idx 1) same fold ok,
bad_scaf = ["A", "B", "A", "C"]       # but "A" also at idx 2 in the other fold -> leak
badleak = mod.scaffold_leakage(bad_folds, bad_scaf)
check("leakage detector flags a leak", badleak["leaked"] is True
      and badleak["n_scaffolds_in_multiple_folds"] == 1, str(badleak))

# ---- fold_report sizes/coverage ----
rep = mod.fold_report(folds, scaffolds)
check("report total == n", rep["n_total"] == len(scaffolds))
check("report has one entry per fold", len(rep["folds"]) == 5)
check("fold 0 marked test", rep["folds"][0]["role"] == "test")
check("folds 1-4 marked train_pool",
      all(rep["folds"][i]["role"] == "train_pool" for i in range(1, 5)))
check("n_scaffolds per fold <= n_compounds per fold",
      all(f["n_scaffolds"] <= f["n_compounds"] for f in rep["folds"]))

# ---- determinism ----
folds2 = scaffold_split_indices(scaffolds, n_folds=5)
check("splitter deterministic", [sorted(f) for f in folds] == [sorted(f) for f in folds2])

# ---- sentinel group stays together (no leakage) when blanks present ----
scaf_blank = ["A", "A", mod.NO_SCAFFOLD, mod.NO_SCAFFOLD, "B", "C", "D", "E", mod.NO_SCAFFOLD, "F"]
fb = scaffold_split_indices(scaf_blank, n_folds=5)
check("sentinel group not leaked", mod.scaffold_leakage(fb, scaf_blank)["leaked"] is False)

n_pass = sum(results)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
