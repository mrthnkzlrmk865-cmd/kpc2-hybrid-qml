#!/usr/bin/env python3
"""Synthetic, offline, deterministic regression test for
scripts/20_build_dataset.py (pure assembly + flag functions). No network, no
real files.

Run: python -I -B scripts/test_build_dataset.py
"""
from __future__ import annotations
import importlib.util
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import pandas as pd  # noqa: E402

spec = importlib.util.spec_from_file_location("ds20", str(ROOT / "scripts" / "20_build_dataset.py"))
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

results = []
def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" — {detail}" if detail and not ok else ""))


# Synthetic agg (per-compound) frame, mimicking aggregate_duplicates output.
agg = pd.DataFrame({
    "std_smiles": ["A", "B", "C", "D"],
    "canonical_smiles": ["A", "B", "C", "D"],
    "molecule_chembl_id": ["CHEMBL1", "CHEMBL2", "CHEMBL3", "CHEMBL4"],
    "scaffold": ["s1", "s1", "s2", "s3"],
    "pIC50": [6.0, 7.0, 5.0, 8.0],
    "pIC50_mean": [6.0, 7.0, 5.0, 8.0],
    "pIC50_min": [6.0, 6.0, 5.0, 8.0],
    "pIC50_max": [6.0, 8.5, 5.0, 8.0],
    "pIC50_spread": [0.0, 2.5, 0.0, 0.0],
    "n_records": [1, 3, 2, 1],
    "n_assays": [1, 2, 2, 1],
    "assay_ids": ["a1", "a1|a2", "a3|a4", "a5"],
    "n_documents": [1, 2, 1, 1],
})
# Synthetic per-record std_ok: B measured in a1 (6.0) and a2 (8.5) -> range 2.5 (>1 -> cross-assay flag);
# C measured in a3 (5.0) and a4 (5.2) -> range 0.2 (not flagged); A,D single-assay.
std_ok = pd.DataFrame({
    "std_smiles": ["A", "B", "B", "B", "C", "C", "D"],
    "assay_chembl_id": ["a1", "a1", "a2", "a2", "a3", "a4", "a5"],
    "pIC50": [6.0, 6.0, 8.5, 8.5, 5.0, 5.2, 8.0],
    "document_year": [2005, 2010, 2012, 2012, 2015, 2015, 2020],
})

ca = mod.cross_assay_disagreement(std_ok, "pIC50", threshold_log=1.0)
check("cross-assay B flagged (range 2.5)", bool(ca.get("B")) is True, str(ca.to_dict()))
check("cross-assay C not flagged (range 0.2)", bool(ca.get("C")) is False, str(ca.to_dict()))
check("cross-assay A single-assay not flagged", bool(ca.get("A")) is False)

yr = mod.year_range(std_ok)
check("year_range B min/max", int(yr.loc["B", "year_min"]) == 2010 and int(yr.loc["B", "year_max"]) == 2012, str(yr))

ds = mod.assemble_processed(agg, std_ok, "pIC50")
check("assemble n rows", len(ds) == 4)
check("assemble columns present",
      {"flag_high_spread", "cross_assay_disagree_gt1log", "year_min", "year_max"}.issubset(ds.columns))
# D-009/D-059 flag: only B has n_records>1 and spread 2.5>1.0 (C spread 0.0).
fh = dict(zip(ds["std_smiles"], ds["flag_high_spread"]))
check("flag_high_spread only B", fh == {"A": False, "B": True, "C": False, "D": False}, str(fh))
cad = dict(zip(ds["std_smiles"], ds["cross_assay_disagree_gt1log"]))
check("cross_assay flag only B", cad == {"A": False, "B": True, "C": False, "D": False}, str(cad))
check("primary set keeps all (D-059 keep_median)", len(ds) == 4 and ds["pIC50"].notna().all())
# flags are MARKERS, not drops:
check("flagged rows retained, not removed", ds[ds["flag_high_spread"]].shape[0] == 1)

# median aggregation preserved from agg (B median 7.0, not mean of raw):
check("B pIC50 median preserved", abs(float(ds.set_index('std_smiles').loc['B', 'pIC50']) - 7.0) < 1e-9)

n_pass = sum(results)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
