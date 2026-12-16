#!/usr/bin/env python3
"""Synthetic, offline, deterministic test for scripts/21_activity_cliffs_secondary.py.
No network, no real files.

Run: python -I -B scripts/test_activity_cliffs_secondary.py
"""
from __future__ import annotations
import importlib.util
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

spec = importlib.util.spec_from_file_location("cliffs21", str(ROOT / "scripts" / "21_activity_cliffs_secondary.py"))
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

results = []
def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" — {detail}" if detail and not ok else ""))

# Two real valid structures; gate on |delta| only (sim=0) to stay independent of
# exact Tanimoto, then prove sim gating and |delta| gating both work.
smi = ["CCO", "c1ccccc1"]
val = [5.0, 6.5]  # |delta| = 1.5

c_loose = mod.count_cliffs(smi, val, sim_thresh=0.0, dval_thresh=1.0)
check("loose |Δ|=1.5≥1.0 with sim≥0 -> 1 pair", c_loose["n_cliff_pairs"] == 1, str(c_loose))
check("loose 2 compounds involved", c_loose["n_compounds_in_cliffs"] == 2)

c_strict_dval = mod.count_cliffs(smi, val, sim_thresh=0.0, dval_thresh=2.0)
check("strict |Δ|=1.5<2.0 -> 0 pairs", c_strict_dval["n_cliff_pairs"] == 0, str(c_strict_dval))

c_sim = mod.count_cliffs(smi, val, sim_thresh=1.1, dval_thresh=1.0)
check("impossible sim -> 0 pairs", c_sim["n_cliff_pairs"] == 0, str(c_sim))

# interpret() branches
weak = mod.interpret({"frac_compounds_in_cliffs": 0.02}, {"frac_compounds_in_cliffs": 0.03})
check("interpret WEAKENS when secondary<0.05", weak.startswith("WEAKENS"), weak)
strong = mod.interpret({"frac_compounds_in_cliffs": 0.03}, {"frac_compounds_in_cliffs": 0.15})
check("interpret STRENGTHENS when secondary large & >=2x", strong.startswith("STRENGTHENS"), strong)
neutral = mod.interpret({"frac_compounds_in_cliffs": 0.06}, {"frac_compounds_in_cliffs": 0.08})
check("interpret NEUTRAL otherwise", neutral.startswith("NEUTRAL"), neutral)

n_pass = sum(results)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
