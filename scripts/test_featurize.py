#!/usr/bin/env python3
"""Synthetic, offline, deterministic test for scripts/30_featurize.py.
Uses tiny real SMILES and RDKit (offline, deterministic). No network, no files.

Run: python -I -B scripts/test_featurize.py
"""
from __future__ import annotations
import importlib.util
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import numpy as np  # noqa: E402

spec = importlib.util.spec_from_file_location("feat30", str(ROOT / "scripts" / "30_featurize.py"))
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

results = []
def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" — {detail}" if detail and not ok else ""))

# ---- ECFP4 ----
v = mod.ecfp4_row("CCO")
check("ecfp4 shape 2048", v.shape == (2048,))
check("ecfp4 dtype uint8", v.dtype == np.uint8)
check("ecfp4 binary", set(np.unique(v)).issubset({0, 1}))
check("ecfp4 nonzero for ethanol", v.sum() > 0)
check("ecfp4 deterministic", np.array_equal(v, mod.ecfp4_row("CCO")))
check("ecfp4 differs for different mols", not np.array_equal(v, mod.ecfp4_row("c1ccccc1")))
check("ecfp4 unparsable -> all zeros", mod.ecfp4_row("not_a_smiles!!").sum() == 0)

# ---- descriptors ----
from rdkit.Chem import Descriptors
molwt_fn = [("MolWt", Descriptors.MolWt)]
d = mod.descriptor_row("CCO", molwt_fn)
check("descriptor MolWt(CCO) ~ 46.07", abs(float(d[0]) - 46.07) < 0.1, str(d))
check("descriptor deterministic", float(d[0]) == float(mod.descriptor_row("CCO", molwt_fn)[0]))
dbad = mod.descriptor_row("not_a_smiles!!", molwt_fn)
check("descriptor unparsable -> NaN", np.isnan(dbad[0]))

def _raises(_m):
    raise ValueError("boom")
draise = mod.descriptor_row("CCO", [("Bad", _raises)])
check("descriptor error -> NaN (not crash)", np.isnan(draise[0]))

# float64-finite value that overflows float32 (mimics Ipc) -> NaN, never inf.
_big = float(np.finfo(np.float32).max) * 10.0  # finite in float64, inf in float32
dovf = mod.descriptor_row("CCO", [("BigFinite", lambda _m: _big)])
check("descriptor float32-overflow -> NaN", np.isnan(dovf[0]), str(dovf))
check("descriptor float32-overflow not inf", not np.isinf(dovf[0]))
check("descriptor overflow dtype float32", dovf.dtype == np.float32)

# ---- featurize (stacking + alignment) ----
smis = ["CCO", "c1ccccc1", "CC(=O)O"]
ecfp, desc = mod.featurize(smis, molwt_fn)
check("featurize ecfp shape", ecfp.shape == (3, 2048))
check("featurize desc shape", desc.shape == (3, 1))
check("featurize row alignment ecfp[0]==ecfp4_row(CCO)", np.array_equal(ecfp[0], mod.ecfp4_row("CCO")))
check("featurize empty input ok", mod.featurize([], molwt_fn)[0].shape == (0, 2048))

# full RDKit descriptor list is non-empty and has MolWt
fns = mod.descriptor_functions()
names = [n for n, _ in fns]
check("descriptor_functions non-empty", len(fns) > 50, str(len(fns)))
check("descriptor list includes MolWt", "MolWt" in names)

n_pass = sum(results)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
