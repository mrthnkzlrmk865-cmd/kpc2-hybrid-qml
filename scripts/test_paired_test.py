#!/usr/bin/env python3
"""
SYNTHETIC, OFFLINE, DETERMINISTIC test for the D-064 paired-test statistics
(scripts/52_paired_test.py). Abstract numbers, no biological data; no real
artifacts are read.

Checks the statistical machinery and the frozen success-criterion logic:
  1. cohen_dz matches mean/sd(ddof=1).
  2. Wilcoxon two-sided ~ 1 for symmetric-about-0 data, small for a clear shift.
  3. BH q-values >= raw p; BY >= BH.
  4. verdict() returns each of SUPPORTS / FAVORS_CLASSICAL / INCONCLUSIVE_NULL /
     MIXED for hand-built per-n inputs (the D-064 criterion applied verbatim).
  5. analyze() end-to-end on synthetic diffs gives the expected verdict and
     reproduces (determinism) across runs.
  6. rmse_sub computes RMSE on a compound subset correctly.

Run: OMP_NUM_THREADS=1 python -I -B scripts/test_paired_test.py
Exit 0 on all-pass, 1 on any failure.
"""
from __future__ import annotations

import importlib.util
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

_spec = importlib.util.spec_from_file_location("pt", ROOT / "scripts" / "52_paired_test.py")
pt = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(pt)

PASS = 0
FAIL = 0


def check(cond, msg):
    global PASS, FAIL
    if cond:
        PASS += 1; print(f"[PASS] {msg}")
    else:
        FAIL += 1; print(f"[FAIL] {msg}")


def test_cohen_dz():
    d = np.array([0.1, 0.2, 0.3, 0.2, 0.15])
    check(abs(pt.cohen_dz(d) - d.mean() / d.std(ddof=1)) < 1e-12, "cohen_dz = mean/sd(ddof=1)")
    check(pt.cohen_dz(np.zeros(5)) == 0.0, "cohen_dz = 0 for all-zero diff")


def test_wilcoxon():
    rng = np.random.default_rng(0)
    sym = rng.standard_normal(45); sym = sym - sym.mean()
    shifted = rng.standard_normal(45) + 2.0
    check(pt.wilcoxon_two_sided(sym) > 0.1, "Wilcoxon ~large for centered data")
    check(pt.wilcoxon_two_sided(shifted) < 1e-5, "Wilcoxon tiny for clear +shift")
    check(pt.wilcoxon_two_sided(np.zeros(10)) == 1.0, "Wilcoxon p=1 for all-zero")


def test_bh_by():
    p = [0.001, 0.02, 0.2, 0.5, 0.9, 0.04]
    q_bh, q_by = pt.bh_by(p)
    check(np.all(q_bh >= np.array(p) - 1e-12), "BH q >= raw p")
    check(np.all(q_by >= q_bh - 1e-12), "BY q >= BH q (more conservative)")


def _entry(n, q, median, dzlo, dzhi):
    return {"n": n, "q_bh": q, "median_diff": median, "dz_ci_low": dzlo, "dz_ci_high": dzhi}


def test_verdict():
    supports = [_entry(25, 0.5, -0.01, -0.1, 0.1), _entry(50, 0.01, 0.05, 0.02, 0.08)]
    check(pt.verdict(supports) == "SUPPORTS", "verdict SUPPORTS (sig hybrid-better n)")
    favors = [_entry(25, 0.5, 0.0, -0.1, 0.1), _entry(50, 0.01, -0.05, -0.08, -0.02)]
    check(pt.verdict(favors) == "FAVORS_CLASSICAL", "verdict FAVORS_CLASSICAL")
    incon = [_entry(25, 0.2, 0.01, -0.1, 0.1), _entry(50, 0.3, -0.01, -0.1, 0.1)]
    check(pt.verdict(incon) == "INCONCLUSIVE_NULL", "verdict INCONCLUSIVE_NULL (no q<0.05)")
    mixed = [_entry(25, 0.01, 0.05, 0.02, 0.08), _entry(50, 0.01, -0.05, -0.08, -0.02)]
    check(pt.verdict(mixed) == "MIXED", "verdict MIXED (both directions significant)")
    # an invalid n is excluded from the verdict
    inv = [_entry(25, 0.01, 0.05, 0.02, 0.08)]; inv[0]["invalid"] = True
    check(pt.verdict(inv) == "INCONCLUSIVE_NULL", "invalid n excluded from verdict")


def test_analyze_determinism():
    rng = np.random.default_rng(3)
    # n=25 clear hybrid advantage (+), others null
    diffs = {25: rng.standard_normal(45) * 0.02 + 0.2,
             50: rng.standard_normal(45) * 0.05,
             100: rng.standard_normal(45) * 0.05}
    a = pt.analyze({k: v.copy() for k, v in diffs.items()}, [25, 50, 100], "t")
    b = pt.analyze({k: v.copy() for k, v in diffs.items()}, [25, 50, 100], "t")
    check(a["verdict_bh"] == "SUPPORTS", f"analyze -> SUPPORTS (got {a['verdict_bh']})")
    check(all(abs(e1["dz_ci_low"] - e2["dz_ci_low"]) < 1e-12
              for e1, e2 in zip(a["per_n"], b["per_n"])), "analyze bootstrap is deterministic")


def test_rmse_sub():
    pred = np.array([1.0, 2.0, 3.0, 4.0]); y = np.array([1.0, 2.0, 0.0, 0.0])
    keep = np.array([0, 1])
    check(abs(pt.rmse_sub(pred, y, keep)) < 1e-12, "rmse_sub = 0 on exact subset")
    keep2 = np.array([2, 3])
    check(abs(pt.rmse_sub(pred, y, keep2) - np.sqrt((9 + 16) / 2)) < 1e-12, "rmse_sub subset value")


def main():
    print("=" * 74)
    print("SYNTHETIC, DATA-INDEPENDENT ENGINEERING VALIDATION (no biological data)")
    print("D-064 paired-test statistics (scripts/52_paired_test.py)")
    print("=" * 74)
    test_cohen_dz()
    test_wilcoxon()
    test_bh_by()
    test_verdict()
    test_analyze_determinism()
    test_rmse_sub()
    print("-" * 74)
    print(f"{PASS}/{PASS + FAIL} checks passed")
    print("SYNTHETIC, DATA-INDEPENDENT ENGINEERING VALIDATION (no biological data)")
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
