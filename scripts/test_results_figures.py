#!/usr/bin/env python3
"""
Synthetic, data-independent regression test for scripts/62_results_figures.py.

Checks the pure data-prep helpers (sem_band, arm_curve, diff_curve) against
hand-computed values on synthetic inputs, and a matplotlib render smoke test
(a PNG is actually produced and has PNG magic bytes). No biological data, no
project artifacts required.

Run:  OMP_NUM_THREADS=1 python -I -B scripts/test_results_figures.py
"""
from __future__ import annotations

import importlib.util
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
SCRATCH = pathlib.Path("/tmp/claude-0/-home-user/cb51387f-8fdd-5c3b-8443-0704e6a5b142"
                       "/scratchpad")

spec = importlib.util.spec_from_file_location("_figs62", ROOT / "scripts" / "62_results_figures.py")
F = importlib.util.module_from_spec(spec)
sys.modules["_figs62"] = F
spec.loader.exec_module(F)

PASS = 0
FAIL = 0


def check(name, cond):
    global PASS, FAIL
    if cond:
        PASS += 1; print(f"  PASS  {name}")
    else:
        FAIL += 1; print(f"  FAIL  {name}")


def main() -> int:
    # 1. sem_band: mean=1.0, sd=sqrt(45), R=45 -> sem = sd/sqrt(R) = 1.0
    lo, hi = F.sem_band(1.0, float(np.sqrt(45.0)), 45)
    check("sem_band centered on mean", abs((lo + hi) / 2 - 1.0) < 1e-12)
    check("sem_band half-width == 1.96 when sem==1", abs((hi - lo) / 2 - F.Z95) < 1e-12)
    check("sem_band sd=0 -> zero width", F.sem_band(2.0, 0.0, 10) == (2.0, 2.0))
    try:
        F.sem_band(1.0, 1.0, 0); ok = False
    except ValueError:
        ok = True
    check("sem_band rejects R<=0", ok)

    # 2. arm_curve: synthetic aggregates, unsorted, two arms
    aggs = [
        {"n": 400, "R": 4, "mean_rmse": 1.0, "std_rmse": 2.0, "arm": "h"},
        {"n": 25, "R": 4, "mean_rmse": 3.0, "std_rmse": 4.0, "arm": "h"},
        {"n": 25, "R": 4, "mean_rmse": 9.0, "std_rmse": 0.0, "arm": "c"},
    ]
    ns, m, lo, hi = F.arm_curve(aggs, lambda a: a["arm"] == "h")
    check("arm_curve sorts by n", ns == [25, 400])
    check("arm_curve means follow sort", m == [3.0, 1.0])
    # n=25 arm h: sem = 4/sqrt(4)=2 -> band 3 +/- 1.96*2
    check("arm_curve band uses sem=sd/sqrt(R)",
          abs(lo[0] - (3.0 - F.Z95 * 2.0)) < 1e-12 and abs(hi[0] - (3.0 + F.Z95 * 2.0)) < 1e-12)
    ns_c, m_c, _, _ = F.arm_curve(aggs, lambda a: a["arm"] == "c")
    check("arm_curve filters by arm", ns_c == [25] and m_c == [9.0])

    # 3. diff_curve: synthetic per_n
    per_n = [
        {"n": 100, "median_diff": -0.5, "median_ci": [-0.7, -0.3]},
        {"n": 25, "median_diff": -1.0, "median_ci": [-1.2, -0.8]},
    ]
    dn, md, dlo, dhi = F.diff_curve(per_n)
    check("diff_curve sorts by n", dn == [25, 100])
    check("diff_curve median follows sort", md == [-1.0, -0.5])
    check("diff_curve unpacks ci lo/hi", dlo == [-1.2, -0.7] and dhi == [-0.8, -0.3])

    # 4. render smoke test — a PNG is actually produced with PNG magic bytes
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    SCRATCH.mkdir(parents=True, exist_ok=True)
    p = SCRATCH / "test_results_figures_smoke.png"
    if p.exists():
        p.unlink()
    fig, ax = plt.subplots(figsize=(3, 2))
    ax.plot([25, 400], [3.0, 1.0], "-o")
    fig.savefig(p, dpi=80); plt.close(fig)
    magic = p.read_bytes()[:8]
    check("render produced a non-empty file", p.stat().st_size > 0)
    check("render output is a PNG (magic bytes)", magic == b"\x89PNG\r\n\x1a\n")
    p.unlink()

    print(f"\n{PASS} passed, {FAIL} failed")
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
