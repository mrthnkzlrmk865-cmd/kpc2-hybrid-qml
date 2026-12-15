#!/usr/bin/env python3
"""
D-052 — DESIGN-DERIVED benchmark feasibility threshold.

Derives the minimum number of *usable* compounds a benchmark target must have
for the pre-registered D-050 low-data protocol to be executable and non-degenerate.

CRITICAL (D-052 contamination guard): this derivation uses ONLY the D-050
protocol parameters and conventional, pre-specified statistical constants. It
does NOT read, import, or reference any real candidate's compound count. The
comparison of the derived threshold against any real count happens OUTSIDE this
module, in the decision/report. Keeping the two apart is what makes "the
threshold was not reverse-engineered to fit the data" auditable. (A regression
test asserts this source file contains no real count or target id.)

What the threshold must cover (a benchmark's usable pool is scaffold-split into
a held-out test set plus a training pool that subsamples are drawn from):

  threshold = minimum training pool + minimum test set

  * minimum test set (n_test): the standard paired-comparison sample size for
    the pre-specified minimum detectable effect size (MDES, Cohen's dz) at the
    multiple-testing-adjusted alpha and the pre-specified power.
  * minimum training pool: the largest curve point among the minimum number of
    curve points, divided by the maximum per-repeat subsample fraction rho.
    rho < 1 is REQUIRED: with rho = 1 every one of the N_REPEATS subsamples at
    the largest curve point is the whole pool, i.e. identical, so the
    between-repeat (seed) variance the paired test relies on is exactly zero —
    a degenerate design. rho = 0.5 means each repeat is a random half.

All statistical inputs are pre-specified here from convention (power 0.80,
alpha 0.05, Cohen medium effect dz = 0.5), chosen before computing and NOT
adjusted to hit any target value.
"""
from __future__ import annotations

import argparse
import json
import math
import pathlib

from scipy.stats import norm

ROOT = pathlib.Path(__file__).resolve().parent.parent
REPORTS = ROOT / "reports"

# ---- D-050 protocol constants (fixed by the pre-registered protocol) --------
D050_GRID = (25, 50, 100, 200, 400)   # pre-specified learning-curve sizes
D050_N_REPEATS = 10                   # independent subsamples per curve point
D050_BH_ALPHA = 0.05                  # Benjamini-Hochberg level across the grid

# ---- pre-specified derivation constants (a priori, conventional) ------------
# These are fixed from statistical convention BEFORE computing, and are NOT
# tuned to any observed candidate count.
POWER = 0.80           # Cohen's conventional target power (1 - beta)
MDES_DZ = 0.5          # Cohen's conventional "medium" paired effect size
K_MIN_CURVE_POINTS = 3 # minimum points to define a trend (slope+curvature) and
                       # make the BH multiple-testing non-degenerate
MAX_SUBSAMPLE_FRACTION = 0.5  # rho: each repeat is at most this fraction of the
                              # training pool, so the 10 repeats genuinely differ


def bh_sizing_alpha(alpha: float, k: int) -> float:
    """Conservative per-test alpha for sizing under Benjamini-Hochberg across k
    comparisons. BH's most stringent threshold is alpha/k (the Bonferroni
    bound); sizing on alpha/k is conservative, so a design powered here is at
    least as powered under BH."""
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"alpha must be in (0,1), got {alpha!r}")
    if isinstance(k, bool) or not isinstance(k, int) or k < 1:
        raise ValueError(f"k must be an int >= 1, got {k!r}")
    return alpha / k


def paired_sample_size(dz: float, alpha_eff: float, power: float) -> int:
    """Minimum number of pairs for a two-sided paired test to detect a
    standardized effect `dz` at level `alpha_eff` with `power`, via the normal
    approximation n = ((z_{1-a/2} + z_{power}) / dz)^2, rounded up."""
    if not (dz > 0):
        raise ValueError(f"dz (MDES) must be > 0, got {dz!r}")
    if not (0.0 < alpha_eff < 1.0):
        raise ValueError(f"alpha_eff must be in (0,1), got {alpha_eff!r}")
    if not (0.0 < power < 1.0):
        raise ValueError(f"power must be in (0,1), got {power!r}")
    z_a = norm.ppf(1.0 - alpha_eff / 2.0)
    z_b = norm.ppf(power)
    return math.ceil(((z_a + z_b) / dz) ** 2)


def min_training_pool(n_max_curve_point: int, rho: float) -> int:
    """Minimum training-pool size so that N_REPEATS subsamples of the largest
    curve point are non-degenerate: each repeat uses at most fraction `rho` of
    the pool. rho must be < 1 (rho = 1 makes every repeat identical)."""
    if isinstance(n_max_curve_point, bool) or not isinstance(n_max_curve_point, int) or n_max_curve_point < 1:
        raise ValueError(f"n_max_curve_point must be an int >= 1, got {n_max_curve_point!r}")
    if not (0.0 < rho < 1.0):
        raise ValueError(f"rho must be in (0,1) (rho=1 is degenerate), got {rho!r}")
    return math.ceil(n_max_curve_point / rho)


def derive_threshold(*, grid: tuple[int, ...] = D050_GRID,
                     k_min: int = K_MIN_CURVE_POINTS,
                     n_repeats: int = D050_N_REPEATS,
                     bh_alpha: float = D050_BH_ALPHA,
                     power: float = POWER,
                     mdes_dz: float = MDES_DZ,
                     rho: float = MAX_SUBSAMPLE_FRACTION) -> dict:
    """Derive the minimum usable-compound threshold from protocol parameters only.

    Returns every intermediate so the arithmetic is fully auditable.
    """
    if isinstance(k_min, bool) or not isinstance(k_min, int) or not (1 <= k_min <= len(grid)):
        raise ValueError(f"k_min must be an int in [1, {len(grid)}], got {k_min!r}")
    if isinstance(n_repeats, bool) or not isinstance(n_repeats, int) or n_repeats < 2:
        raise ValueError(f"n_repeats must be an int >= 2, got {n_repeats!r}")
    curve_points = list(grid[:k_min])
    n_max = curve_points[-1]
    alpha_eff = bh_sizing_alpha(bh_alpha, k_min)
    n_test = paired_sample_size(mdes_dz, alpha_eff, power)
    n_pool = min_training_pool(n_max, rho)
    threshold = n_pool + n_test
    return {
        "rule": "D-052",
        "protocol": {
            "grid": list(grid), "n_repeats": n_repeats, "bh_alpha": bh_alpha,
        },
        "prespecified": {
            "power": power, "mdes_dz": mdes_dz, "k_min_curve_points": k_min,
            "max_subsample_fraction_rho": rho,
        },
        "curve_points_used": curve_points,
        "n_max_curve_point": n_max,
        "alpha_eff_for_sizing": alpha_eff,
        "n_test_min": n_test,
        "n_train_pool_min": n_pool,
        "threshold_min_usable_compounds": threshold,
        "note": ("Derived from D-050 protocol parameters + pre-specified "
                 "conventional statistics ONLY. No real candidate count is used "
                 "in this computation."),
    }


def sensitivity(**kw) -> dict:
    """Disclosure-only: how the threshold moves with each pre-specified input.
    Not used by the decision; published so the choice is transparent."""
    base = derive_threshold(**kw)
    out = {"dz": {}, "rho": {}, "k_min": {}}
    for dz in (0.3, 0.4, 0.5, 0.8):
        out["dz"][dz] = derive_threshold(**{**kw, "mdes_dz": dz})["threshold_min_usable_compounds"]
    for rho in (0.25, 0.5, 0.75):
        out["rho"][rho] = derive_threshold(**{**kw, "rho": rho})["threshold_min_usable_compounds"]
    for k in (3, 4, 5):
        out["k_min"][k] = derive_threshold(**{**kw, "k_min": k})["threshold_min_usable_compounds"]
    out["_base_threshold"] = base["threshold_min_usable_compounds"]
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description="Derive the D-052 design threshold (protocol-only).")
    ap.add_argument("--no-reports", action="store_true")
    args = ap.parse_args()
    decision = derive_threshold()
    decision["sensitivity_disclosure"] = sensitivity()
    print(json.dumps({k: v for k, v in decision.items() if k != "sensitivity_disclosure"}, indent=2))
    print("\nsensitivity (disclosure only):")
    print(json.dumps(decision["sensitivity_disclosure"], indent=2))
    if not args.no_reports:
        REPORTS.mkdir(parents=True, exist_ok=True)
        p = REPORTS / "d005_design_threshold.json"
        p.write_text(json.dumps(decision, indent=2))
        print(f"\nwrote {p.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
