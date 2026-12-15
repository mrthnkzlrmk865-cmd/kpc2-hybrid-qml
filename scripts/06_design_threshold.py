#!/usr/bin/env python3
"""
D-054 — DESIGN-DERIVED benchmark feasibility threshold (CORRECTED).

Supersedes the D-052 derivation (the earlier version of this script), which had
a methodological bug: it set the test-set *compound* count equal to the number
of *paired observations* returned by the paired-power formula, and it accepted
`n_repeats` but never used it. D-054 separates three distinct quantities:

  (a) REQUIRED REPEATS R  — the number of paired observations (seeds/repeats)
      the D-050 per-curve-point paired test needs to detect the pre-specified
      effect. This is a COMPUTE cost, not a data cost, and is NOT part of the
      threshold. (This is what the paired-power formula actually yields.)

  (b) MINIMUM TEST-SET SIZE n_test — derived from a PRECISION criterion on the
      test metric (a target confidence-interval half-width), NOT from the
      paired-pair formula.

  (c) MINIMUM TRAINING POOL n_pool = ceil(n_max_curve_point / rho) — unchanged.

      threshold = n_pool + n_test        (R is reported separately)

CRITICAL (D-054 contamination guard): this derivation uses ONLY the D-050
protocol parameters and conventional, pre-specified statistical constants. It
does NOT read, import, or reference any real candidate's compound count. The
comparison of the derived threshold against any real count happens OUTSIDE this
module, in the decision/report. A regression test asserts this source contains
no real count or target id.

The pre-specified statistical inputs (power 0.80, Cohen medium dz = 0.5,
k_min = 3 curve points, rho = 0.5, BH alpha = 0.05) are the SAME values fixed
in D-049/D-050/D-052; they are NOT changed here. Only the (buggy) arithmetic is
corrected. The test-set precision criterion is newly pre-specified by D-054 and
justified in its decision entry.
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
D050_GRID = (25, 50, 100, 200, 400)
D050_N_REPEATS = 10                   # the number D-050 currently specifies
D050_BH_ALPHA = 0.05

# ---- pre-specified derivation constants (a priori; UNCHANGED from D-052) -----
POWER = 0.80
MDES_DZ = 0.5
K_MIN_CURVE_POINTS = 3
MAX_SUBSAMPLE_FRACTION = 0.5          # rho

# ---- test-set precision criterion (newly pre-specified by D-054) ------------
# A benchmark's test metric (normalized to [0,1], e.g. R^2 or a normalized
# error) must be estimated to within a target 95% CI half-width. Worst-case
# per-compound variance of a [0,1] quantity is 0.25 (Bernoulli bound), used so
# the requirement is conservative and distribution-free.
TEST_CI_HALFWIDTH = 0.10
TEST_METRIC_MAX_VARIANCE = 0.25
TEST_CI_CONFIDENCE = 0.95


def bh_sizing_alpha(alpha: float, k: int) -> float:
    """Conservative per-test alpha for sizing under Benjamini-Hochberg across k
    comparisons (the Bonferroni bound alpha/k)."""
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"alpha must be in (0,1), got {alpha!r}")
    if isinstance(k, bool) or not isinstance(k, int) or k < 1:
        raise ValueError(f"k must be an int >= 1, got {k!r}")
    return alpha / k


def required_pairs(dz: float, alpha_eff: float, power: float) -> int:
    """(a) Minimum number of PAIRS (paired observations = D-050 repeats) for a
    two-sided paired test to detect standardized effect `dz` at `alpha_eff`
    with `power`: n = ceil(((z_{1-a/2} + z_power)/dz)^2). This is a count of
    repeats, NOT a count of test compounds."""
    if not (dz > 0):
        raise ValueError(f"dz (MDES) must be > 0, got {dz!r}")
    if not (0.0 < alpha_eff < 1.0):
        raise ValueError(f"alpha_eff must be in (0,1), got {alpha_eff!r}")
    if not (0.0 < power < 1.0):
        raise ValueError(f"power must be in (0,1), got {power!r}")
    z_a = norm.ppf(1.0 - alpha_eff / 2.0)
    z_b = norm.ppf(power)
    return math.ceil(((z_a + z_b) / dz) ** 2)


def detectable_effect(n_pairs: int, alpha_eff: float, power: float) -> float:
    """Inverse of `required_pairs`: the smallest standardized effect dz a paired
    test with `n_pairs` pairs can detect at `alpha_eff`/`power`,
    dz = (z_{1-a/2} + z_power)/sqrt(n_pairs). Used to expose the D-050
    10-repeat design flaw (D-055)."""
    if isinstance(n_pairs, bool) or not isinstance(n_pairs, int) or n_pairs < 2:
        raise ValueError(f"n_pairs must be an int >= 2, got {n_pairs!r}")
    if not (0.0 < alpha_eff < 1.0):
        raise ValueError(f"alpha_eff must be in (0,1), got {alpha_eff!r}")
    if not (0.0 < power < 1.0):
        raise ValueError(f"power must be in (0,1), got {power!r}")
    z_a = norm.ppf(1.0 - alpha_eff / 2.0)
    z_b = norm.ppf(power)
    return (z_a + z_b) / math.sqrt(n_pairs)


def test_set_size_for_precision(ci_halfwidth: float, max_variance: float,
                                confidence: float) -> int:
    """(b) Minimum test-set size so a two-sided CI at `confidence` on the test
    metric has half-width <= `ci_halfwidth`, using worst-case per-compound
    `max_variance`: n = ceil(z^2 * max_variance / ci_halfwidth^2). Derived from
    a PRECISION criterion, NOT from the paired-pair formula."""
    if not (ci_halfwidth > 0):
        raise ValueError(f"ci_halfwidth must be > 0, got {ci_halfwidth!r}")
    if not (max_variance > 0):
        raise ValueError(f"max_variance must be > 0, got {max_variance!r}")
    if not (0.0 < confidence < 1.0):
        raise ValueError(f"confidence must be in (0,1), got {confidence!r}")
    z = norm.ppf(1.0 - (1.0 - confidence) / 2.0)
    return math.ceil((z ** 2) * max_variance / (ci_halfwidth ** 2))


def min_training_pool(n_max_curve_point: int, rho: float) -> int:
    """(c) Minimum training-pool size so N_REPEATS subsamples of the largest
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
                     rho: float = MAX_SUBSAMPLE_FRACTION,
                     ci_halfwidth: float = TEST_CI_HALFWIDTH,
                     max_variance: float = TEST_METRIC_MAX_VARIANCE,
                     ci_confidence: float = TEST_CI_CONFIDENCE) -> dict:
    """Corrected D-054 derivation. Returns every intermediate so the arithmetic
    is auditable. `threshold = n_pool + n_test`; the required-repeats count R is
    reported separately and is NOT added to the threshold."""
    if isinstance(k_min, bool) or not isinstance(k_min, int) or not (1 <= k_min <= len(grid)):
        raise ValueError(f"k_min must be an int in [1, {len(grid)}], got {k_min!r}")
    if isinstance(n_repeats, bool) or not isinstance(n_repeats, int) or n_repeats < 2:
        raise ValueError(f"n_repeats must be an int >= 2, got {n_repeats!r}")
    curve_points = list(grid[:k_min])
    n_max = curve_points[-1]
    alpha_eff = bh_sizing_alpha(bh_alpha, k_min)

    # (a) required repeats (compute cost, separate from threshold)
    r_required = required_pairs(mdes_dz, alpha_eff, power)
    # what D-050's current n_repeats can actually detect (D-055)
    dz_detectable_at_n_repeats = detectable_effect(n_repeats, alpha_eff, power)
    # (b) test set from precision criterion (data cost)
    n_test = test_set_size_for_precision(ci_halfwidth, max_variance, ci_confidence)
    # (c) training pool (data cost)
    n_pool = min_training_pool(n_max, rho)

    threshold = n_pool + n_test
    return {
        "rule": "D-054",
        "supersedes": "D-052",
        "protocol": {"grid": list(grid), "n_repeats": n_repeats,
                     "bh_alpha": bh_alpha},
        "prespecified": {"power": power, "mdes_dz": mdes_dz,
                         "k_min_curve_points": k_min,
                         "max_subsample_fraction_rho": rho,
                         "test_ci_halfwidth": ci_halfwidth,
                         "test_metric_max_variance": max_variance,
                         "test_ci_confidence": ci_confidence},
        "curve_points_used": curve_points,
        "n_max_curve_point": n_max,
        "alpha_eff_for_sizing": alpha_eff,
        # (a) compute cost — NOT in the threshold
        "required_repeats": r_required,
        "n_repeats_specified_by_D050": n_repeats,
        "repeats_sufficient": n_repeats >= r_required,
        "dz_detectable_at_D050_n_repeats": dz_detectable_at_n_repeats,
        # (b), (c) data costs
        "n_test_min": n_test,
        "n_train_pool_min": n_pool,
        # threshold = (c) + (b); (a) excluded
        "threshold_min_usable_compounds": threshold,
        "threshold_components": {"n_train_pool_min": n_pool, "n_test_min": n_test},
        "note": ("threshold = training pool + test set; required repeats R is a "
                 "compute cost reported separately and excluded from the "
                 "threshold. Derived from D-050 protocol parameters + "
                 "pre-specified conventional statistics ONLY; no real candidate "
                 "count is used in this computation."),
    }


def sensitivity(**kw) -> dict:
    """Disclosure-only: how the THRESHOLD and R move with the inputs.
    Not used by the decision; published for transparency."""
    base = derive_threshold(**kw)
    out = {"threshold_by_rho": {}, "threshold_by_k_min": {},
           "threshold_by_ci_halfwidth": {}, "R_by_dz": {},
           "_base_threshold": base["threshold_min_usable_compounds"],
           "_base_required_repeats": base["required_repeats"]}
    for rho in (0.25, 0.5, 0.75):
        out["threshold_by_rho"][rho] = derive_threshold(**{**kw, "rho": rho})["threshold_min_usable_compounds"]
    for k in (3, 4, 5):
        out["threshold_by_k_min"][k] = derive_threshold(**{**kw, "k_min": k})["threshold_min_usable_compounds"]
    for m in (0.05, 0.10, 0.15):
        out["threshold_by_ci_halfwidth"][m] = derive_threshold(**{**kw, "ci_halfwidth": m})["threshold_min_usable_compounds"]
    for dz in (0.3, 0.5, 0.8):
        out["R_by_dz"][dz] = derive_threshold(**{**kw, "mdes_dz": dz})["required_repeats"]
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description="Derive the D-054 corrected design threshold (protocol-only).")
    ap.add_argument("--no-reports", action="store_true")
    args = ap.parse_args()
    decision = derive_threshold()
    decision["sensitivity_disclosure"] = sensitivity()
    print(json.dumps({k: v for k, v in decision.items() if k != "sensitivity_disclosure"}, indent=2))
    print("\nsensitivity (disclosure only):")
    print(json.dumps(decision["sensitivity_disclosure"], indent=2))
    if not args.no_reports:
        REPORTS.mkdir(parents=True, exist_ok=True)
        p = REPORTS / "d054_design_threshold_corrected.json"
        p.write_text(json.dumps(decision, indent=2))
        print(f"\nwrote {p.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
