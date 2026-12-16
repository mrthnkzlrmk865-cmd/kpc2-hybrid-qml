#!/usr/bin/env python3
"""Synthetic, offline, deterministic test for scripts/31_reduce_representation.py.
No network, no files, no model. Exercises the pure helpers.

Run: python -I -B scripts/test_reduce_representation.py
"""
from __future__ import annotations
import importlib.util
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import numpy as np  # noqa: E402

spec = importlib.util.spec_from_file_location("reduce31", str(ROOT / "scripts" / "31_reduce_representation.py"))
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

results = []
def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" — {detail}" if detail and not ok else ""))

# ---- make_projection: shape, dtype, determinism, data-independence ----
R = mod.make_projection()
check("projection shape (2265,4)", R.shape == (2265, 4), str(R.shape))
check("projection dtype float64", R.dtype == np.float64)
R2 = mod.make_projection()
check("same seed -> identical matrix", np.array_equal(R, R2))
R_other = mod.make_projection(seed=999)
check("different seed -> different matrix", not np.array_equal(R, R_other))
# JL scaling: 1/sqrt(2265) so per-entry std ~ 1/sqrt(2265)
exp_std = 1.0 / np.sqrt(2265)
check("entries scaled ~1/sqrt(2265)", abs(R.std() - exp_std) < 0.1 * exp_std, f"{R.std():.5f} vs {exp_std:.5f}")

# small projection determinism on a tiny shape
Rs = mod.make_projection(n_in=10, d_out=3, seed=7)
Rs2 = mod.make_projection(n_in=10, d_out=3, seed=7)
check("small projection deterministic", np.array_equal(Rs, Rs2) and Rs.shape == (10, 3))

# ---- apply_projection: linear, correct shape, matches X@R ----
rng = np.random.default_rng(0)
X = rng.standard_normal((5, 10))
Y = mod.apply_projection(X, Rs)
check("apply_projection shape", Y.shape == (5, 3))
check("apply_projection == X@R", np.allclose(Y, X @ Rs))
check("apply_projection linear (2x)", np.allclose(mod.apply_projection(2 * X, Rs), 2 * Y))

# ---- diagnostic_standardize: NaN imputation + z-score, bits passthrough ----
ecfp = np.array([[0, 1, 1], [1, 0, 1], [0, 0, 0], [1, 1, 1]], dtype=float)
desc = np.array([[1.0, 10.0], [2.0, np.nan], [3.0, 30.0], [4.0, 40.0]])
Xhi = mod.diagnostic_standardize(ecfp, desc)
check("standardize output shape", Xhi.shape == (4, 5))
check("ecfp bits preserved (0/1)", np.array_equal(Xhi[:, :3], ecfp))
check("no NaN after impute", not np.isnan(Xhi).any())
# imputed cell (row1,col1) should equal the median of [10,30,40] = 30 -> then z-scored
# so after standardization the imputed value equals the standardized 30.
desc_col = np.array([10.0, 30.0, 30.0, 40.0])  # nan replaced by median(10,30,40)=30
mean, std = desc_col.mean(), desc_col.std()
check("NaN imputed with column median then z-scored",
      abs(Xhi[1, 4] - (30.0 - mean) / std) < 1e-9, str(Xhi[1, 4]))
check("descriptor columns standardized (~0 mean)", abs(Xhi[:, 3].mean()) < 1e-9)

# ---- pairwise_distance_preservation: deterministic, correlations in [-1,1] ----
Xh = rng.standard_normal((50, 10))
Rp = mod.make_projection(n_in=10, d_out=4, seed=3)
Xl = mod.apply_projection(Xh, Rp)
loss1 = mod.pairwise_distance_preservation(Xh, Xl, n_pairs=500, seed=42)
loss2 = mod.pairwise_distance_preservation(Xh, Xl, n_pairs=500, seed=42)
check("distance-preservation deterministic", loss1 == loss2)
check("pearson in [-1,1]", -1.0 <= loss1["pearson_distance_corr"] <= 1.0)
check("spearman in [-1,1]", -1.0 <= loss1["spearman_distance_corr"] <= 1.0)
check("mean relative distortion >= 0", loss1["mean_relative_distortion"] >= 0.0)
# a full-rank projection to equal dim preserves distances exactly (identity-like check)
Rfull = np.eye(10)[:, :10]
Xl_id = mod.apply_projection(Xh, Rfull)
loss_id = mod.pairwise_distance_preservation(Xh, Xl_id, n_pairs=500, seed=42)
check("identity projection -> ~perfect distance corr",
      loss_id["pearson_distance_corr"] > 0.999, str(loss_id["pearson_distance_corr"]))

n_pass = sum(results)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
