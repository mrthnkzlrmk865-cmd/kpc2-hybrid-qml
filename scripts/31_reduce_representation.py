#!/usr/bin/env python3
"""
Phase 3 — fixed, data-independent representation reduction (D-067 application).

Resolves the D-037 encoder-size risk: instead of a TRAINABLE 2265 -> 4 encoder
(~9000 parameters that would dominate architecture F's 25 trainable head
parameters and collapse the low-data regime), reduce the 2265-dim features
(ECFP4 2048 + 217 RDKit descriptors) to **d = 4** with a **fixed Gaussian random
projection** that is **data-independent** (fit to no data, 0 trainable
parameters). d = 4 is dictated by architecture F (n = 4 qubits; AngleEmbedding
takes one feature per qubit), so the projection feeds the circuit with no
trainable layer in between. See reports/d067_representation_protocol.json.

This script ONLY:
  - generates and freezes the projection matrix R (deterministic from its seed),
  - writes it with a SHA-256 manifest,
  - reports diagnostic properties of the reduced representation (dimension,
    sparsity, an information-loss indicator).

It does NOT train any model, and it does NOT produce the per-subsample training
representation: the D-067(b) scaling/imputation pipeline is fit WITHIN each
training subsample in Phase 5. The information-loss diagnostic below uses a
GLOBAL standardization purely to characterize the projection; that global
standardization is explicitly NOT the training path and feeds no model.

Fetches nothing. Output (data/processed/):
    bace1_projection_2265to4.npz      the fixed projection R (float64, 2265x4)
    bace1_projection.manifest.json    provenance + SHA-256 + diagnostic summary
And reports/d067_representation_reduction.{json,md}.

Usage: python -I -B scripts/31_reduce_representation.py
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import math
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402

PROCESSED = ROOT / "data" / "processed"
REPORTS = ROOT / "reports"

# Frozen constants — MUST match reports/d067_representation_protocol.json.
N_IN = 2265
D_OUT = 4
PROJ_SEED = 20260118
DIAG_PAIR_SEED = 20260119   # for the diagnostic pairwise-distance sample only
DIAG_N_PAIRS = 50000


def _utcnow() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def make_projection(n_in: int = N_IN, d_out: int = D_OUT, seed: int = PROJ_SEED) -> np.ndarray:
    """Fixed Gaussian random projection R (n_in x d_out), iid N(0,1) scaled by
    1/sqrt(n_in) (Johnson-Lindenstrauss scaling). Deterministic: the same seed
    yields the same matrix. Data-independent: it never sees any compound."""
    rng = np.random.default_rng(seed)
    return rng.standard_normal((n_in, d_out)) / math.sqrt(n_in)


def apply_projection(X: np.ndarray, R: np.ndarray) -> np.ndarray:
    """Linear reduction X (n x n_in) -> (n x d_out)."""
    return np.asarray(X, dtype=np.float64) @ R


def diagnostic_standardize(ecfp_dense: np.ndarray, desc: np.ndarray) -> np.ndarray:
    """DIAGNOSTIC ONLY (not the training path): global median-impute + z-score the
    descriptor block, keep ECFP4 bits as 0/1, concatenate -> (n x 2265). Used
    only to characterize the projection; feeds no model. The real pipeline fits
    these statistics WITHIN each training subsample (D-067b, Phase 5)."""
    desc = np.asarray(desc, dtype=np.float64).copy()
    col_median = np.nanmedian(desc, axis=0)
    inds = np.where(np.isnan(desc))
    desc[inds] = np.take(col_median, inds[1])
    mean = desc.mean(axis=0)
    std = desc.std(axis=0)
    std[std == 0] = 1.0
    desc_z = (desc - mean) / std
    ecfp = np.asarray(ecfp_dense, dtype=np.float64)
    return np.hstack([ecfp, desc_z])


def pairwise_distance_preservation(X_hi: np.ndarray, X_lo: np.ndarray,
                                   n_pairs: int = DIAG_N_PAIRS,
                                   seed: int = DIAG_PAIR_SEED) -> dict:
    """Information-loss indicator for the projection: correlation between
    high-dim and reduced-dim Euclidean distances over a seeded random sample of
    compound pairs. Low correlation / high distortion = more information lost."""
    n = X_hi.shape[0]
    rng = np.random.default_rng(seed)
    i = rng.integers(0, n, size=n_pairs)
    j = rng.integers(0, n, size=n_pairs)
    keep = i != j
    i, j = i[keep], j[keep]
    d_hi = np.linalg.norm(X_hi[i] - X_hi[j], axis=1)
    d_lo = np.linalg.norm(X_lo[i] - X_lo[j], axis=1)
    # Pearson
    pear = float(np.corrcoef(d_hi, d_lo)[0, 1])
    # Spearman (rank Pearson)
    r_hi = np.argsort(np.argsort(d_hi))
    r_lo = np.argsort(np.argsort(d_lo))
    spear = float(np.corrcoef(r_hi, r_lo)[0, 1])
    nz = d_hi > 0
    mean_rel_distortion = float(np.mean(np.abs(d_lo[nz] - d_hi[nz]) / d_hi[nz]))
    return {"n_pairs_used": int(i.size), "pearson_distance_corr": pear,
            "spearman_distance_corr": spear, "mean_relative_distortion": mean_rel_distortion}


def _sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ecfp", default=str(PROCESSED / "bace1_features_ecfp4.npz"))
    ap.add_argument("--desc", default=str(PROCESSED / "bace1_features_descriptors.npy"))
    args = ap.parse_args()
    import scipy.sparse as sp

    R = make_projection()
    assert R.shape == (N_IN, D_OUT)

    PROCESSED.mkdir(parents=True, exist_ok=True)
    proj_path = PROCESSED / "bace1_projection_2265to4.npz"
    np.savez(proj_path, R=R)
    if proj_path.stat().st_size > 50 * 1024 * 1024:
        proj_path.unlink()
        raise SystemExit(f"D-057 STOP: {proj_path.name} > 50 MB; ask owner")

    # ---- diagnostic characterization (NOT the training path) ----
    ecfp = sp.load_npz(args.ecfp).toarray()
    desc = np.load(args.desc)
    assert ecfp.shape[1] + desc.shape[1] == N_IN, \
        f"feature dim {ecfp.shape[1]}+{desc.shape[1]} != {N_IN}"
    X_hi = diagnostic_standardize(ecfp, desc)
    X_lo = apply_projection(X_hi, R)
    assert X_lo.shape == (ecfp.shape[0], D_OUT)

    loss = pairwise_distance_preservation(X_hi, X_lo)
    exact_zeros = int((X_lo == 0).sum())
    diag = {
        "n_compounds": int(ecfp.shape[0]),
        "input_dim": N_IN,
        "output_dim": D_OUT,
        "reduced_sparsity_exact_zero_fraction": exact_zeros / X_lo.size,
        "reduced_col_means": [float(v) for v in X_lo.mean(axis=0)],
        "reduced_col_stds": [float(v) for v in X_lo.std(axis=0)],
        "information_loss_indicator": loss,
        "diagnostic_note": ("global standardization used here is DIAGNOSTIC ONLY and feeds no "
                            "model; the training pipeline (D-067b) fits imputation/scaling within "
                            "each training subsample. d=4 random projection to feed architecture F "
                            "(n=4) incurs large, pre-registered information loss shared by both arms."),
    }

    manifest = {
        "artifact": "BACE-1 fixed data-independent projection (D-067a)",
        "generated_utc": _utcnow(),
        "projection": {"file": proj_path.name, "shape": [N_IN, D_OUT], "dtype": "float64",
                       "method": "Gaussian random projection, iid N(0,1) / sqrt(2265)",
                       "seed": PROJ_SEED, "trainable_parameters": 0, "data_independent": True,
                       "sha256": _sha256_file(proj_path)},
        "diagnostic": diag,
        "frozen_decision": "reports/d067_representation_protocol.json",
        "no_model_trained": True,
    }
    (PROCESSED / "bace1_projection.manifest.json").write_text(json.dumps(manifest, indent=2))

    REPORTS.mkdir(parents=True, exist_ok=True)
    (REPORTS / "d067_representation_reduction.json").write_text(json.dumps(manifest, indent=2))
    md = [
        "# D-067 — fixed representation reduction (diagnostic report)",
        "",
        "_Generated by `scripts/31_reduce_representation.py`. No model trained._",
        "",
        f"- Input dim: **{N_IN}** (ECFP4 2048 + 217 descriptors)",
        f"- Output dim **d = {D_OUT}** (= n=4 qubits of architecture F; AngleEmbedding is 1 feature/qubit)",
        f"- Method: fixed Gaussian random projection, iid N(0,1)/√{N_IN}, seed **{PROJ_SEED}**, "
        f"**0 trainable parameters**, data-independent",
        f"- Projection SHA-256: `{manifest['projection']['sha256'][:16]}…`",
        "",
        "## Reduced-representation properties (diagnostic; global standardization, NOT the training path)",
        f"- Compounds: {diag['n_compounds']}",
        f"- Exact-zero fraction after projection: {diag['reduced_sparsity_exact_zero_fraction']:.3g} "
        f"(a dense Gaussian projection yields ~0 exact zeros)",
        f"- Per-dim means: {[round(v,4) for v in diag['reduced_col_means']]}",
        f"- Per-dim stds: {[round(v,4) for v in diag['reduced_col_stds']]}",
        "",
        "## Information-loss indicator (pairwise Euclidean distance preservation)",
        f"- Pairs sampled (seed {DIAG_PAIR_SEED}): {loss['n_pairs_used']}",
        f"- Pearson(distance_hi, distance_lo): **{loss['pearson_distance_corr']:.4f}**",
        f"- Spearman(distance_hi, distance_lo): **{loss['spearman_distance_corr']:.4f}**",
        f"- Mean relative distortion |d_lo−d_hi|/d_hi: **{loss['mean_relative_distortion']:.4f}**",
        "",
        "Reducing 2265 → 4 with a data-independent projection loses a large amount of "
        "pairwise-distance structure (expected for d=4). This is a pre-registered limitation "
        "(D-067a); the loss is identical for both the quantum and the classical arm, which "
        "receive the same reduced representation, so the comparison stays fair.",
    ]
    (REPORTS / "d067_representation_reduction.md").write_text("\n".join(md) + "\n")

    print(f"projection R: {R.shape} seed={PROJ_SEED} -> {proj_path.name} "
          f"({proj_path.stat().st_size/1024:.1f} KB), 0 trainable params")
    print(f"diagnostic reduced dim: {D_OUT}; exact-zero frac "
          f"{diag['reduced_sparsity_exact_zero_fraction']:.3g}")
    print(f"info-loss: Pearson {loss['pearson_distance_corr']:.4f}, "
          f"Spearman {loss['spearman_distance_corr']:.4f}, "
          f"mean rel distortion {loss['mean_relative_distortion']:.4f}")
    print("wrote manifest + reports/d067_representation_reduction.{json,md}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
