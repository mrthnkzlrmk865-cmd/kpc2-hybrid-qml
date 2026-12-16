#!/usr/bin/env python3
"""
Phase 3 — molecular representation for the BACE-1 dataset.

Per PROJECT_PLAN Phase 3: ECFP4 (Morgan, radius 2, 2048 bits) concatenated with
the full RDKit physicochemical descriptor set. The descriptor count D is
**computed and reported, not assumed to be 200**. Invalid/missing descriptor
values are kept as NaN and counted; **no scaling or imputation is done here** —
those are fitted on training data only, inside each fold (Phase 5), to avoid
leakage. D-037 (encoder-size risk) remains OPEN; the measured D feeds that
later choice.

Deterministic: Morgan fingerprints and RDKit descriptors are a pure function of
the standardized SMILES; no randomness. Row i of every output aligns with row i
of data/processed/bace1_dataset.csv (same std_smiles order).

Fetches nothing. Output (data/processed/):
    bace1_features_ecfp4.npz          (scipy CSR sparse uint8, 8066 x 2048)
    bace1_features_descriptors.npy    (float32, 8066 x D)
    bace1_features.manifest.json      (dims, descriptor names, NaN counts,
                                       SHA-256 of each file + row-order hash)

Usage: python -I -B scripts/30_featurize.py [--dataset <csv>]
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

PROCESSED = ROOT / "data" / "processed"

ECFP4_RADIUS = 2
ECFP4_NBITS = 2048


def _utcnow() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def descriptor_functions():
    """The full RDKit descriptor list as (name, fn) pairs, in RDKit's order.
    D is len(this); it is reported, never hard-coded."""
    from rdkit.Chem import Descriptors
    return list(Descriptors._descList)


def ecfp4_row(smiles: str) -> np.ndarray:
    """Binary ECFP4 (Morgan r2, 2048-bit) as a uint8 vector; zeros if unparsable."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    arr = np.zeros(ECFP4_NBITS, dtype=np.uint8)
    m = Chem.MolFromSmiles(str(smiles))
    if m is None:
        return arr
    bv = AllChem.GetMorganFingerprintAsBitVect(m, ECFP4_RADIUS, nBits=ECFP4_NBITS)
    for b in bv.GetOnBits():
        arr[b] = 1
    return arr


def descriptor_row(smiles: str, desc_fns) -> np.ndarray:
    """RDKit descriptor vector (float32); NaN for a descriptor that errors or is
    non-finite. Unparsable molecule -> all NaN.

    "Non-finite" is judged in the stored dtype (float32): a value that is
    finite in float64 but overflows the float32 range (e.g. RDKit's Ipc
    information-content index, which can grow super-exponentially) becomes +/-inf
    on the cast and is mapped to NaN here, so the stored array never carries inf.
    That keeps the array honest (uncounted inf would otherwise survive the
    manifest's NaN tally and break fold-local standardization in Phase 5) while
    treating a value not representable in float32 as missing, like any other
    non-finite descriptor. No scaling/imputation is done here (Phase 5, per-fold)."""
    from rdkit import Chem
    m = Chem.MolFromSmiles(str(smiles))
    out = np.full(len(desc_fns), np.nan, dtype=np.float64)
    if m is None:
        return out.astype(np.float32)
    for i, (_name, fn) in enumerate(desc_fns):
        try:
            v = fn(m)
            out[i] = float(v) if np.isfinite(v) else np.nan
        except Exception:
            out[i] = np.nan
    row = out.astype(np.float32)
    # Map float64-finite values that overflowed float32 (-> +/-inf) to NaN.
    row[~np.isfinite(row)] = np.float32(np.nan)
    return row


def featurize(smiles_list, desc_fns):
    """Pure: returns (ecfp uint8 ndarray [n,2048], desc float32 ndarray [n,D])."""
    ecfp = np.vstack([ecfp4_row(s) for s in smiles_list]) if len(smiles_list) else \
        np.zeros((0, ECFP4_NBITS), dtype=np.uint8)
    desc = np.vstack([descriptor_row(s, desc_fns) for s in smiles_list]) if len(smiles_list) else \
        np.zeros((0, len(desc_fns)), dtype=np.float32)
    return ecfp, desc


def _sha256(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default=str(PROCESSED / "bace1_dataset.csv"))
    args = ap.parse_args()
    import scipy.sparse as sp

    ds = pd.read_csv(args.dataset)
    smiles = ds["std_smiles"].astype(str).tolist()
    desc_fns = descriptor_functions()
    desc_names = [n for n, _ in desc_fns]
    D = len(desc_fns)

    ecfp, desc = featurize(smiles, desc_fns)
    assert ecfp.shape == (len(ds), ECFP4_NBITS)
    assert desc.shape == (len(ds), D)

    PROCESSED.mkdir(parents=True, exist_ok=True)
    ecfp_path = PROCESSED / "bace1_features_ecfp4.npz"
    desc_path = PROCESSED / "bace1_features_descriptors.npy"
    sp.save_npz(ecfp_path, sp.csr_matrix(ecfp))
    np.save(desc_path, desc)

    for p in (ecfp_path, desc_path):
        if p.stat().st_size > 50 * 1024 * 1024:
            raise SystemExit(f"D-057 STOP: {p.name} {p.stat().st_size/1048576:.1f} MB > 50 MB; ask owner")

    nan_per_desc = np.isnan(desc).sum(axis=0)
    row_order_hash = hashlib.sha256("\n".join(smiles).encode()).hexdigest()
    manifest = {
        "artifact": "BACE-1 Phase-3 features",
        "n_compounds": int(len(ds)),
        "ecfp4": {"radius": ECFP4_RADIUS, "n_bits": ECFP4_NBITS, "dtype": "uint8",
                  "format": "scipy CSR .npz", "file": ecfp_path.name,
                  "mean_bits_set": float(ecfp.sum(axis=1).mean()) if len(ds) else 0.0},
        "descriptors": {"count_D": int(D), "dtype": "float32", "file": desc_path.name,
                        "names": desc_names,
                        "n_descriptors_with_any_nan": int((nan_per_desc > 0).sum()),
                        "total_nan_cells": int(nan_per_desc.sum()),
                        "nan_policy": ("NaN = descriptor errored, was non-finite in float64, or was "
                                       "finite in float64 but overflowed float32 (mapped to NaN, e.g. Ipc). "
                                       "Stored array carries no inf. No imputation here (Phase 5, per-fold)."),
                        "n_inf_cells_in_stored_array": int(np.isinf(desc).sum())},
        "total_feature_dim": int(ECFP4_NBITS + D),
        "scaling_imputation": "NONE here; fitted on training data only inside each fold (Phase 5), no leakage.",
        "D037_note": "Encoder size is OPEN (D-037); the measured D feeds that later choice. No encoder selected.",
        "row_alignment": "row i aligns with row i of bace1_dataset.csv",
        "row_order_sha256": row_order_hash,
        "sha256": {ecfp_path.name: _sha256(ecfp_path), desc_path.name: _sha256(desc_path)},
        "provenance": {"generated_utc": _utcnow(), "dataset": pathlib.Path(args.dataset).name,
                       "rdkit": __import__("rdkit").__version__},
    }
    mpath = PROCESSED / "bace1_features.manifest.json"
    mpath.write_text(json.dumps(manifest, indent=2))

    print(f"ECFP4: {ecfp.shape} -> {ecfp_path.name} ({ecfp_path.stat().st_size/1048576:.2f} MB)")
    print(f"descriptors: D={D} -> {desc_path.name} ({desc_path.stat().st_size/1048576:.2f} MB)")
    print(f"total feature dim: {ECFP4_NBITS + D}")
    print(f"descriptors with any NaN: {manifest['descriptors']['n_descriptors_with_any_nan']} "
          f"(total NaN cells {manifest['descriptors']['total_nan_cells']})")
    print(f"wrote {mpath.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
