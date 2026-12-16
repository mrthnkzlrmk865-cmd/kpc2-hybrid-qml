#!/usr/bin/env python3
"""
Phase 2 — build the modelling dataset for the BACE-1 benchmark (CHEMBL4822).

Reuses the frozen, tested preprocessing contracts UNCHANGED
    src/preprocess/raw_loader.load_raw_records
    src/preprocess/filters.basic_activity_filters
    src/preprocess/standardize.standardize_frame / aggregate_duplicates
exactly as scripts/03 and 07 do, to turn the already-committed raw BACE-1
activity+assay files into one row per unique usable compound (D-009 median
aggregation; D-059 keep_median — the 583 D-009-flagged compounds are KEPT).

It fetches nothing. Flagged and cross-assay-disagreeing compounds stay in the
primary set but are marked in dedicated boolean columns so the D-059 and D-061
sensitivity analyses are reproducible without recomputation.

Output: data/processed/bace1_dataset.csv  +  a provenance/SHA-256 manifest
(data/processed/bace1_dataset.manifest.json).

Usage:  python -I -B scripts/20_build_dataset.py [--activity <json>] [--assays <json>]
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

import pandas as pd  # noqa: E402

from src.preprocess.raw_loader import load_raw_records  # noqa: E402
from src.preprocess.filters import FilterLog, basic_activity_filters  # noqa: E402
from src.preprocess.standardize import standardize_frame, aggregate_duplicates  # noqa: E402

RAW_ACT = ROOT / "data" / "raw" / "activities"
RAW_ASSAY = ROOT / "data" / "raw" / "assays"
PROCESSED = ROOT / "data" / "processed"

ENDPOINT = "IC50"
VALUE_COL = f"p{ENDPOINT}"           # pIC50
CONFIDENCE_FIELD = "confidence_score"
MIN_CONFIDENCE = 8
MAX_SPREAD_LOG = 1.0                 # D-009
CROSS_ASSAY_LOG = 1.0                # D-061


def _utcnow() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def build_frames(activity_path: pathlib.Path, assay_path: pathlib.Path):
    """Frozen-helper pipeline (as in 03/07); returns (std_ok, agg)."""
    raw = load_raw_records(activity_path)
    df = raw.copy()
    if assay_path is not None and assay_path.exists():
        assays = load_raw_records(assay_path)
        if {"assay_chembl_id", CONFIDENCE_FIELD}.issubset(assays.columns):
            conf = dict(zip(assays["assay_chembl_id"], assays[CONFIDENCE_FIELD]))
            df[CONFIDENCE_FIELD] = [conf.get(a, pd.NA) for a in df["assay_chembl_id"]]
    log = FilterLog()
    cf = CONFIDENCE_FIELD if CONFIDENCE_FIELD in df.columns else None
    filtered = basic_activity_filters(df, log, endpoint=ENDPOINT,
                                      confidence_field=cf, min_confidence=MIN_CONFIDENCE)
    std = standardize_frame(filtered, smiles_col="canonical_smiles")
    std_ok = std[std["std_ok"].astype(bool)].copy()
    agg, _flagged = aggregate_duplicates(
        std_ok, value_col=VALUE_COL, key_col="std_smiles",
        assay_col="assay_chembl_id", doc_col="document_chembl_id",
        endpoint_col="standard_type", max_spread_log=MAX_SPREAD_LOG)
    return std_ok, agg


def cross_assay_disagreement(std_ok: pd.DataFrame, value_col: str,
                             threshold_log: float = CROSS_ASSAY_LOG) -> pd.Series:
    """D-061 marker: per compound (std_smiles), the range of per-assay median
    `value_col` across the compound's distinct assays; True iff measured in
    >= 2 assays AND that range > threshold_log. Indexed by std_smiles."""
    per_ca = (std_ok.groupby(["std_smiles", "assay_chembl_id"])[value_col]
              .median().reset_index())
    rng = per_ca.groupby("std_smiles")[value_col].agg(lambda v: float(v.max() - v.min()))
    n_assays = per_ca.groupby("std_smiles")["assay_chembl_id"].nunique()
    flag = (n_assays >= 2) & (rng > threshold_log)
    return flag.reindex(index=rng.index).fillna(False)


def year_range(std_ok: pd.DataFrame) -> pd.DataFrame:
    """Per compound min/max document_year (NaN-safe). Indexed by std_smiles."""
    if "document_year" not in std_ok.columns:
        return pd.DataFrame(columns=["year_min", "year_max"])
    yr = pd.to_numeric(std_ok["document_year"], errors="coerce")
    g = std_ok.assign(_yr=yr).dropna(subset=["_yr"]).groupby("std_smiles")["_yr"]
    return pd.DataFrame({"year_min": g.min().astype("Int64"),
                         "year_max": g.max().astype("Int64")})


def assemble_processed(agg: pd.DataFrame, std_ok: pd.DataFrame, value_col: str) -> pd.DataFrame:
    """Pure assembly: one row per usable compound with the flags. Testable."""
    spread_col = f"{value_col}_spread"
    out = pd.DataFrame({
        "std_smiles": agg["std_smiles"].astype(str),
        "canonical_smiles": agg.get("canonical_smiles"),
        "molecule_chembl_id": agg.get("molecule_chembl_id"),
        "scaffold": agg.get("scaffold"),
        "pIC50": agg[value_col].astype(float),
        "pIC50_mean": agg[f"{value_col}_mean"].astype(float),
        "pIC50_min": agg[f"{value_col}_min"].astype(float),
        "pIC50_max": agg[f"{value_col}_max"].astype(float),
        "pIC50_spread": agg[spread_col].astype(float),
        "n_records": agg["n_records"].astype(int),
        "n_assays": agg["n_assays"].astype(int) if "n_assays" in agg.columns else 0,
        "assay_ids": agg.get("assay_ids"),
        "n_documents": agg["n_documents"].astype(int) if "n_documents" in agg.columns else 0,
    })
    # D-009 / D-059 marker: high within-compound replicate spread (kept in primary).
    out["flag_high_spread"] = (out["n_records"] > 1) & (out["pIC50_spread"] > MAX_SPREAD_LOG)
    # D-061 marker: cross-assay disagreement > 1 log (kept in primary).
    ca = cross_assay_disagreement(std_ok, value_col)
    out["cross_assay_disagree_gt1log"] = out["std_smiles"].map(ca).fillna(False).astype(bool)
    # time range (R8 / provenance)
    yr = year_range(std_ok)
    out = out.merge(yr, how="left", left_on="std_smiles", right_index=True)
    return out.reset_index(drop=True)


def _sha256(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _read_release(raw_path: pathlib.Path):
    sc = raw_path.with_suffix(".provenance.json")
    if sc.exists():
        try:
            return json.loads(sc.read_text()).get("chembl_release")
        except Exception:
            return None
    return None


def _latest(directory: pathlib.Path, hint: str) -> pathlib.Path:
    cands = [c for c in sorted(directory.glob(f"BENCH_BACE1_{hint}*.json"))
             if not c.name.endswith(".provenance.json")]
    if not cands:
        raise SystemExit(f"no BENCH_BACE1_{hint} file in {directory}")
    return cands[-1]


def main() -> int:
    ap = argparse.ArgumentParser(description="Phase 2 BACE-1 dataset build.")
    ap.add_argument("--activity", default=None)
    ap.add_argument("--assays", default=None)
    args = ap.parse_args()

    act = pathlib.Path(args.activity) if args.activity else _latest(RAW_ACT, "IC50")
    asy = pathlib.Path(args.assays) if args.assays else _latest(RAW_ASSAY, "assays")

    std_ok, agg = build_frames(act, asy)
    ds = assemble_processed(agg, std_ok, VALUE_COL)

    # D-057 size guard (before writing to committed tree).
    PROCESSED.mkdir(parents=True, exist_ok=True)
    out_csv = PROCESSED / "bace1_dataset.csv"
    ds.to_csv(out_csv, index=False)
    size = out_csv.stat().st_size
    if size > 50 * 1024 * 1024:
        out_csv.unlink()
        raise SystemExit(f"D-057 STOP: dataset {size/1048576:.1f} MB > 50 MB; ask owner")

    manifest = {
        "artifact": "bace1_dataset.csv",
        "decision_context": "Phase 2 dataset build (D-009 median agg; D-059 keep_median)",
        "target": "CHEMBL4822 (human BACE-1)",
        "n_compounds": int(len(ds)),
        "n_flag_high_spread": int(ds["flag_high_spread"].sum()),
        "n_cross_assay_disagree_gt1log": int(ds["cross_assay_disagree_gt1log"].sum()),
        "columns": list(ds.columns),
        "sha256": {out_csv.name: _sha256(out_csv)},
        "provenance": {
            "generated_utc": _utcnow(),
            "activity_file": act.name,
            "assay_file": asy.name,
            "chembl_release": _read_release(act),
            "frozen_helpers": "src/preprocess/{raw_loader,filters,standardize} (unchanged)",
            "endpoint": ENDPOINT, "min_confidence": MIN_CONFIDENCE,
            "max_spread_log": MAX_SPREAD_LOG, "cross_assay_log": CROSS_ASSAY_LOG,
        },
    }
    mpath = PROCESSED / "bace1_dataset.manifest.json"
    mpath.write_text(json.dumps(manifest, indent=2))

    print(f"wrote {out_csv.relative_to(ROOT)} ({size/1048576:.2f} MB, {len(ds)} rows)")
    print(f"wrote {mpath.relative_to(ROOT)}")
    print(f"  flag_high_spread (D-059): {manifest['n_flag_high_spread']}")
    print(f"  cross_assay_disagree_gt1log (D-061): {manifest['n_cross_assay_disagree_gt1log']}")
    print(f"  sha256: {manifest['sha256'][out_csv.name]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
