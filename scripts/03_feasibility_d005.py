#!/usr/bin/env python3
"""
D-005 feasibility accounting: how many unique, usable KPC-2 compounds does the
raw ChEMBL retrieval actually yield?

This script does NOT fetch anything. It reads raw artifacts already retrieved by
scripts/02_fetch_activities.py (and, for the confidence join, the matching assay
retrieval) and runs them through the existing, separately tested preprocessing
contracts:

    src/preprocess/raw_loader.load_raw_records      (verbatim load)
    src/preprocess/filters.basic_activity_filters   (audited activity filters)
    src/preprocess/standardize.standardize_frame    (RDKit standardization)
    src/preprocess/standardize.aggregate_duplicates (dedup + median + spread)
    src/preprocess/filters.d005_decision            (documented decision rule)

Every stage records records-before / removed / records-after / reason, so the
count is fully auditable. Nothing is auto-dropped silently and no count is
invented: the number comes only from applying the tested functions to the real
raw files, whose provenance sidecars pin the ChEMBL release and the exact URLs.

D-005 is NOT closed here. This produces the audited count; whether it clears a
threshold is a separate, documented decision (docs/SCIENTIFIC_DECISIONS.md).

Usage:
    python -I -B scripts/03_feasibility_d005.py --endpoint IC50 \
        [--activity <raw activity json>] [--assays <raw assay json>]

If --activity / --assays are omitted, the most recent matching file under
data/raw/activities and data/raw/assays is used.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import pandas as pd  # noqa: E402

from src.preprocess.raw_loader import load_raw_records  # noqa: E402
from src.preprocess.filters import (  # noqa: E402
    FilterLog, basic_activity_filters, d005_decision,
)
from src.preprocess.standardize import (  # noqa: E402
    standardize_frame, aggregate_duplicates,
)

RAW_ACT = ROOT / "data" / "raw" / "activities"
RAW_ASSAY = ROOT / "data" / "raw" / "assays"
REPORTS = ROOT / "reports"

CONFIDENCE_FIELD = "confidence_score"
MIN_CONFIDENCE = 8
MAX_SPREAD_LOG = 1.0          # D-009: flag, do not auto-drop, groups spread > 1 log unit


def _latest(directory: pathlib.Path, endpoint_hint: str) -> pathlib.Path:
    """Most recently modified raw .json (not a provenance sidecar) in `directory`."""
    cands = sorted(
        (p for p in directory.glob("*.json") if not p.name.endswith(".provenance.json")),
        key=lambda p: p.stat().st_mtime,
    )
    if not cands:
        raise SystemExit(f"ERROR: no raw .json files in {directory}")
    return cands[-1]


def _read_provenance(raw_path: pathlib.Path) -> dict | None:
    prov = raw_path.with_name(raw_path.name.replace(".json", ".provenance.json"))
    if prov.exists():
        return json.loads(prov.read_text())
    return None


def run(endpoint: str, activity_path: pathlib.Path,
        assay_path: pathlib.Path | None) -> dict:
    log = FilterLog()

    # -- stage 1: raw records, verbatim -------------------------------------
    df = load_raw_records(activity_path)
    n_raw = len(df)
    log.note(df, "raw records loaded",
             f"verbatim ChEMBL {endpoint} retrieval, no interpretation",
             detail=f"file {activity_path.name}")

    # -- confidence join (stage 7 is applied, not assumed) ------------------
    # confidence_score lives on the assay, not the activity (reports/activity_
    # schema_*.json, roadmap_field_check). We join it on from the committed
    # assay retrieval so the confidence filter runs on OBSERVED data (D-007).
    confidence_joined = False
    assay_release = None
    if assay_path is not None and assay_path.exists():
        assays = load_raw_records(assay_path)
        if {"assay_chembl_id", CONFIDENCE_FIELD}.issubset(assays.columns):
            conf = dict(zip(assays["assay_chembl_id"], assays[CONFIDENCE_FIELD]))
            df[CONFIDENCE_FIELD] = [conf.get(a, pd.NA) for a in df["assay_chembl_id"]]
            confidence_joined = True
            ap = _read_provenance(assay_path)
            assay_release = ap.get("chembl_release") if ap else None

    # -- stages 2-8: audited activity filters -------------------------------
    confidence_field = CONFIDENCE_FIELD if confidence_joined else None
    filtered = basic_activity_filters(
        df, log, endpoint=endpoint,
        confidence_field=confidence_field, min_confidence=MIN_CONFIDENCE,
    )

    # -- stage 9: RDKit standardization -------------------------------------
    std = standardize_frame(filtered, smiles_col="canonical_smiles")
    std_ok = log.apply(
        std, "RDKit standardization success",
        "a structure that will not standardize cannot be featurized; "
        "failures are kept in the audit, not silently dropped",
        lambda x: x["std_ok"].astype(bool),
        detail="; ".join(
            f"{r}:{int(c)}" for r, c in
            std.loc[~std["std_ok"].astype(bool), "std_failure_reason"]
            .value_counts().items()
        ) or "no failures",
    )

    # -- stages 10-12: dedup, median aggregation, spread flagging -----------
    # Group by stereo-preserving canonical SMILES (D-008); keep endpoints
    # separate (D-006); median-aggregate duplicates; flag (not drop) spreads
    # over one log unit (D-009). Molecule/assay/document ids are preserved.
    agg, flagged, acct = aggregate_duplicates(
        std_ok, value_col=f"p{endpoint}", key_col="std_smiles",
        assay_col="assay_chembl_id", doc_col="document_chembl_id",
        endpoint_col="standard_type", max_spread_log=MAX_SPREAD_LOG,
        return_accounting=True,
    )
    n_unique = len(agg)
    log.record_aggregation(
        len(std_ok), n_unique,
        "unique compounds (stereo-preserving canonical SMILES)",
        "duplicate measurements of one standardized structure collapse to one "
        "compound; stereoisomers are kept distinct (D-008)",
    )
    n_multi = int((agg["n_records"] > 1).sum()) if n_unique else 0
    log.note(agg, "median aggregation of duplicate measurements",
             f"{n_multi} compound(s) had more than one measurement; the median "
             f"p{endpoint} is taken (D-009). Single-measurement compounds are "
             f"unchanged")
    log.note(flagged, f"flag > {MAX_SPREAD_LOG:g} log-unit spreads (NOT auto-dropped)",
             f"{len(flagged)} compound(s) disagree by more than {MAX_SPREAD_LOG:g} "
             f"log unit across replicate measurements; flagged for assay-context "
             f"review (D-009), retained in the count")

    decision = d005_decision(n_unique)

    act_prov = _read_provenance(activity_path) or {}

    return {
        "endpoint": endpoint,
        "n_raw_records": n_raw,
        "n_unique_usable_compounds": n_unique,
        "n_compounds_multi_measurement": n_multi,
        "n_compounds_flagged_high_spread": int(len(flagged)),
        "confidence_filter_applied": confidence_joined,
        "min_confidence": MIN_CONFIDENCE if confidence_joined else None,
        "d005_band": decision.band,
        "d005_action": decision.action,
        "chembl_release_activity": act_prov.get("chembl_release"),
        "chembl_release_assay": assay_release,
        "activity_file": activity_path.name,
        "assay_file": assay_path.name if assay_path and assay_path.exists() else None,
        "activity_provenance": act_prov,
        "_log": log,
        "_agg": agg,
        "_flagged": flagged,
        "_accounting": acct,
    }


def _interpretation(log: FilterLog) -> str:
    """A short, data-derived note on where the records went, so the reader
    does not have to reverse-engineer the table."""
    removing = [s for s in log.steps if s.n_removed > 0]
    if not removing:
        return "## Where the records went\n\nNo stage removed any record.\n"
    top = max(removing, key=lambda s: s.n_removed)
    lines = [
        "## Where the records went",
        "",
        f"The single largest reduction is the **{top.name}** stage "
        f"({top.n_removed} of {top.n_before} records removed): {top.reason}"
        + (f" ({top.detail})" if top.detail else "") + ".",
        "",
        "Records removed for a *measurement-format* reason (censored relation, "
        "mass-based units, missing/non-finite value) are not evidence that the "
        "compound is inactive or irrelevant; they are simply not usable as a "
        "numeric regression target without an added assumption (e.g. a "
        "molecular-weight conversion for mass units, which is a separate, "
        "documented decision and is NOT applied here). They are reported, not "
        "silently converted.",
        "",
    ]
    return "\n".join(lines)


def write_reports(result: dict) -> list[pathlib.Path]:
    REPORTS.mkdir(parents=True, exist_ok=True)
    endpoint = result["endpoint"]
    log: FilterLog = result["_log"]
    agg: pd.DataFrame = result["_agg"]

    written = []

    # 1. machine-readable summary
    summary = {k: v for k, v in result.items() if not k.startswith("_")}
    summary["stages"] = log.to_dataframe().to_dict(orient="records")
    jpath = REPORTS / f"d005_feasibility_{endpoint}.json"
    jpath.write_text(json.dumps(summary, indent=2))
    written.append(jpath)

    # 2. unique-compound table (evidence, ids preserved)
    keep_cols = [c for c in (
        "std_smiles", "standard_type", f"p{endpoint}", f"p{endpoint}_min",
        f"p{endpoint}_max", f"p{endpoint}_spread", "n_records", "aggregation",
        "molecule_chembl_id", "contributing_molecule_ids", "n_assays",
        "assay_ids", "n_documents", "document_ids", "scaffold", "std_mw",
        "canonical_smiles",
    ) if c in agg.columns]
    cpath = REPORTS / f"d005_unique_compounds_{endpoint}.csv"
    agg[keep_cols].to_csv(cpath, index=False)
    written.append(cpath)

    # 3. human-readable feasibility report
    prov = result["activity_provenance"]
    lines = [
        f"# D-005 feasibility — KPC-2 {endpoint}",
        "",
        "**This report does not close D-005.** It records the audited count of "
        "unique, usable KPC-2 compounds produced by the real ChEMBL retrieval, "
        "and applies the documented decision rule to that count. D-005 stays "
        "OPEN as a decision; this is the evidence it will be closed against.",
        "",
        "## Provenance",
        "",
        f"- Activity file: `data/raw/activities/{result['activity_file']}`",
        f"- Assay file: " + (f"`data/raw/assays/{result['assay_file']}`"
                             if result["assay_file"] else "none"),
        f"- ChEMBL release (activities): {result['chembl_release_activity']}",
        f"- ChEMBL release (assays): {result['chembl_release_assay']}",
        f"- Retrieval params: `{prov.get('params')}`",
        f"- API total_count: {prov.get('total_count_reported')}; "
        f"records retrieved: {prov.get('n_records')}",
        "",
        "## Stage-by-stage accounting",
        "",
        "The table below contains all 12 D-005 stages (raw rows, the IC50 type, "
        "exact `=` relation, non-null value, nM-convertible unit, data-validity "
        "comment, confidence, canonical SMILES, RDKit standardization, unique "
        "compounds, median aggregation, and the >1-log-unit spread flag) in "
        "order. It also shows one extra row from the tested filter chain, a "
        "`finite p` guard applied after unit conversion, which only makes the "
        "audit more conservative.",
        "",
        log.to_markdown(),
        _interpretation(log),
        "## Result",
        "",
        f"- **Unique usable compounds: {result['n_unique_usable_compounds']}**",
        f"- Compounds with >1 measurement (median-aggregated): "
        f"{result['n_compounds_multi_measurement']}",
        f"- Compounds flagged for >1 log-unit spread (retained): "
        f"{result['n_compounds_flagged_high_spread']}",
        f"- Confidence filter applied: {result['confidence_filter_applied']}"
        + (f" (>= {result['min_confidence']})" if result['confidence_filter_applied'] else ""),
        "",
        f"- **D-005 band: {result['d005_band']}**",
        f"- Documented action: {result['d005_action']}",
        "",
    ]
    mpath = REPORTS / f"d005_feasibility_{endpoint}.md"
    mpath.write_text("\n".join(lines))
    written.append(mpath)
    return written


def main() -> int:
    ap = argparse.ArgumentParser(description="D-005 feasibility accounting (offline).")
    ap.add_argument("--endpoint", default="IC50", choices=["IC50", "Ki", "Kd"])
    ap.add_argument("--activity", type=pathlib.Path, default=None)
    ap.add_argument("--assays", type=pathlib.Path, default=None)
    ap.add_argument("--no-reports", action="store_true",
                    help="compute and print only; do not write report files")
    args = ap.parse_args()

    activity_path = args.activity or _latest(RAW_ACT, args.endpoint)
    assay_path = args.assays
    if assay_path is None and RAW_ASSAY.exists():
        try:
            assay_path = _latest(RAW_ASSAY, args.endpoint)
        except SystemExit:
            assay_path = None

    result = run(args.endpoint, activity_path, assay_path)

    print(result["_log"].to_markdown())
    print(f"unique usable {args.endpoint} compounds: "
          f"{result['n_unique_usable_compounds']}")
    print(f"D-005 band: {result['d005_band']} -> {result['d005_action']}")

    if not args.no_reports:
        for p in write_reports(result):
            print(f"wrote {p.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
