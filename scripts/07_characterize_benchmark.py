#!/usr/bin/env python3
"""
Phase 1.9 — D-058 characterization of the selected primary benchmark
(CHEMBL4822, human BACE-1).

This does NOT fetch anything and does NOT modify any frozen source. It reuses
the tested preprocessing contracts
    src/preprocess/raw_loader.load_raw_records
    src/preprocess/filters.basic_activity_filters
    src/preprocess/standardize.standardize_frame / aggregate_duplicates
exactly as scripts/03_feasibility_d005.py does, to rebuild the per-record
(std_ok) and per-compound (agg) frames from the already-committed raw BACE-1
files, then computes the D-058 characterization metrics and applies the
PRE-REGISTERED decision rules in reports/d058_characterization_prereg.json
mechanically (the branch each rule takes is written, whatever the value).

Metric functions are pure (DataFrame in, numbers out) so they are exercised by
a synthetic, offline, deterministic regression test
(scripts/test_characterize_benchmark.py).

Usage:
    python -I -B scripts/07_characterize_benchmark.py
        [--activity <raw json>] [--assays <raw json>] [--no-figures]
"""
from __future__ import annotations

import argparse
import datetime
import json
import math
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from src.preprocess.raw_loader import load_raw_records  # noqa: E402
from src.preprocess.filters import (  # noqa: E402
    FilterLog, basic_activity_filters,
)
from src.preprocess.standardize import (  # noqa: E402
    standardize_frame, aggregate_duplicates,
)

RAW_ACT = ROOT / "data" / "raw" / "activities"
RAW_ASSAY = ROOT / "data" / "raw" / "assays"
REPORTS = ROOT / "reports"
FIGURES = REPORTS / "figures"
PREREG = REPORTS / "d058_characterization_prereg.json"

ENDPOINT = "IC50"
VALUE_COL = f"p{ENDPOINT}"           # "pIC50"
CONFIDENCE_FIELD = "confidence_score"
MIN_CONFIDENCE = 8
MAX_SPREAD_LOG = 1.0                 # D-009


# ----------------------------------------------------------------------------- utilities
def _utcnow() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _dist(series: pd.Series) -> dict:
    """median / p90 / max / mean of a numeric series (empty -> None)."""
    s = pd.to_numeric(series, errors="coerce").dropna()
    if s.empty:
        return {"n": 0, "median": None, "p90": None, "max": None, "mean": None}
    return {
        "n": int(s.size),
        "median": float(s.median()),
        "p90": float(s.quantile(0.90)),
        "max": float(s.max()),
        "mean": float(s.mean()),
    }


def _skewness(values: np.ndarray) -> float:
    """Fisher-Pearson skewness (population), 0.0 for n<3 or zero variance."""
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    n = x.size
    if n < 3:
        return 0.0
    m = x.mean()
    sd = x.std(ddof=0)
    if sd == 0:
        return 0.0
    return float(((x - m) ** 3).mean() / (sd ** 3))


# ----------------------------------------------------------------------------- frame build
def build_frames(activity_path: pathlib.Path, assay_path: pathlib.Path):
    """Replicate scripts/03_feasibility_d005.run()'s pipeline (frozen helpers,
    unchanged) and return (raw_df, std_ok, agg, flagged)."""
    raw_df = load_raw_records(activity_path)

    df = raw_df.copy()
    if assay_path is not None and assay_path.exists():
        assays = load_raw_records(assay_path)
        if {"assay_chembl_id", CONFIDENCE_FIELD}.issubset(assays.columns):
            conf = dict(zip(assays["assay_chembl_id"], assays[CONFIDENCE_FIELD]))
            df[CONFIDENCE_FIELD] = [conf.get(a, pd.NA) for a in df["assay_chembl_id"]]

    log = FilterLog()
    conf_field = CONFIDENCE_FIELD if CONFIDENCE_FIELD in df.columns else None
    filtered = basic_activity_filters(
        df, log, endpoint=ENDPOINT,
        confidence_field=conf_field, min_confidence=MIN_CONFIDENCE)
    std = standardize_frame(filtered, smiles_col="canonical_smiles")
    std_ok = std[std["std_ok"].astype(bool)].copy()
    agg, flagged = aggregate_duplicates(
        std_ok, value_col=VALUE_COL, key_col="std_smiles",
        assay_col="assay_chembl_id", doc_col="document_chembl_id",
        endpoint_col="standard_type", max_spread_log=MAX_SPREAD_LOG)
    return raw_df, std_ok, agg, flagged


# ----------------------------------------------------------------------------- metrics (pure)
def scaffold_metrics(agg: pd.DataFrame) -> dict:
    """(a) Bemis-Murcko scaffold diversity over unique usable compounds.
    Uses the `scaffold` column that standardize_frame already computed."""
    n = int(len(agg))
    scaf = agg["scaffold"].fillna("").astype(str)
    sizes = scaf.value_counts()
    n_unique = int(sizes.size)
    largest = int(sizes.iloc[0]) if n_unique else 0
    top10 = int(sizes.iloc[:10].sum()) if n_unique else 0
    n_singleton_compounds = int((sizes == 1).sum())
    return {
        "n_compounds": n,
        "n_unique_murcko": n_unique,
        "largest_family_size": largest,
        "largest_family_share": (largest / n) if n else None,
        "top10_cumulative_share": (top10 / n) if n else None,
        "singleton_fraction": (n_singleton_compounds / n) if n else None,
    }


def _coarse_assay_group(desc, bao_format, assay_type) -> str:
    d = (str(desc) if desc is not None and not pd.isna(desc) else "").lower()
    at = (str(assay_type) if assay_type is not None and not pd.isna(assay_type) else "").upper()
    if at == "B" or any(k in d for k in ("inhibition", "enzyme", "ic50", "biochem")):
        return "biochemical/enzyme"
    if at == "F" or any(k in d for k in ("cell", "cellular", "in vivo", "whole")):
        return "cell/functional"
    if any(k in d for k in ("binding", "affinity", "displacement")):
        return "binding"
    return "other"


def assay_metrics(std_ok: pd.DataFrame, agg: pd.DataFrame, value_col: str) -> dict:
    """(b) assay heterogeneity."""
    assays_per_cmpd = _dist(agg["n_assays"]) if "n_assays" in agg.columns else _dist(pd.Series([], dtype=float))

    per_assay = std_ok.groupby("assay_chembl_id")["std_smiles"].nunique()
    compounds_per_assay = _dist(per_assay)

    # cross-assay |ΔpIC50| for compounds measured in >= 2 distinct assays:
    # per (compound, assay) median, then (max - min) across that compound's assays.
    per_ca = (std_ok.groupby(["std_smiles", "assay_chembl_id"])[value_col]
              .median().reset_index())
    rng = per_ca.groupby("std_smiles")["assay_chembl_id"].count()
    multi = rng[rng >= 2].index
    diffs = (per_ca[per_ca["std_smiles"].isin(multi)]
             .groupby("std_smiles")[value_col].agg(lambda v: float(v.max() - v.min())))
    cross = _dist(diffs)
    cross["n_compounds_ge2_assays"] = int(len(multi))
    cross["frac_gt_1_log"] = (float((diffs > 1.0).mean()) if len(diffs) else None)

    groups = [
        _coarse_assay_group(r.get("assay_description"), r.get("bao_format"), r.get("assay_type"))
        for _, r in std_ok[["assay_description", "bao_format", "assay_type"]].iterrows()
    ] if len(std_ok) else []
    grp_counts = pd.Series(groups).value_counts().to_dict() if groups else {}

    return {
        "assays_per_compound": assays_per_cmpd,
        "compounds_per_assay": compounds_per_assay,
        "cross_assay_abs_dpic50": cross,
        "coarse_assay_groups": {k: int(v) for k, v in grp_counts.items()},
        "n_coarse_assay_groups": int(len(grp_counts)),
    }


def label_noise_metrics(agg: pd.DataFrame, value_col: str) -> dict:
    """(c) label noise from replicate spreads."""
    spread_col = f"{value_col}_spread"
    multi = agg[agg["n_records"] > 1]
    flagged = agg[(agg["n_records"] > 1) & (agg[spread_col] > MAX_SPREAD_LOG)]
    # how far the aggregated median can sit from the farthest replicate (flagged):
    if len(flagged):
        gap = np.maximum(flagged[value_col] - flagged[f"{value_col}_min"],
                         flagged[f"{value_col}_max"] - flagged[value_col])
        gap_dist = _dist(pd.Series(gap))
    else:
        gap_dist = _dist(pd.Series([], dtype=float))
    n = int(len(agg))
    return {
        "n_multi_measurement": int(len(multi)),
        "replicate_spread": _dist(multi[spread_col]),
        "n_flagged": int(len(flagged)),
        "flagged_fraction": (len(flagged) / n) if n else None,
        "flagged_spread": _dist(flagged[spread_col]),
        "median_to_farthest_replicate_gap_flagged": gap_dist,
    }


def _censored_fraction_raw(raw_df: pd.DataFrame) -> dict:
    """Censoring over RAW IC50 records (basic_activity_filters later drops
    non-'=' relations, so this is measured pre-filter to be meaningful)."""
    if "standard_type" in raw_df.columns:
        ic = raw_df[raw_df["standard_type"].astype(str).str.upper() == ENDPOINT]
    else:
        ic = raw_df
    n = int(len(ic))
    if n == 0 or "standard_relation" not in ic.columns:
        return {"n_raw_ic50": n, "censored_fraction": None}
    rel = ic["standard_relation"].astype(str).str.strip()
    # count the censoring relations explicitly ('>' / '<' and their '='-variants)
    censored = int(rel.isin([">", "<", ">=", "<=", "~"]).sum())
    return {"n_raw_ic50": n, "n_censored": censored, "censored_fraction": censored / n}


def _activity_cliffs(agg: pd.DataFrame, value_col: str,
                     sim_thresh: float = 0.90, dval_thresh: float = 2.0) -> dict:
    """(d) ECFP4 Tanimoto >= sim_thresh and |Δvalue| >= dval_thresh pairs."""
    from rdkit import Chem, DataStructs
    from rdkit.Chem import AllChem

    smis = agg["std_smiles"].astype(str).tolist()
    vals = agg[value_col].astype(float).tolist()
    fps, vv = [], []
    for s, v in zip(smis, vals):
        m = Chem.MolFromSmiles(s)
        if m is None or not math.isfinite(v):
            continue
        fps.append(AllChem.GetMorganFingerprintAsBitVect(m, 2, nBits=2048))
        vv.append(v)
    n = len(fps)
    n_pairs = 0
    involved = set()
    for i in range(n - 1):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1:])
        vi = vv[i]
        for off, sim in enumerate(sims):
            j = i + 1 + off
            if sim >= sim_thresh and abs(vi - vv[j]) >= dval_thresh:
                n_pairs += 1
                involved.add(i)
                involved.add(j)
    return {
        "n_fingerprinted": n,
        "sim_threshold": sim_thresh,
        "dvalue_threshold": dval_thresh,
        "n_cliff_pairs": int(n_pairs),
        "n_compounds_in_cliffs": int(len(involved)),
        "frac_compounds_in_cliffs": (len(involved) / n) if n else None,
    }


def pic50_metrics(agg: pd.DataFrame, raw_df: pd.DataFrame, value_col: str,
                  with_cliffs: bool = True) -> dict:
    v = agg[value_col].astype(float).to_numpy()
    out = {
        "n": int(v.size),
        "min": float(np.min(v)) if v.size else None,
        "max": float(np.max(v)) if v.size else None,
        "mean": float(np.mean(v)) if v.size else None,
        "median": float(np.median(v)) if v.size else None,
        "std": float(np.std(v, ddof=1)) if v.size > 1 else None,
        "skewness": _skewness(v),
        "censoring": _censored_fraction_raw(raw_df),
    }
    if with_cliffs:
        out["activity_cliffs"] = _activity_cliffs(agg, value_col)
    return out


def time_metrics(std_ok: pd.DataFrame, agg: pd.DataFrame) -> dict:
    """(e) time distribution from document_year."""
    if "document_year" not in std_ok.columns:
        return {"available": False}
    yr = pd.to_numeric(std_ok["document_year"], errors="coerce")
    rec_year = std_ok.assign(_yr=yr).dropna(subset=["_yr"])
    per_year_records = rec_year.groupby("_yr").size()
    per_year_compounds = rec_year.groupby("_yr")["std_smiles"].nunique()
    n_cmpd = int(std_ok["std_smiles"].nunique())
    if per_year_compounds.empty:
        return {"available": True, "n_with_year": 0}
    ymin, ymax = int(per_year_compounds.index.min()), int(per_year_compounds.index.max())
    max_share = float(per_year_compounds.max() / n_cmpd) if n_cmpd else None
    last5 = float(per_year_compounds[per_year_compounds.index >= (ymax - 4)].sum() / n_cmpd) if n_cmpd else None
    return {
        "available": True,
        "year_min": ymin,
        "year_max": ymax,
        "n_distinct_years": int(per_year_compounds.size),
        "max_single_year_compound_share": max_share,
        "fraction_last_5_years": last5,
        "records_per_year": {int(k): int(v) for k, v in per_year_records.items()},
        "compounds_per_year": {int(k): int(v) for k, v in per_year_compounds.items()},
    }


# ----------------------------------------------------------------------------- rule application
def apply_rules(m: dict) -> dict:
    """Mechanically apply the pre-registered R1..R8 decision rules."""
    a, b, c, d, e = (m["scaffold_diversity"], m["assay_heterogeneity"],
                     m["label_noise"], m["pic50_distribution"], m["time_distribution"])
    dec = {}

    r1 = (a["largest_family_share"] or 0) > 0.20 or (a["top10_cumulative_share"] or 0) > 0.50
    dec["R1_subsampling_mode"] = "scaffold_balanced" if r1 else "random_within_scaffold_split"
    dec["R2_scaffold_diversity_label"] = "HIGH" if (a["singleton_fraction"] or 0) > 0.50 else "MODERATE_OR_LOW"

    cross_med = b["cross_assay_abs_dpic50"]["median"]
    r3 = (cross_med is not None) and (cross_med > 1.0)
    dec["R3_assay_policy"] = "stratified_sensitivity" if r3 else "documented_limitation"

    fl_med = c["flagged_spread"]["median"]
    r4 = (fl_med is not None) and (fl_med > 2.0)
    dec["R4_flagged_primary"] = "exclude" if r4 else "keep_median"

    cf = d["censoring"]["censored_fraction"]
    dec["R5_censoring"] = "handle_explicitly" if (cf is not None and cf > 0.10) else "negligible"
    dec["R6_activity_cliff_caveat"] = "record_caveat" if d["activity_cliffs"]["n_cliff_pairs"] > 0 else "none"
    dec["R7_skew"] = "record_asymmetry" if abs(d["skewness"]) > 1.0 else "approx_symmetric"

    msy = e.get("max_single_year_compound_share")
    dec["R8_temporal_split"] = "warranted" if (msy is not None and msy > 0.30) else "optional"
    return dec


def characterize(raw_df, std_ok, agg) -> dict:
    return {
        "scaffold_diversity": scaffold_metrics(agg),
        "assay_heterogeneity": assay_metrics(std_ok, agg, VALUE_COL),
        "label_noise": label_noise_metrics(agg, VALUE_COL),
        "pic50_distribution": pic50_metrics(agg, raw_df, VALUE_COL, with_cliffs=True),
        "time_distribution": time_metrics(std_ok, agg),
    }


# ----------------------------------------------------------------------------- figures (D-048)
def make_figures(agg, std_ok, metrics, prov_lines) -> list[pathlib.Path]:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    FIGURES.mkdir(parents=True, exist_ok=True)
    foot = "  |  ".join(prov_lines)
    paths = []

    def _save(fig, name):
        fig.text(0.5, 0.005, foot, ha="center", va="bottom", fontsize=5, color="#555")
        fig.subplots_adjust(bottom=0.22)
        p = FIGURES / name
        fig.savefig(p, dpi=150, bbox_inches="tight")
        plt.close(fig)
        paths.append(p)

    scaf_sizes = agg["scaffold"].fillna("").astype(str).value_counts().iloc[:20]
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.bar(range(len(scaf_sizes)), scaf_sizes.values, color="#4C72B0")
    ax.set_yscale("log"); ax.set_xlabel("top-20 Murcko scaffold families")
    ax.set_ylabel("compounds (log)")
    ax.set_title("BACE-1 benchmark — scaffold family sizes (dataset characterization, not a model output)")
    _save(fig, "d058_bace1_scaffold_families.png")

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(agg[VALUE_COL].astype(float), bins=40, color="#55A868")
    ax.set_xlabel("aggregated pIC50"); ax.set_ylabel("compounds")
    ax.set_title("BACE-1 benchmark — pIC50 distribution (dataset characterization)")
    _save(fig, "d058_bace1_pic50_distribution.png")

    multi = agg[agg["n_records"] > 1][f"{VALUE_COL}_spread"].astype(float)
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(multi, bins=40, color="#C44E52")
    ax.axvline(1.0, color="k", ls="--", lw=1, label="D-009 flag (1.0 log)")
    ax.axvline(2.0, color="gray", ls=":", lw=1, label="D-059 exclude test (2.0 log)")
    ax.set_xlabel("within-compound replicate spread (log units)"); ax.set_ylabel("compounds")
    ax.legend(fontsize=7)
    ax.set_title("BACE-1 benchmark — replicate spread of multi-measurement compounds")
    _save(fig, "d058_bace1_replicate_spread.png")

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(agg["n_assays"].astype(float), bins=range(1, int(agg["n_assays"].max()) + 2),
            color="#8172B3", align="left")
    ax.set_yscale("log"); ax.set_xlabel("distinct assays per compound"); ax.set_ylabel("compounds (log)")
    ax.set_title("BACE-1 benchmark — assays per compound (assay heterogeneity)")
    _save(fig, "d058_bace1_assays_per_compound.png")

    cpy = metrics["time_distribution"].get("compounds_per_year", {})
    if cpy:
        years = sorted(cpy)
        fig, ax = plt.subplots(figsize=(7, 4))
        ax.bar(years, [cpy[y] for y in years], color="#CCB974")
        ax.set_xlabel("document year"); ax.set_ylabel("distinct compounds")
        ax.set_title("BACE-1 benchmark — compounds per publication year (series-effect indicator)")
        _save(fig, "d058_bace1_compounds_per_year.png")
    return paths


# ----------------------------------------------------------------------------- report writers
def _fmt(x, nd=3):
    if x is None:
        return "—"
    if isinstance(x, float):
        return f"{x:.{nd}f}"
    return str(x)


def write_reports(result: dict) -> list[pathlib.Path]:
    REPORTS.mkdir(parents=True, exist_ok=True)
    jp = REPORTS / "d058_bace1_characterization.json"
    jp.write_text(json.dumps(result, indent=2))

    m, dec, prov = result["metrics"], result["decisions"], result["provenance"]
    a, b, c, d, e = (m["scaffold_diversity"], m["assay_heterogeneity"], m["label_noise"],
                     m["pic50_distribution"], m["time_distribution"])
    L = [
        "# D-058 — BACE-1 benchmark characterization",
        "",
        f"Target: **CHEMBL4822 (human BACE-1)** · generated (UTC) `{prov['generated_utc']}` · "
        f"ChEMBL release `{prov['chembl_release']}`",
        "",
        "Metrics computed from the already-committed raw BACE-1 files (no new "
        "retrieval). Decision rules were pre-registered in "
        "`reports/d058_characterization_prereg.json` **before** any value was "
        "observed and are applied here mechanically.",
        "",
        f"Usable unique compounds: **{a['n_compounds']}** · "
        f"multi-measurement: **{c['n_multi_measurement']}** · flagged (>1 log): "
        f"**{c['n_flagged']}**.",
        "",
        "## (a) Scaffold diversity",
        f"- Unique Bemis–Murcko scaffolds: **{a['n_unique_murcko']}**",
        f"- Largest family share: **{_fmt(a['largest_family_share'])}** "
        f"(size {a['largest_family_size']})",
        f"- Top-10 cumulative share: **{_fmt(a['top10_cumulative_share'])}**",
        f"- Singleton fraction: **{_fmt(a['singleton_fraction'])}**",
        f"- **R1 → subsampling mode: `{dec['R1_subsampling_mode']}`**; "
        f"R2 diversity label: {dec['R2_scaffold_diversity_label']}",
        "",
        "## (b) Assay heterogeneity",
        f"- Assays per compound (median/p90/max): "
        f"{_fmt(b['assays_per_compound']['median'])} / {_fmt(b['assays_per_compound']['p90'])} / "
        f"{_fmt(b['assays_per_compound']['max'])}",
        f"- Compounds per assay (median/p90/max): "
        f"{_fmt(b['compounds_per_assay']['median'])} / {_fmt(b['compounds_per_assay']['p90'])} / "
        f"{_fmt(b['compounds_per_assay']['max'])}",
        f"- Cross-assay |ΔpIC50| for compounds in ≥2 assays "
        f"(n={b['cross_assay_abs_dpic50'].get('n_compounds_ge2_assays')}): "
        f"median **{_fmt(b['cross_assay_abs_dpic50']['median'])}**, "
        f"p90 {_fmt(b['cross_assay_abs_dpic50']['p90'])}, "
        f"frac>1log {_fmt(b['cross_assay_abs_dpic50'].get('frac_gt_1_log'))}",
        f"- Coarse assay groups: {b['coarse_assay_groups']}",
        f"- **R3 → assay policy: `{dec['R3_assay_policy']}`**",
        "",
        "## (c) Label noise",
        f"- Replicate spread of multi-measurement compounds (median/p90/max): "
        f"{_fmt(c['replicate_spread']['median'])} / {_fmt(c['replicate_spread']['p90'])} / "
        f"{_fmt(c['replicate_spread']['max'])}",
        f"- Flagged-compound spread (median/p90/max): "
        f"{_fmt(c['flagged_spread']['median'])} / {_fmt(c['flagged_spread']['p90'])} / "
        f"{_fmt(c['flagged_spread']['max'])}",
        f"- Median→farthest-replicate gap for flagged (median): "
        f"{_fmt(c['median_to_farthest_replicate_gap_flagged']['median'])} log units",
        f"- **R4 → flagged in primary: `{dec['R4_flagged_primary']}`** (D-059)",
        "",
        "## (d) pIC50 distribution",
        f"- Range [min, max]: [{_fmt(d['min'])}, {_fmt(d['max'])}]; "
        f"mean {_fmt(d['mean'])}, median {_fmt(d['median'])}, std {_fmt(d['std'])}, "
        f"skew {_fmt(d['skewness'])}",
        f"- Censoring over raw IC50 records (n={d['censoring'].get('n_raw_ic50')}): "
        f"censored fraction **{_fmt(d['censoring']['censored_fraction'])}** "
        f"(n_censored {d['censoring'].get('n_censored')})",
        f"- Activity cliffs (ECFP4 Tanimoto ≥ 0.90, |ΔpIC50| ≥ 2.0): "
        f"**{d['activity_cliffs']['n_cliff_pairs']}** pairs, "
        f"{d['activity_cliffs']['n_compounds_in_cliffs']} compounds "
        f"({_fmt(d['activity_cliffs']['frac_compounds_in_cliffs'])} of set)",
        f"- **R5 censoring: `{dec['R5_censoring']}`**; R6 cliffs: "
        f"`{dec['R6_activity_cliff_caveat']}`; R7 skew: `{dec['R7_skew']}`",
        "",
        "## (e) Time distribution",
    ]
    if e.get("available") and e.get("year_min"):
        L += [
            f"- Year span: **{e['year_min']}–{e['year_max']}** "
            f"({e['n_distinct_years']} distinct years)",
            f"- Max single-year compound share: **{_fmt(e['max_single_year_compound_share'])}**; "
            f"last-5-years fraction: {_fmt(e['fraction_last_5_years'])}",
            f"- **R8 → temporal-split sensitivity: `{dec['R8_temporal_split']}`** "
            f"(primary split stays scaffold-based, D-050)",
        ]
    else:
        L.append("- document_year not available; time distribution not computed.")
    L += [
        "",
        "## Decision summary (mechanical, pre-registered)",
        "",
        "| rule | branch taken |",
        "|---|---|",
    ]
    for k, v in dec.items():
        L.append(f"| {k} | `{v}` |")
    L += [
        "",
        "## Figures",
        "",
    ]
    for fp in result.get("figures", []):
        L.append(f"- `{fp}`")
    L += [
        "",
        "## Provenance",
        f"- Activity file: `{prov['activity_file']}`",
        f"- Assay file: `{prov['assay_file']}`",
        f"- ChEMBL release: `{prov['chembl_release']}`; generated UTC `{prov['generated_utc']}`",
        f"- Frozen helpers reused unchanged: {prov['frozen_helpers']}",
        "",
    ]
    mp = REPORTS / "d058_bace1_characterization.md"
    mp.write_text("\n".join(L))
    return [jp, mp]


def _read_release(raw_path: pathlib.Path) -> str | None:
    sc = raw_path.with_suffix(".provenance.json")
    if sc.exists():
        try:
            return json.loads(sc.read_text()).get("chembl_release")
        except Exception:
            return None
    return None


def _latest(directory: pathlib.Path, hint: str) -> pathlib.Path:
    cands = sorted(directory.glob(f"BENCH_BACE1_{hint}*.json"))
    cands = [c for c in cands if not c.name.endswith(".provenance.json")]
    if not cands:
        raise SystemExit(f"no BENCH_BACE1_{hint} file in {directory}")
    return cands[-1]


def main() -> int:
    ap = argparse.ArgumentParser(description="D-058 BACE-1 characterization.")
    ap.add_argument("--activity", default=None)
    ap.add_argument("--assays", default=None)
    ap.add_argument("--no-figures", action="store_true")
    args = ap.parse_args()

    if not PREREG.exists():
        raise SystemExit(f"pre-registration {PREREG} missing; commit D-058 prereg first")

    act = pathlib.Path(args.activity) if args.activity else _latest(RAW_ACT, "IC50")
    asy = pathlib.Path(args.assays) if args.assays else _latest(RAW_ASSAY, "assays")

    raw_df, std_ok, agg, flagged = build_frames(act, asy)
    metrics = characterize(raw_df, std_ok, agg)
    decisions = apply_rules(metrics)

    prov = {
        "generated_utc": _utcnow(),
        "activity_file": act.name,
        "assay_file": asy.name,
        "chembl_release": _read_release(act),
        "frozen_helpers": "src/preprocess/{raw_loader,filters,standardize} (unchanged)",
        "prereg": "reports/d058_characterization_prereg.json",
    }
    result = {"decision_id": "D-058-APPLICATION", "target": "CHEMBL4822 (human BACE-1)",
              "metrics": metrics, "decisions": decisions, "provenance": prov, "figures": []}

    if not args.no_figures:
        prov_lines = [f"scripts/07_characterize_benchmark.py",
                      f"{act.name}", f"ChEMBL {prov['chembl_release']}",
                      f"UTC {prov['generated_utc']}"]
        figs = make_figures(agg, std_ok, metrics, prov_lines)
        result["figures"] = [str(p.relative_to(ROOT)) for p in figs]

    paths = write_reports(result)
    print("wrote:", ", ".join(str(p.relative_to(ROOT)) for p in paths))
    for p in result["figures"]:
        print("figure:", p)
    print("\nDECISIONS:")
    for k, v in decisions.items():
        print(f"  {k}: {v}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
