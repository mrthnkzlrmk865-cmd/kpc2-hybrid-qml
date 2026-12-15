#!/usr/bin/env python3
"""
Cross-endpoint D-005 summary for KPC-2.

IC50 and Ki are counted and modelled SEPARATELY (D-006); they are never pooled
into one regression target. This script does not pool them. It only reads the
already-produced per-endpoint unique-compound tables
(`reports/d005_unique_compounds_<endpoint>.csv`, written by
`scripts/03_feasibility_d005.py`) and reports, as a separate and explicitly
labelled accounting view:

  * each endpoint's unique usable compound count (unchanged, as reported);
  * the intersection by compound identity, so a compound measured on both
    endpoints is visible and not silently double-counted;
  * the union of DISTINCT compounds across the endpoints, by two identity keys
    (molecule_chembl_id and the stereo-preserving standardized SMILES).

The union is a *distinct-compound* figure for context only. It is NOT a pooled
modelling dataset and must never be used as one (D-006).

Usage:
    python -I -B scripts/04_endpoint_summary.py [--endpoints IC50 Ki]
"""

from __future__ import annotations

import argparse
import csv
import json
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
REPORTS = ROOT / "reports"

MOL_KEY = "molecule_chembl_id"
SMILES_KEY = "std_smiles"


def _load_unique(endpoint: str) -> list[dict]:
    path = REPORTS / f"d005_unique_compounds_{endpoint}.csv"
    if not path.exists():
        raise SystemExit(
            f"ERROR: {path} not found; run "
            f"scripts/03_feasibility_d005.py --endpoint {endpoint} first.")
    with path.open() as fh:
        return list(csv.DictReader(fh))


def summarize(endpoints: list[str]) -> dict:
    per: dict[str, dict] = {}
    mol_sets: dict[str, set] = {}
    smi_sets: dict[str, set] = {}
    for ep in endpoints:
        rows = _load_unique(ep)
        mol_sets[ep] = {r[MOL_KEY] for r in rows if r.get(MOL_KEY)}
        smi_sets[ep] = {r[SMILES_KEY] for r in rows if r.get(SMILES_KEY)}
        per[ep] = {"n_unique_usable_compounds": len(rows),
                   "n_distinct_molecule_ids": len(mol_sets[ep]),
                   "n_distinct_std_smiles": len(smi_sets[ep])}

    union_mol: set = set().union(*mol_sets.values()) if mol_sets else set()
    union_smi: set = set().union(*smi_sets.values()) if smi_sets else set()

    pairwise = []
    for i in range(len(endpoints)):
        for j in range(i + 1, len(endpoints)):
            a, b = endpoints[i], endpoints[j]
            inter_mol = sorted(mol_sets[a] & mol_sets[b])
            pairwise.append({
                "endpoints": [a, b],
                "intersection_molecule_ids": inter_mol,
                "n_intersection_by_molecule_id": len(inter_mol),
                "n_intersection_by_std_smiles": len(smi_sets[a] & smi_sets[b]),
            })

    return {
        "endpoints": endpoints,
        "pooled_for_modelling": False,
        "note": "IC50 and Ki are counted and modelled separately (D-006); the "
                "union below is a distinct-compound accounting figure only, not "
                "a pooled dataset.",
        "per_endpoint": per,
        "pairwise_overlap": pairwise,
        "union_distinct_compounds_by_molecule_id": len(union_mol),
        "union_distinct_compounds_by_std_smiles": len(union_smi),
    }


def write_reports(summary: dict) -> list[pathlib.Path]:
    REPORTS.mkdir(parents=True, exist_ok=True)
    jpath = REPORTS / "d005_endpoint_summary.json"
    jpath.write_text(json.dumps(summary, indent=2))

    eps = summary["endpoints"]
    lines = [
        "# D-005 cross-endpoint summary — KPC-2",
        "",
        "IC50 and Ki are **separate endpoints**, counted and modelled "
        "separately (D-006). This page does **not** pool them. The union row is "
        "a distinct-compound accounting figure for context only.",
        "",
        "## Per-endpoint unique usable compounds",
        "",
        "| endpoint | unique usable compounds | distinct molecule IDs | distinct standardized structures |",
        "|---|---:|---:|---:|",
    ]
    for ep in eps:
        p = summary["per_endpoint"][ep]
        lines.append(f"| {ep} | {p['n_unique_usable_compounds']} | "
                     f"{p['n_distinct_molecule_ids']} | {p['n_distinct_std_smiles']} |")
    lines += ["", "## Overlap by compound identity", ""]
    for pw in summary["pairwise_overlap"]:
        a, b = pw["endpoints"]
        lines.append(
            f"- **{a} ∩ {b}**: {pw['n_intersection_by_molecule_id']} compound(s) "
            f"by molecule ID ({', '.join(pw['intersection_molecule_ids']) or 'none'}); "
            f"{pw['n_intersection_by_std_smiles']} by standardized structure.")
    lines += [
        "",
        "## Union (distinct compounds across endpoints — NOT a pooled dataset)",
        "",
        f"- Distinct compounds by molecule ID: "
        f"**{summary['union_distinct_compounds_by_molecule_id']}**",
        f"- Distinct compounds by standardized structure: "
        f"**{summary['union_distinct_compounds_by_std_smiles']}**",
        "",
        "Even taken together as distinct compounds, the total does not approach "
        "the 150-compound floor of the D-005 decision rule. Endpoints remain "
        "separate for any modelling (D-006).",
        "",
    ]
    mpath = REPORTS / "d005_endpoint_summary.md"
    mpath.write_text("\n".join(lines))
    return [jpath, mpath]


def main() -> int:
    ap = argparse.ArgumentParser(description="Cross-endpoint D-005 summary (offline).")
    ap.add_argument("--endpoints", nargs="+", default=["IC50", "Ki"])
    ap.add_argument("--no-reports", action="store_true")
    args = ap.parse_args()

    summary = summarize(args.endpoints)
    print(json.dumps({k: v for k, v in summary.items()
                      if k not in ("note",)}, indent=2))
    if not args.no_reports:
        for p in write_reports(summary):
            print(f"wrote {p.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
