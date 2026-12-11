"""
Phase 1.1 — Discover and record candidate ChEMBL targets. Does NOT select one.

WHY THIS SCRIPT REFUSES TO AUTO-SELECT
--------------------------------------
A target whose `pref_name` contains "KPC" or "beta-lactamase" is not
necessarily the intended protein. ChEMBL contains organism-level targets,
protein complexes, protein families and single proteins under similar names.
Picking by substring match is a known route to a silently wrong dataset.

So this script:
  1. queries several search terms,
  2. writes every candidate with its full metadata to a CSV,
  3. prints them for human inspection,
  4. stops.

A human then copies the confirmed IDs into `config/targets_confirmed.json`,
which is the only file downstream scripts read. No target ID is hardcoded
anywhere else in this repository.

Run:  python3 scripts/01_discover_targets.py
"""
from __future__ import annotations

import csv
import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.chembl.client import (  # noqa: E402
    ChemblClient, ChemblPolicyError, ChemblUnavailableError,
)

ROOT = pathlib.Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "target_discovery"
REPORTS = ROOT / "reports"
CONFIG = ROOT / "config"

# Search terms. TEM-1/SHV-1/CTX-M-15 are included only so that the optional
# class A pooling strategy (see docs/SCIENTIFIC_DECISIONS.md, D-004) can be
# evaluated later if KPC-2 data prove insufficient.
SEARCH_TERMS = [
    "KPC-2",
    "KPC beta-lactamase",
    "carbapenemase",
    "NDM-1",
    "beta-lactamase NDM",
    "TEM-1 beta-lactamase",
    "SHV-1 beta-lactamase",
    "CTX-M-15",
]

# One row per distinct target_chembl_id. search_terms lists every search term that
# returned the target, "|"-separated, in SEARCH_TERMS order. metadata_conflicts names
# (in column order, "|"-separated) the fields where a later duplicate carried a
# different non-empty value than the first-seen record, whose values are kept.
METADATA = [
    "pref_name", "target_type", "organism", "tax_id", "species_group_flag",
    "n_components", "component_accessions", "component_descriptions",
]
FIELDS = ["search_terms", "target_chembl_id", *METADATA, "metadata_conflicts"]


def target_id(t: object) -> str | None:
    """The record's target_chembl_id if it is a non-empty string without surrounding
    whitespace, else None. A missing or invalid ID is never coerced into one."""
    tid = t.get("target_chembl_id") if isinstance(t, dict) else None
    return tid if isinstance(tid, str) and tid and tid == tid.strip() else None


def _is_empty(field: str, value: object) -> bool:
    """No value reported: None, "", or zero components (no component list)."""
    return value in (None, "") or (field == "n_components" and value == 0)


def flatten(t: dict) -> dict:
    comps = t.get("target_components") or []
    return {
        "target_chembl_id": t.get("target_chembl_id"),
        "pref_name": t.get("pref_name"),
        "target_type": t.get("target_type"),
        "organism": t.get("organism"),
        "tax_id": t.get("tax_id"),
        "species_group_flag": t.get("species_group_flag"),
        "n_components": len(comps),
        "component_accessions": "|".join(
            str(c.get("accession")) for c in comps if c.get("accession")),
        "component_descriptions": "|".join(
            str(c.get("component_description")) for c in comps
            if c.get("component_description")),
    }


def main() -> int:
    client = ChemblClient()

    release = client.chembl_release()
    print(f"ChEMBL release reported by API: {release!r}")
    if release is None:
        print("WARNING: could not read the ChEMBL release. The dataset will "
              "not be fully reproducible until this is recorded.")

    RAW.mkdir(parents=True, exist_ok=True)
    rows: dict[str, dict] = {}            # target_chembl_id -> row, first-seen order
    terms: dict[str, set[str]] = {}       # target_chembl_id -> search terms
    conflicts: dict[str, list[str]] = {}  # target_chembl_id -> conflicting fields
    n_malformed = 0

    for term in SEARCH_TERMS:
        print(f"\n--- search: {term!r} ---")
        try:
            path, prov = client.fetch_to_raw(
                "target", {"q": term}, RAW,
                label=f"target_search_{term.replace(' ', '_').replace('/', '-')}",
                page_size=100, max_records=200,
            )
        except ChemblPolicyError as exc:
            print(f"BLOCKED: {exc}")
            return 2
        except ChemblUnavailableError as exc:
            print(f"UNAVAILABLE: {exc}")
            return 3

        records = json.loads(path.read_text())
        print(f"  {len(records)} records -> {path.relative_to(ROOT)}")
        for i, t in enumerate(records):
            tid = target_id(t)
            if tid is None:
                n_malformed += 1
                shown = t.get("target_chembl_id") if isinstance(t, dict) else t
                print(f"  WARNING: skipping record #{i} of search {term!r}: no valid "
                      f"target_chembl_id (got {shown!r}); it stays in the raw file")
                continue
            r = flatten(t)
            terms.setdefault(tid, set()).add(term)
            if tid in rows:
                first = rows[tid]
                for f in METADATA:
                    if (not _is_empty(f, r[f]) and r[f] != first[f]
                            and f not in conflicts[tid]):
                        conflicts[tid].append(f)
                continue
            rows[tid] = r
            conflicts[tid] = []
            if r["target_type"] == "SINGLE PROTEIN":
                print(f"  * {r['target_chembl_id']:<16} {r['target_type']:<16} "
                      f"{str(r['organism'])[:28]:<28} {str(r['pref_name'])[:40]}")

    if not rows:
        print("\nNo candidates returned. Do not proceed; investigate the query.")
        return 4

    for tid, row in rows.items():
        row["search_terms"] = "|".join(t for t in SEARCH_TERMS if t in terms[tid])
        fields = [f for f in METADATA if f in conflicts[tid]]
        row["metadata_conflicts"] = "|".join(fields)
        if fields:
            print(f"WARNING: target {tid} was returned with conflicting metadata in "
                  f"{', '.join(fields)}; the first-seen values are kept. Check it by hand.")

    REPORTS.mkdir(parents=True, exist_ok=True)
    out = REPORTS / "target_candidates.csv"
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows.values())

    CONFIG.mkdir(parents=True, exist_ok=True)
    template = CONFIG / "targets_confirmed.template.json"
    template.write_text(json.dumps({
        "_instructions": [
            "Inspect reports/target_candidates.csv.",
            "For each target below, verify: target_type == 'SINGLE PROTEIN',",
            "the organism is correct, and the UniProt accession in",
            "component_accessions is the intended protein (check it on",
            "uniprot.org before accepting it).",
            "Record the ChEMBL release you verified against.",
            "Only then rename this file to targets_confirmed.json."
        ],
        "chembl_release_verified": release,
        "verified_by": "<your name>",
        "verified_date": "<YYYY-MM-DD>",
        "targets": {
            "primary": {"target_chembl_id": None, "label": "KPC-2",
                        "uniprot_accession": None, "notes": ""},
            "transfer_eval": {"target_chembl_id": None, "label": "NDM-1",
                              "uniprot_accession": None, "notes": ""},
            "optional_classA_pool": []
        }
    }, indent=2))

    n_single = sum(1 for r in rows.values() if r["target_type"] == "SINGLE PROTEIN")
    print(f"\n{len(rows)} unique candidates ({n_single} SINGLE PROTEIN)")
    if n_malformed:
        print(f"skipped {n_malformed} malformed records without a valid target_chembl_id")
    print(f"wrote {out.relative_to(ROOT)}")
    print(f"wrote {template.relative_to(ROOT)}")
    print("\nNEXT: verify candidates by hand, then create "
          "config/targets_confirmed.json. Nothing downstream will run without it.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
