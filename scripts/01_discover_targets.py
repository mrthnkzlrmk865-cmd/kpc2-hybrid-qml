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

# Full-text target search. The plain "target" list endpoint (/target.json) does not
# apply `q`: it returns the same unfiltered target list for every term, so each
# "search" would silently retrieve identical records. /target/search.json applies q.
SEARCH_ENDPOINT = "target/search"

# Every search retrieves at most MAX_RECORDS records, PAGE_SIZE per page. The cap is
# deliberate; reports/target_search_audit.csv records, per search, whether the API's
# reported total shows that the cap (or anything else) left records unexamined, and
# every page's reported total with whether those per-page values agree.
PAGE_SIZE = 100
MAX_RECORDS = 200
AUDIT_FIELDS = ["search_term", "page_size", "max_records", "n_records",
                "total_count_reported", "completeness_status",
                "page_count", "page_total_observations", "page_total_consistency"]


def _valid_total(value: object) -> bool:
    return isinstance(value, int) and not isinstance(value, bool) and value >= 0


def completeness_status(n_records: int, total: object, max_records: int) -> str:
    """
    Conservative completeness class for one search. Only a valid API total (a
    non-negative int, not bool) equal to the retrieved count is a COUNT_MATCH.
    TOTAL_UNREPORTED means the pages ran out below the cap but no valid API total
    could confirm the count: it does not prove completeness.
    """
    cap_reached = n_records >= max_records
    if _valid_total(total):
        if total == n_records:
            return "COUNT_MATCH"
        if total > n_records:
            return "TRUNCATED_AT_LIMIT" if cap_reached else "INCOMPLETE_COUNT_MISMATCH"
        return "COUNT_MISMATCH"
    return "CAP_REACHED_COUNT_UNKNOWN" if cap_reached else "TOTAL_UNREPORTED"


def page_total_consistency(observations: list) -> str:
    """
    Agreement of the per-page total_count values (prov.total_count_observations).
    Only valid totals (non-negative int, not bool) are compared; absent, null and
    invalid values are never coerced. Informational only: it changes neither the
    completeness status nor which records are kept.
    """
    if not observations:
        return "NO_OBSERVATIONS"
    if len(observations) == 1:
        return "SINGLE_PAGE"
    valid = [o["total_count"] for o in observations
             if isinstance(o, dict) and o.get("total_count_present")
             and _valid_total(o.get("total_count"))]
    if len(set(valid)) > 1:
        return "INCONSISTENT"
    if not valid:
        return "UNREPORTED"
    return "PARTIAL" if len(valid) < len(observations) else "CONSISTENT"


def _page_values(observations: list) -> str:
    return ", ".join(
        f"page {o.get('page')}: "
        + (repr(o.get("total_count")) if o.get("total_count_present") else "absent")
        for o in observations)


def report_page_consistency(term: str, observations: list, consistency: str) -> None:
    if consistency == "INCONSISTENT":
        print(f"  WARNING: search {term!r}: the API reported different total_count values on "
              f"different pages ({_page_values(observations)}); total_count_reported keeps the "
              f"first non-null page value")
    elif consistency == "PARTIAL":
        print(f"  NOTE: search {term!r}: only some pages reported a valid total_count "
              f"({_page_values(observations)}); cross-page consistency could not be verified")


def report_completeness(term: str, n: int, total: object, status: str) -> None:
    if status == "TRUNCATED_AT_LIMIT":
        print(f"  WARNING: search {term!r} was truncated at the {MAX_RECORDS}-record cap: "
              f"the API reported {total} records, {n} were retrieved and examined")
    elif status == "INCOMPLETE_COUNT_MISMATCH":
        print(f"  WARNING: search {term!r}: the API reported {total} records but only {n} "
              f"were retrieved, below the {MAX_RECORDS}-record cap; results are incomplete")
    elif status == "COUNT_MISMATCH":
        print(f"  WARNING: search {term!r}: {n} records were retrieved but the API reported "
              f"only {total}; the counts disagree")
    elif status == "CAP_REACHED_COUNT_UNKNOWN":
        print(f"  WARNING: search {term!r} reached the {MAX_RECORDS}-record cap and the API "
              f"total is missing or invalid ({total!r}); results may be truncated")
    elif status == "TOTAL_UNREPORTED":
        print(f"  NOTE: search {term!r}: {n} records, below the cap, but the API total is "
              f"missing or invalid ({total!r}); completeness is not independently verified")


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
    audit: list[dict] = []

    for term in SEARCH_TERMS:
        print(f"\n--- search: {term!r} ---")
        try:
            path, prov = client.fetch_to_raw(
                SEARCH_ENDPOINT, {"q": term}, RAW,
                label=f"target_search_{term.replace(' ', '_').replace('/', '-')}",
                page_size=PAGE_SIZE, max_records=MAX_RECORDS,
            )
        except ChemblPolicyError as exc:
            print(f"BLOCKED: {exc}")
            return 2
        except ChemblUnavailableError as exc:
            print(f"UNAVAILABLE: {exc}")
            return 3

        records = json.loads(path.read_text())
        print(f"  {len(records)} records -> {path.relative_to(ROOT)}")
        status = completeness_status(prov.n_records, prov.total_count_reported, MAX_RECORDS)
        report_completeness(term, prov.n_records, prov.total_count_reported, status)
        observations = prov.total_count_observations
        consistency = page_total_consistency(observations)
        report_page_consistency(term, observations, consistency)
        audit.append({"search_term": term, "page_size": PAGE_SIZE, "max_records": MAX_RECORDS,
                      "n_records": prov.n_records,
                      "total_count_reported": prov.total_count_reported,
                      "completeness_status": status,
                      "page_count": len(observations),
                      "page_total_observations": json.dumps(observations, separators=(",", ":")),
                      "page_total_consistency": consistency})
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

    # Every search completed (failures returned above), so the audit is complete.
    REPORTS.mkdir(parents=True, exist_ok=True)
    audit_path = REPORTS / "target_search_audit.csv"
    with audit_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=AUDIT_FIELDS)
        w.writeheader()
        w.writerows(audit)
    statuses = [a["completeness_status"] for a in audit]
    print(f"\nsearch completeness: " + ", ".join(
        f"{statuses.count(s)} {s}" for s in dict.fromkeys(statuses)))
    print(f"wrote {audit_path.relative_to(ROOT)}")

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
