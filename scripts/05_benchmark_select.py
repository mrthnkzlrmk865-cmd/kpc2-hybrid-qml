#!/usr/bin/env python3
"""
Apply the PRE-REGISTERED D-049 benchmark target-selection rule.

This implements the rule fixed in docs/SCIENTIFIC_DECISIONS.md (D-049):

  * qualify:  unique usable IC50 compounds >= MIN_COMPOUNDS (300, the `>= 300`
              band of the D-005 rule);
  * select:   among qualifiers, the HIGHEST unique usable count;
  * tie-break: the LOWEST ChEMBL target ID, by the integer after "CHEMBL".
  * if nothing qualifies, select NONE and escalate (no sub-threshold target is
    used, and the rule is not loosened here).

The selection is mechanical: given the per-candidate feasibility JSONs produced
by scripts/03_feasibility_d005.py, the choice is deterministic and leaves no
post-hoc discretion. The rule is committed before any real candidate count is
queried; this script only applies it.

It does NOT fetch anything and does NOT recompute counts. It reads the audited
counts that 03_feasibility_d005.py already wrote.

Usage:
    python -I -B scripts/05_benchmark_select.py \
        --candidates reports/d005_feasibility_benchmark_*.json \
        [--endpoint IC50] [--min-compounds 300]
"""

from __future__ import annotations

import argparse
import glob
import json
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parent.parent
REPORTS = ROOT / "reports"

MIN_COMPOUNDS = 300          # D-005 `>= 300` band
ENDPOINT = "IC50"            # D-006 primary endpoint; endpoints are not pooled

_CHEMBL_NUM = re.compile(r"^CHEMBL(\d+)$")


def chembl_sort_key(target_id: str) -> int:
    """Integer after the CHEMBL prefix, for the deterministic tie-break.
    A malformed id raises ValueError rather than silently sorting wrong."""
    m = _CHEMBL_NUM.match(target_id or "")
    if not m:
        raise ValueError(f"not a CHEMBL target id: {target_id!r}")
    return int(m.group(1))


def _candidate_from_json(doc: dict, source: str) -> dict:
    """Pull exactly the fields the rule needs out of a 03_feasibility JSON."""
    prov = doc.get("activity_provenance") or {}
    params = prov.get("params") or {}
    target_id = params.get("target_chembl_id")
    count = doc.get("n_unique_usable_compounds")
    endpoint = doc.get("endpoint")
    if target_id is None or count is None or endpoint is None:
        raise ValueError(
            f"{source}: feasibility JSON missing target_chembl_id / "
            f"n_unique_usable_compounds / endpoint")
    return {
        "source": source,
        "target_chembl_id": target_id,
        "endpoint": endpoint,
        "n_unique_usable_compounds": int(count),
        "chembl_release": doc.get("chembl_release_activity"),
        "activity_file": doc.get("activity_file"),
    }


def select_benchmark(candidates: list[dict], *, min_compounds: int = MIN_COMPOUNDS,
                     endpoint: str = ENDPOINT) -> dict:
    """Pure, deterministic application of the D-049 rule.

    `candidates` is a list of dicts each with at least `target_chembl_id` and
    `n_unique_usable_compounds` (and `endpoint`). Returns a decision dict.
    Raises ValueError on mixed endpoints or duplicate target ids, so the rule
    never silently averages over the wrong thing.
    """
    for c in candidates:
        if c["endpoint"] != endpoint:
            raise ValueError(
                f"candidate {c.get('target_chembl_id')} has endpoint "
                f"{c['endpoint']!r}, expected {endpoint!r}; endpoints are not "
                f"pooled (D-006)")
    ids = [c["target_chembl_id"] for c in candidates]
    if len(set(ids)) != len(ids):
        raise ValueError(f"duplicate target ids in candidate set: {ids}")

    # Rank deterministically: highest count first, then lowest CHEMBL id.
    ranked = sorted(
        candidates,
        key=lambda c: (-c["n_unique_usable_compounds"],
                       chembl_sort_key(c["target_chembl_id"])),
    )
    qualifiers = [c for c in ranked if c["n_unique_usable_compounds"] >= min_compounds]
    selected = qualifiers[0] if qualifiers else None

    return {
        "rule": "D-049",
        "endpoint": endpoint,
        "min_compounds": min_compounds,
        "n_candidates": len(candidates),
        "n_qualifiers": len(qualifiers),
        "selected_target_chembl_id": selected["target_chembl_id"] if selected else None,
        "selected_count": selected["n_unique_usable_compounds"] if selected else None,
        "qualified": selected is not None,
        "escalate_to_owner": selected is None,
        "ranking": ranked,
    }


def load_candidates(paths: list[pathlib.Path]) -> list[dict]:
    out = []
    for p in paths:
        doc = json.loads(pathlib.Path(p).read_text())
        out.append(_candidate_from_json(doc, source=str(pathlib.Path(p).name)))
    return out


def write_reports(decision: dict) -> list[pathlib.Path]:
    REPORTS.mkdir(parents=True, exist_ok=True)
    jpath = REPORTS / "d005_benchmark_selection.json"
    jpath.write_text(json.dumps(decision, indent=2))

    lines = [
        "# D-049 benchmark target selection (pre-registered rule applied)",
        "",
        "Rule fixed in `docs/SCIENTIFIC_DECISIONS.md` (D-049) **before** any "
        "count was queried. Applied here mechanically. This selects a "
        "**methods benchmark** target; it is **not** a KPC-2 result and does "
        "not affect D-045.",
        "",
        f"- Endpoint (not pooled, D-006): **{decision['endpoint']}**",
        f"- Qualifying threshold: **>= {decision['min_compounds']}** unique "
        f"usable compounds (D-005 band)",
        f"- Selection: highest count; tie-break lowest CHEMBL id",
        f"- Candidates evaluated: {decision['n_candidates']}; "
        f"qualifiers: {decision['n_qualifiers']}",
        "",
        "## Ranking (deterministic)",
        "",
        "| rank | target | unique usable compounds | qualifies (>= "
        f"{decision['min_compounds']}) | ChEMBL release | source |",
        "|---:|---|---:|:---:|---|---|",
    ]
    for i, c in enumerate(decision["ranking"], 1):
        q = "yes" if c["n_unique_usable_compounds"] >= decision["min_compounds"] else "no"
        lines.append(
            f"| {i} | `{c['target_chembl_id']}` | "
            f"{c['n_unique_usable_compounds']} | {q} | "
            f"{c.get('chembl_release') or '—'} | {c.get('source') or '—'} |")
    lines += ["", "## Decision", ""]
    if decision["qualified"]:
        lines.append(
            f"- **Selected benchmark target: `{decision['selected_target_chembl_id']}`** "
            f"({decision['selected_count']} unique usable {decision['endpoint']} "
            f"compounds).")
        lines.append("- This unblocks the Phase 2+ benchmark pipeline (D-050 "
                     "low-data protocol). It is a methods benchmark only.")
    else:
        lines.append(
            "- **No candidate reached the threshold.** Per D-049, no "
            "sub-threshold target is used and the rule is not loosened here; "
            "the choice is escalated to the owner.")
    lines.append("")
    mpath = REPORTS / "d005_benchmark_selection.md"
    mpath.write_text("\n".join(lines))
    return [jpath, mpath]


def main() -> int:
    ap = argparse.ArgumentParser(description="Apply the D-049 benchmark selection rule.")
    ap.add_argument("--candidates", nargs="+", required=True,
                    help="feasibility JSON files written by 03_feasibility_d005.py "
                         "(globs allowed)")
    ap.add_argument("--endpoint", default=ENDPOINT)
    ap.add_argument("--min-compounds", type=int, default=MIN_COMPOUNDS)
    ap.add_argument("--no-reports", action="store_true")
    args = ap.parse_args()

    paths: list[pathlib.Path] = []
    for pat in args.candidates:
        hits = [pathlib.Path(p) for p in glob.glob(pat)]
        paths.extend(hits if hits else [pathlib.Path(pat)])
    paths = sorted(set(paths))
    if not paths:
        raise SystemExit("ERROR: no candidate feasibility JSONs given")

    candidates = load_candidates(paths)
    decision = select_benchmark(candidates, min_compounds=args.min_compounds,
                                endpoint=args.endpoint)
    print(json.dumps({k: v for k, v in decision.items() if k != "ranking"}, indent=2))
    print("ranking:")
    for i, c in enumerate(decision["ranking"], 1):
        print(f"  {i}. {c['target_chembl_id']}: "
              f"{c['n_unique_usable_compounds']} compounds")
    if not args.no_reports:
        for p in write_reports(decision):
            print(f"wrote {p.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
