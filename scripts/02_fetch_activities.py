"""
Phase 1.2 — Probe the activity schema, then retrieve activity records.

ORDER OF OPERATIONS IS DELIBERATE
---------------------------------
Step 1 probes the live `activity` schema and writes the observed field names to
reports/activity_schema.json. Step 2 only then retrieves records.

The roadmap's proposed filter on `assay_confidence_score` must NOT be applied
on faith: that field name may not exist on the activity endpoint. In current
ChEMBL versions the per-activity confidence field is usually
`confidence_score` on the *assay* endpoint, while the activity endpoint
exposes `assay_chembl_id`, `pchembl_value`, `data_validity_comment`,
`activity_comment`, `standard_relation`, `standard_units`, `standard_type`
and `standard_value`. Which of these are present is determined empirically
here and recorded, so the filter written in Phase 2 refers to real fields.

IC50 and Ki are retrieved into SEPARATE files and never merged. They are
different experimental quantities; pooling them into one regression target
would silently redefine the endpoint.

Run:  python3 scripts/02_fetch_activities.py --endpoint IC50
      python3 scripts/02_fetch_activities.py --endpoint Ki
"""
from __future__ import annotations

import argparse
import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.chembl.client import (  # noqa: E402
    ChemblClient, ChemblPolicyError, ChemblUnavailableError,
)

ROOT = pathlib.Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
REPORTS = ROOT / "reports"
CONFIG = ROOT / "config" / "targets_confirmed.json"


def load_confirmed() -> dict:
    if not CONFIG.exists():
        print(f"ERROR: {CONFIG.relative_to(ROOT)} does not exist.\n"
              "Run scripts/01_discover_targets.py, verify the candidates by "
              "hand, and create the confirmed-targets file first. This script "
              "will not guess a target ID.", file=sys.stderr)
        raise SystemExit(2)
    cfg = json.loads(CONFIG.read_text())
    targets = cfg.get("targets") if isinstance(cfg, dict) else None
    if not isinstance(targets, dict):
        print(f"ERROR: 'targets' in {CONFIG.name} must be a dict of target entries, got "
              f"{type(targets).__name__}.", file=sys.stderr)
        raise SystemExit(2)
    # primary is required by the project contract, whichever target is selected.
    _require_target_entry(targets, "primary")
    return cfg


def _fail(message: str) -> None:
    print(f"ERROR: {message}", file=sys.stderr)
    raise SystemExit(2)


def _require_target_entry(targets: dict, key: str) -> dict:
    """
    Return targets[key] after checking that it exists, is a dict and has a
    target_chembl_id that is a non-empty string without surrounding whitespace.
    Exits with code 2 otherwise. The ID is never normalised and no other target
    is ever substituted.
    """
    if key not in targets:
        _fail(f"targets.{key} is missing: --target {key!r} is not a key under 'targets' in "
              f"{CONFIG.name} (available: {', '.join(map(repr, targets)) or 'none'}).")
    entry = targets[key]
    if not isinstance(entry, dict):
        _fail(f"targets.{key} must be a dict with a target_chembl_id, got "
              f"{type(entry).__name__}.")
    tid = entry.get("target_chembl_id")
    if not isinstance(tid, str) or not tid or tid != tid.strip():
        _fail(f"targets.{key}.target_chembl_id must be a non-empty string without "
              f"surrounding whitespace (got {tid!r}). Fill in a verified ChEMBL target ID "
              f"before retrieving data; no other target is substituted.")
    return entry


# Characters no label may contain: path separators (POSIX and Windows) and the other
# characters Windows forbids in file names. Control characters are rejected separately.
_LABEL_FORBIDDEN = set('/\\<>:"|?*')


def resolve_label(entry: dict, key: str) -> str:
    """
    The label used for display and raw artifact names: entry["label"] if present,
    else the target key (the existing fallback). Either way it must be a non-empty
    string without surrounding whitespace, path separators, Windows-invalid or
    control characters, and not "." or "..", so it is a single portable file-name
    component. Exits with code 2 otherwise; a bad label is never rewritten.
    """
    field = (f"targets.{key}.label" if "label" in entry
             else f"targets.{key}.label (absent, so the target key {key!r} is used)")
    label = entry.get("label", key)
    if not isinstance(label, str) or not label or label != label.strip():
        _fail(f"{field} must be a non-empty string without surrounding whitespace "
              f"(got {label!r}).")
    bad = sorted({c for c in label if c in _LABEL_FORBIDDEN or ord(c) < 32 or ord(c) == 127})
    if bad or label in (".", ".."):
        _fail(f"{field} must be a single file-name component: no path separators, "
              f"Windows-invalid or control characters, and not '.' or '..' "
              f"(got {label!r}{', offending: ' + repr(bad) if bad else ''}).")
    return label


def select_target(cfg: dict, key: str) -> dict:
    """The entry selected by --target, validated like primary (exit 2 if invalid)."""
    return _require_target_entry(cfg["targets"], key)  # targets checked by load_confirmed()


def probe(client: ChemblClient, target_id: str, endpoint_type: str) -> dict:
    """Record the activity-endpoint schema and the assay-endpoint schema."""
    REPORTS.mkdir(parents=True, exist_ok=True)
    out: dict = {}

    print("--- probing activity schema ---")
    out["activity"] = client.probe_schema(
        "activity",
        {"target_chembl_id": target_id, "standard_type": endpoint_type},
        n=3,
    )
    fields = out["activity"]["fields"]
    print(f"  collection key: {out['activity']['collection_key']}")
    print(f"  {len(fields)} fields observed")
    for name in sorted(fields):
        print(f"    {name}: {fields[name]}")

    print("\n--- probing assay schema (for the real confidence field) ---")
    example = out["activity"].get("example_record") or {}
    assay_id = example.get("assay_chembl_id")
    if assay_id:
        out["assay"] = client.probe_schema("assay", {"assay_chembl_id": assay_id}, n=1)
        print(f"  assay fields: {sorted(out['assay']['fields'])}")
    else:
        out["assay"] = {"note": "no assay_chembl_id present on the sampled "
                                "activity records; locate the confidence field "
                                "manually before filtering"}
        print("  WARNING: no assay_chembl_id on sampled records")

    # Explicitly flag whether the roadmap's assumed field exists.
    out["roadmap_field_check"] = {
        "assay_confidence_score_on_activity": "assay_confidence_score" in fields,
        "confidence_score_on_assay": "confidence_score" in (
            out.get("assay", {}).get("fields", {}) or {}),
        "note": "Filter on whichever of these is True. Do not filter on a "
                "field reported False here.",
    }
    print(f"\n  roadmap field check: {out['roadmap_field_check']}")

    path = REPORTS / f"activity_schema_{endpoint_type}.json"
    path.write_text(json.dumps(out, indent=2, default=str))
    print(f"\nwrote {path.relative_to(ROOT)}")
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--endpoint", default="IC50", choices=["IC50", "Ki", "Kd"],
                    help="activity endpoint; retrieved into its own file")
    ap.add_argument("--target", default="primary",
                    help="key under 'targets' in config/targets_confirmed.json")
    ap.add_argument("--probe-only", action="store_true")
    args = ap.parse_args()

    cfg = load_confirmed()
    entry = select_target(cfg, args.target)
    target_id = entry["target_chembl_id"]
    label = resolve_label(entry, args.target)  # validated before any client exists
    print(f"target: {label} ({target_id}), endpoint: {args.endpoint}")
    print(f"confirmed against ChEMBL release: "
          f"{cfg.get('chembl_release_verified')!r}\n")

    client = ChemblClient()
    try:
        probe(client, target_id, args.endpoint)
        if args.probe_only:
            return 0

        # NOTE: no confidence filter is applied at retrieval time. Retrieve
        # broadly, then filter in Phase 2 with a full audit trail, so that the
        # effect of every filter is measurable and reversible.
        print("\n--- retrieving activities (unfiltered except standard_type) ---")
        path, prov = client.fetch_to_raw(
            "activity",
            {"target_chembl_id": target_id, "standard_type": args.endpoint},
            RAW / "activities",
            label=f"{label}_{args.endpoint}",  # label has no path separators
            page_size=1000,
        )
        print(f"  retrieved {prov.n_records} records "
              f"(API reported total_count={prov.total_count_reported})")
        print(f"  wrote {path.relative_to(ROOT)}")
        print(f"  wrote provenance sidecar alongside it")
        if prov.n_records == 0:
            print("\n  ZERO records. Do not proceed to modelling. Re-examine "
                  "the target ID and endpoint before changing the research "
                  "question.")
    except ChemblPolicyError as exc:
        print(f"\nBLOCKED: {exc}", file=sys.stderr)
        return 2
    except ChemblUnavailableError as exc:
        print(f"\nUNAVAILABLE: {exc}", file=sys.stderr)
        return 3
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
