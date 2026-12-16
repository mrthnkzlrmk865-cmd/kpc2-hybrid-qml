#!/usr/bin/env python3
"""
Phase 4 — fixed Bemis-Murcko scaffold split for BACE-1 (D-064 materialization).

Per the D-064 freeze (reports/d064_metric_freeze.json, fixed_test_set): a
5-fold Bemis-Murcko scaffold split of the 8066 usable compounds via the frozen
src/preprocess.scaffold_split_indices (deterministic, scaffold-disjoint). The
TEST set is fold index 0; folds 1-4 are the training pool. The test set is
defined ONCE here and FROZEN: held constant across all n and all R=42 repeats
(D-050 item 4). Training subsamples are drawn ONLY from the training folds
(D-050 item 3), so no scaffold is ever shared between train and test.

Empty / ring-less Bemis-Murcko scaffolds
-----------------------------------------
standardize_frame stores "" for a molecule with no ring scaffold, which the CSV
round-trips to NaN. The frozen characterization script (07) groups these as a
single empty-string scaffold group via `.fillna("").astype(str)` — this is why
D-058 counted 2953 scaffolds (2952 ring scaffolds + 1 empty group).
scaffold_split_indices rejects blank labels on purpose (its T7f note: the caller
must decide what they mean). We therefore map the empty / missing scaffold to
the single non-blank sentinel "__NO_SCAFFOLD__": exactly one scaffold group,
identical in membership to 07's empty-string group. No real Murcko SMILES equals
that token, so there is no collision. This is the mechanical application of the
existing convention to the splitter's non-blank API — NOT a new scientific
decision and it changes no frozen rule.

Determinism: scaffold_split_indices depends only on the scaffold labels and
n_folds; its `seed` parameter is a documented no-op. Reproducibility comes from
the fixed scaffold set + n_folds + test_fold_index, not a seed.

Fetches nothing. No model is trained. Output (data/processed/):
    bace1_split.json            per-fold molecule_chembl_id lists, test fold,
                                training pool, fold sizes, scaffold coverage,
                                scaffold-leakage check, SHA-256 of the frozen
                                ordered test-set ID list.
    bace1_split.manifest.json   provenance + SHA-256 of bace1_split.json.

Usage: python -I -B scripts/40_split.py [--dataset <csv>]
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

from src.preprocess.standardize import scaffold_split_indices  # noqa: E402

PROCESSED = ROOT / "data" / "processed"

N_FOLDS = 5
TEST_FOLD_INDEX = 0
NO_SCAFFOLD = "__NO_SCAFFOLD__"


def _utcnow() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def prepare_scaffold_labels(scaffold_series) -> list[str]:
    """Map the `scaffold` column to non-blank labels for the frozen splitter.

    NaN / empty / whitespace-only -> the single sentinel NO_SCAFFOLD (one group,
    matching the frozen characterization's empty-string group). Every other value
    is passed through as its string form."""
    out = []
    for v in scaffold_series.tolist():
        s = "" if v is None else str(v)
        if s.strip() == "" or s == "nan":
            out.append(NO_SCAFFOLD)
        else:
            out.append(s)
    return out


def scaffold_leakage(folds: list[list[int]], scaffolds: list[str]) -> dict:
    """Check that no scaffold label appears in more than one fold."""
    fold_of = {}
    for fi, idxs in enumerate(folds):
        for i in idxs:
            fold_of.setdefault(i, fi)
    scaf_folds: dict[str, set] = {}
    for i, lab in enumerate(scaffolds):
        scaf_folds.setdefault(lab, set()).add(fold_of[i])
    leaked = {lab: sorted(fs) for lab, fs in scaf_folds.items() if len(fs) > 1}
    return {
        "leaked": bool(leaked),
        "n_scaffolds_in_multiple_folds": len(leaked),
        "examples": dict(list(leaked.items())[:5]),
    }


def fold_report(folds: list[list[int]], scaffolds: list[str]) -> dict:
    """Per-fold sizes and scaffold coverage."""
    rep = []
    for fi, idxs in enumerate(folds):
        labs = {scaffolds[i] for i in idxs}
        rep.append({
            "fold": fi,
            "n_compounds": len(idxs),
            "n_scaffolds": len(labs),
            "role": "test" if fi == TEST_FOLD_INDEX else "train_pool",
        })
    return {"folds": rep, "n_total": sum(len(f) for f in folds)}


def _sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def _sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default=str(PROCESSED / "bace1_dataset.csv"))
    args = ap.parse_args()

    ds = pd.read_csv(args.dataset)
    ids = ds["molecule_chembl_id"].astype(str).tolist()
    scaffolds = prepare_scaffold_labels(ds["scaffold"])

    folds = scaffold_split_indices(scaffolds, n_folds=N_FOLDS)
    assert sum(len(f) for f in folds) == len(ds), "fold indices do not partition the rows"
    assert len({i for f in folds for i in f}) == len(ds), "fold indices overlap or miss rows"

    leak = scaffold_leakage(folds, scaffolds)
    if leak["leaked"]:
        raise SystemExit(f"SCAFFOLD LEAKAGE: {leak['n_scaffolds_in_multiple_folds']} scaffolds "
                         f"span >1 fold; e.g. {leak['examples']}")

    rep = fold_report(folds, scaffolds)
    test_idx = folds[TEST_FOLD_INDEX]
    train_pool_idx = [i for fi, f in enumerate(folds) if fi != TEST_FOLD_INDEX for i in f]

    # Frozen ordered test-set ID list + its own hash (membership freeze).
    test_ids = [ids[i] for i in test_idx]
    test_ids_sha256 = _sha256_text("\n".join(test_ids))
    fold_id_lists = {str(fi): [ids[i] for i in f] for fi, f in enumerate(folds)}

    n_no_scaffold = sum(1 for s in scaffolds if s == NO_SCAFFOLD)

    out = {
        "artifact": "BACE-1 Phase-4 fixed scaffold split (D-064 materialization)",
        "dataset": pathlib.Path(args.dataset).name,
        "n_compounds": int(len(ds)),
        "n_folds": N_FOLDS,
        "test_fold_index": TEST_FOLD_INDEX,
        "splitter": "src/preprocess.scaffold_split_indices (frozen); seed is a documented no-op",
        "empty_scaffold_handling": {
            "sentinel": NO_SCAFFOLD,
            "n_compounds_no_scaffold": int(n_no_scaffold),
            "note": ("ring-less / empty Murcko scaffolds grouped as one, matching the frozen "
                     "characterization (07) empty-string group; D-058's 2953 = 2952 ring + 1 empty."),
        },
        "report": rep,
        "scaffold_leakage_check": leak,
        "fixed_test_set": {
            "n_test": len(test_idx),
            "molecule_chembl_ids": test_ids,
            "ordered_ids_sha256": test_ids_sha256,
            "invariance": "FROZEN: constant across all n and all R=42 repeats (D-050 item 4).",
        },
        "training_pool": {
            "n_train_pool": len(train_pool_idx),
            "folds_used": [fi for fi in range(N_FOLDS) if fi != TEST_FOLD_INDEX],
            "subsampling_rule": "subsamples drawn ONLY from the training pool (D-050 item 3).",
        },
        "fold_id_lists": fold_id_lists,
        "provenance": {
            "generated_utc": _utcnow(),
            "frozen_decision": "reports/d064_metric_freeze.json (fixed_test_set)",
            "no_model_trained": True,
        },
    }

    PROCESSED.mkdir(parents=True, exist_ok=True)
    split_path = PROCESSED / "bace1_split.json"
    split_path.write_text(json.dumps(out, indent=2))

    if split_path.stat().st_size > 50 * 1024 * 1024:
        split_path.unlink()
        raise SystemExit(f"D-057 STOP: {split_path.name} > 50 MB; ask owner")

    manifest = {
        "artifact": "BACE-1 Phase-4 split manifest",
        "generated_utc": _utcnow(),
        "file": split_path.name,
        "sha256": {split_path.name: _sha256_file(split_path)},
        "fixed_test_ordered_ids_sha256": test_ids_sha256,
        "dataset": pathlib.Path(args.dataset).name,
    }
    man_path = PROCESSED / "bace1_split.manifest.json"
    man_path.write_text(json.dumps(manifest, indent=2))

    print(f"n_compounds={len(ds)}  n_folds={N_FOLDS}  test_fold={TEST_FOLD_INDEX}")
    for f in rep["folds"]:
        print(f"  fold {f['fold']} [{f['role']}]: {f['n_compounds']} compounds, {f['n_scaffolds']} scaffolds")
    print(f"fixed test set: {len(test_idx)} compounds (sha256 {test_ids_sha256[:16]}...)")
    print(f"training pool: {len(train_pool_idx)} compounds (folds 1-4)")
    print(f"scaffold leakage: {'NONE' if not leak['leaked'] else 'DETECTED'}")
    print(f"no-scaffold compounds grouped as one: {n_no_scaffold}")
    print(f"wrote {split_path.relative_to(ROOT)} and {man_path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
