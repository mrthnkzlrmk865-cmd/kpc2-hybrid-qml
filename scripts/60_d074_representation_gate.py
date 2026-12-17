#!/usr/bin/env python3
"""
Phase 7 (D-074) — representation signal gate for the 8 a-priori descriptors.

Applies the SAME D-068 go/no-go representation diagnostic (NOT a hypothesis
test) used for the a-priori-4 set, now to the 8 a-priori descriptors named in
D-070:

    {MolWt, MolLogP, TPSA, NumHDonors}                 (the existing a-priori 4)
  + {NumHAcceptors, NumRotatableBonds,
     NumAromaticRings, FractionCSP3}                   (the 4 added for n=8)

The gate logic (prep, probe models, pass criterion) is IMPORTED verbatim from the
frozen `scripts/32_representation_gate.py`, so the n=8 gate is decided by exactly
the frozen rule. Run on the TRAINING POOL ONLY (train = folds 1,2,3; validation =
fold 4). FOLD 0 (the D-064 fixed test set) is never loaded or used (asserted).

Pass criterion (pre-registered, D-068): the better of {ridge, random forest}
reduces validation RMSE by >= 5% vs the mean predictor, neither worse than mean.

If the gate FAILS, the D-074 extension does NOT run (the owner is informed).

Outputs (data/processed/):
    bace1_representation_apriori8.npy            the 8 selected descriptor columns
    bace1_representation_apriori8.manifest.json
And reports/d074_representation_gate.{json,md}.

Usage: python -I -B scripts/60_d074_representation_gate.py
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import importlib.util
import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402

PROCESSED = ROOT / "data" / "processed"
REPORTS = ROOT / "reports"

APRIORI8 = ["MolWt", "MolLogP", "TPSA", "NumHDonors",
            "NumHAcceptors", "NumRotatableBonds", "NumAromaticRings", "FractionCSP3"]
TRAIN_FOLDS = [1, 2, 3]
VAL_FOLD = 4
TEST_FOLD = 0


def _load_frozen_gate():
    """Import the frozen D-068 gate module (filename starts with a digit)."""
    path = ROOT / "scripts" / "32_representation_gate.py"
    spec = importlib.util.spec_from_file_location("_frozen_gate32", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _utcnow() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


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
    import pandas as pd

    G = _load_frozen_gate()  # frozen prep / probe_rmse / gate_decision / select_apriori / rmse / fold_rows

    ds = pd.read_csv(args.dataset)
    ids = ds["molecule_chembl_id"].astype(str).tolist()
    id2row = {m: i for i, m in enumerate(ids)}
    y = ds["pIC50"].to_numpy(float)

    split = json.load(open(PROCESSED / "bace1_split.json"))
    fl = split["fold_id_lists"]
    tr = G.fold_rows(fl, id2row, TRAIN_FOLDS)
    va = G.fold_rows(fl, id2row, [VAL_FOLD])

    # HARD GUARD: fold 0 is never used.
    test0_ids = set(fl[str(TEST_FOLD)])
    used_ids = set(ds.iloc[np.concatenate([tr, va])]["molecule_chembl_id"].astype(str))
    if used_ids & test0_ids:
        raise SystemExit("FOLD 0 LEAK: the gate must never use the fixed test set")
    assert len(set(tr) & set(va)) == 0, "train/val overlap"

    names = json.load(open(PROCESSED / "bace1_features.manifest.json"))["descriptors"]["names"]
    desc = np.load(PROCESSED / "bace1_features_descriptors.npy").astype(np.float64)

    ytr, yva = y[tr], y[va]
    rmse_mean = G.rmse(np.full(len(va), ytr.mean()), yva)

    # candidate (D-074): a-priori 8 descriptors
    ap8, ap8_idx = G.select_apriori(desc, names, APRIORI8)
    Xtr_c, Xva_c = G.prep(ap8[tr], ap8[va])
    probe_c = G.probe_rmse(Xtr_c, Xva_c, ytr, yva)
    gate_c = G.gate_decision(rmse_mean, probe_c)

    # the frozen a-priori-4 result, re-derived here as the comparison reference
    ap4, _ = G.select_apriori(desc, names, APRIORI8[:4])
    Xtr4, Xva4 = G.prep(ap4[tr], ap4[va])
    probe4 = G.probe_rmse(Xtr4, Xva4, ytr, yva)
    gate4 = G.gate_decision(rmse_mean, probe4)

    # ---- freeze the new representation artifact (raw selected columns, unscaled) ----
    PROCESSED.mkdir(parents=True, exist_ok=True)
    art_path = PROCESSED / "bace1_representation_apriori8.npy"
    np.save(art_path, ap8.astype(np.float32))
    if art_path.stat().st_size > 50 * 1024 * 1024:
        art_path.unlink(); raise SystemExit("D-057 STOP: representation artifact > 50 MB")
    art_manifest = {
        "artifact": "BACE-1 D-074 a-priori representation (8 descriptors, raw/unscaled)",
        "generated_utc": _utcnow(),
        "descriptors": APRIORI8,
        "descriptor_indices_in_full_set": ap8_idx,
        "selection_basis": "D-070 named set: a-priori 4 (Lipinski Ro5 + Veber) + "
                           "{NumHAcceptors, NumRotatableBonds, NumAromaticRings, FractionCSP3}; "
                           "convention-chosen, data-independent; NOT a performance search",
        "d": len(APRIORI8),
        "n_compounds": int(ap8.shape[0]),
        "dtype": "float32",
        "scaling": "NONE here; median-impute + StandardScaler fit WITHIN each training subsample (D-067b)",
        "row_alignment": "row i aligns with row i of bace1_dataset.csv",
        "trainable_parameters": 0,
        "data_independent_selection": True,
        "file": art_path.name,
        "sha256": _sha256_file(art_path),
        "extends": "bace1_representation_apriori4.npy (D-069); n=4 columns are the first 4 here",
    }
    (PROCESSED / "bace1_representation_apriori8.manifest.json").write_text(json.dumps(art_manifest, indent=2))

    report = {
        "artifact": "D-074 representation signal gate (8 a-priori descriptors) — results",
        "generated_utc": _utcnow(),
        "decision": "D-074 (NEW owner-approved decision; the D-070 trigger was NOT met)",
        "prereg": "reports/d074_prereg.json",
        "gate_rule": "D-068 (imported verbatim from scripts/32_representation_gate.py)",
        "data": {"train_folds": TRAIN_FOLDS, "validation_fold": VAL_FOLD,
                 "fold0_used": False, "n_train": int(len(tr)), "n_val": int(len(va)),
                 "n_fold0_held_out": len(test0_ids)},
        "models": {"ridge": "Ridge(alpha=1.0)",
                   "rf": f"RandomForestRegressor(n_estimators={G.RF_TREES}, random_state={G.RF_SEED}, n_jobs=2)"},
        "mean_predictor_rmse": rmse_mean,
        "candidate_apriori8": {"descriptors": APRIORI8, **gate_c},
        "reference_apriori4": {"descriptors": APRIORI8[:4], **gate4},
        "gate_outcome": "PASS" if gate_c["passed"] else "FAIL",
        "consequence": ("The D-074 n=8 extension may run on this representation."
                        if gate_c["passed"] else
                        "The D-074 extension does NOT run; representation returns to the owner (D-068)."),
        "no_hypothesis_test": True,
    }
    REPORTS.mkdir(parents=True, exist_ok=True)
    (REPORTS / "d074_representation_gate.json").write_text(json.dumps(report, indent=2))

    def pct(x): return f"{100*x:.2f}%"
    md = [
        "# D-074 — representation signal gate (8 a-priori descriptors)",
        "",
        "_Generated by `scripts/60_d074_representation_gate.py`. Representation diagnostic, "
        "NOT a hypothesis test. Gate rule imported verbatim from the frozen D-068 gate "
        "(`scripts/32_representation_gate.py`). **Fold 0 (fixed test set) was not used.**_",
        "",
        f"- Train = folds {TRAIN_FOLDS} ({len(tr)} compounds); validation = fold {VAL_FOLD} "
        f"({len(va)} compounds); fold 0 held out ({len(test0_ids)} compounds, untouched).",
        f"- Pass criterion (pre-registered, D-068): better of {{ridge, RF}} reduces validation "
        f"RMSE by >= 5% vs the mean predictor, neither worse than the mean.",
        "",
        "| representation | ridge RMSE | RF RMSE | best reduction vs mean | gate |",
        "|---|---|---|---|---|",
        f"| mean predictor | {rmse_mean:.4f} | {rmse_mean:.4f} | - | baseline |",
        f"| a-priori 4 (D-069, reference) | {gate4['ridge']:.4f} | {gate4['rf']:.4f} | "
        f"{pct(gate4['best_relative_reduction'])} | {'PASS' if gate4['passed'] else 'FAIL'} |",
        f"| **a-priori 8 (D-074)** | {gate_c['ridge']:.4f} | {gate_c['rf']:.4f} | "
        f"**{pct(gate_c['best_relative_reduction'])}** | **{'PASS' if gate_c['passed'] else 'FAIL'}** |",
        "",
        f"**Candidate a-priori-8 descriptors:** {', '.join(APRIORI8)}.",
        f"**Gate outcome: {report['gate_outcome']}.** {report['consequence']}",
    ]
    (REPORTS / "d074_representation_gate.md").write_text("\n".join(md) + "\n")

    print(f"train={len(tr)} val={len(va)} fold0_held_out={len(test0_ids)} (untouched)")
    print(f"mean RMSE {rmse_mean:.4f}")
    print(f"a-priori4 (ref): ridge {gate4['ridge']:.4f} rf {gate4['rf']:.4f} "
          f"best reduction {pct(gate4['best_relative_reduction'])} -> {'PASS' if gate4['passed'] else 'FAIL'}")
    print(f"a-priori8 (D-074): ridge {gate_c['ridge']:.4f} rf {gate_c['rf']:.4f} "
          f"best reduction {pct(gate_c['best_relative_reduction'])} -> {report['gate_outcome']}")
    print(f"wrote artifact {art_path.name} + manifest + reports/d074_representation_gate.{{json,md}}")
    return 0 if gate_c["passed"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
