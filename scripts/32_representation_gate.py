#!/usr/bin/env python3
"""
Phase 4 — representation signal gate (D-068) + D-069 a-priori descriptor set.

A go/no-go **representation diagnostic** (NOT a hypothesis test): does a candidate
representation carry usable pIC50 signal, i.e. does a cheap model beat the trivial
mean predictor by a pre-registered margin? Run on the TRAINING POOL ONLY — train =
folds 1,2,3, validation = fold 4. **FOLD 0 (the D-064 fixed test set) is never
loaded or used** (asserted below). Imputation (train median) and StandardScaler
are fit on the TRAIN folds only (D-067b).

Pre-registration: reports/d068_gate_prereg.json (D-068). Pass criterion: the
better of {ridge, random forest} reduces validation RMSE by >= 5% relative to the
mean predictor, and neither is worse than the mean.

D-069: the candidate representation is the a-priori, convention-chosen,
data-independent descriptor subset {MolWt, MolLogP, TPSA, NumHDonors} (Lipinski
Ro5 + Veber), d = 4 = architecture F's n = 4 qubits, 0 trainable parameters. The
D-067a random projection is also evaluated, as the rejected historical reference.

No model from the hypothesis test is trained here. Outputs (data/processed/):
    bace1_representation_apriori4.npy         the 4 selected descriptor columns
    bace1_representation_apriori4.manifest.json
And reports/d068_representation_gate.{json,md}.

Usage: python -I -B scripts/32_representation_gate.py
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

import numpy as np  # noqa: E402

PROCESSED = ROOT / "data" / "processed"
REPORTS = ROOT / "reports"

APRIORI4 = ["MolWt", "MolLogP", "TPSA", "NumHDonors"]
TRAIN_FOLDS = [1, 2, 3]
VAL_FOLD = 4
TEST_FOLD = 0
THRESHOLD = 0.05
RF_TREES = 100
RF_SEED = 0


def _utcnow() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def fold_rows(fold_lists: dict, id2row: dict, folds: list[int]) -> np.ndarray:
    out = []
    for f in folds:
        out += [id2row[m] for m in fold_lists[str(f)]]
    return np.array(sorted(out), dtype=int)


def prep(Xtr: np.ndarray, Xva: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Train-fold median impute + z-score; statistics fit on TRAIN only."""
    Xtr = np.asarray(Xtr, dtype=np.float64); Xva = np.asarray(Xva, dtype=np.float64)
    med = np.nanmedian(Xtr, axis=0)
    med = np.where(np.isnan(med), 0.0, med)
    Xtr = np.where(np.isnan(Xtr), med, Xtr)
    Xva = np.where(np.isnan(Xva), med, Xva)
    mu = Xtr.mean(0); sd = Xtr.std(0); sd[sd == 0] = 1.0
    return (Xtr - mu) / sd, (Xva - mu) / sd


def rmse(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.sqrt(np.mean((np.asarray(a) - np.asarray(b)) ** 2)))


def probe_rmse(Xtr, Xva, ytr, yva) -> dict:
    """Ridge + RF validation RMSE on an already-prepped representation."""
    from sklearn.linear_model import Ridge
    from sklearn.ensemble import RandomForestRegressor
    r = Ridge(alpha=1.0).fit(Xtr, ytr)
    rf = RandomForestRegressor(n_estimators=RF_TREES, random_state=RF_SEED, n_jobs=2).fit(Xtr, ytr)
    return {"ridge": rmse(r.predict(Xva), yva), "rf": rmse(rf.predict(Xva), yva)}


def gate_decision(rmse_mean: float, probe: dict, threshold: float = THRESHOLD) -> dict:
    """Pass iff the better of the two models reduces RMSE by >= threshold vs mean,
    and neither model is worse than the mean."""
    best = min(probe["ridge"], probe["rf"])
    best_red = (rmse_mean - best) / rmse_mean
    neither_worse = (probe["ridge"] <= rmse_mean) and (probe["rf"] <= rmse_mean)
    passed = bool(best_red >= threshold and neither_worse)
    return {"rmse_mean": rmse_mean, "ridge": probe["ridge"], "rf": probe["rf"],
            "best_rmse": best, "best_relative_reduction": best_red,
            "neither_worse_than_mean": bool(neither_worse),
            "threshold": threshold, "passed": passed}


def select_apriori(desc: np.ndarray, names: list[str], selected: list[str]) -> tuple[np.ndarray, list[int]]:
    idx = [names.index(s) for s in selected]
    return desc[:, idx], idx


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
    import scipy.sparse as sp

    ds = pd.read_csv(args.dataset)
    ids = ds["molecule_chembl_id"].astype(str).tolist()
    id2row = {m: i for i, m in enumerate(ids)}
    y = ds["pIC50"].to_numpy(float)

    split = json.load(open(PROCESSED / "bace1_split.json"))
    fl = split["fold_id_lists"]
    tr = fold_rows(fl, id2row, TRAIN_FOLDS)
    va = fold_rows(fl, id2row, [VAL_FOLD])

    # HARD GUARD: fold 0 is never used.
    test0_ids = set(fl[str(TEST_FOLD)])
    used_ids = set(ds.iloc[np.concatenate([tr, va])]["molecule_chembl_id"].astype(str))
    if used_ids & test0_ids:
        raise SystemExit("FOLD 0 LEAK: the gate must never use the fixed test set")
    assert len(set(tr) & set(va)) == 0, "train/val overlap"

    names = json.load(open(PROCESSED / "bace1_features.manifest.json"))["descriptors"]["names"]
    desc = np.load(PROCESSED / "bace1_features_descriptors.npy").astype(np.float64)
    ecfp = sp.load_npz(PROCESSED / "bace1_features_ecfp4.npz").toarray().astype(np.float64)
    R = np.load(PROCESSED / "bace1_projection_2265to4.npz")["R"]

    ytr, yva = y[tr], y[va]
    rmse_mean = rmse(np.full(len(va), ytr.mean()), yva)

    # candidate (D-069): a-priori 4 descriptors
    ap4, ap4_idx = select_apriori(desc, names, APRIORI4)
    Xtr_c, Xva_c = prep(ap4[tr], ap4[va])
    probe_c = probe_rmse(Xtr_c, Xva_c, ytr, yva)
    gate_c = gate_decision(rmse_mean, probe_c)

    # rejected historical reference (D-067a): random projection of scaled-desc ⊕ ecfp
    d_tr, d_va = prep(desc[tr], desc[va])
    Xtr_rp = np.hstack([ecfp[tr], d_tr]) @ R
    Xva_rp = np.hstack([ecfp[va], d_va]) @ R
    probe_rp = probe_rmse(Xtr_rp, Xva_rp, ytr, yva)
    gate_rp = gate_decision(rmse_mean, probe_rp)

    # upper-reference: full 2265 (RF is the meaningful reference; ridge on standardized
    # sparse bits is ill-conditioned and reported as-is, not interpreted)
    Xtr_full = np.hstack([ecfp[tr], d_tr]); Xva_full = np.hstack([ecfp[va], d_va])
    probe_full = probe_rmse(Xtr_full, Xva_full, ytr, yva)

    # ---- freeze the new representation artifact (raw selected columns, unscaled) ----
    PROCESSED.mkdir(parents=True, exist_ok=True)
    art_path = PROCESSED / "bace1_representation_apriori4.npy"
    np.save(art_path, ap4.astype(np.float32))
    if art_path.stat().st_size > 50 * 1024 * 1024:
        art_path.unlink(); raise SystemExit("D-057 STOP: representation artifact > 50 MB")
    art_manifest = {
        "artifact": "BACE-1 D-069 a-priori representation (4 descriptors, raw/unscaled)",
        "generated_utc": _utcnow(),
        "descriptors": APRIORI4,
        "descriptor_indices_in_full_set": ap4_idx,
        "selection_basis": "Lipinski Rule of Five + Veber convention; NOT a performance search",
        "d": len(APRIORI4),
        "n_compounds": int(ap4.shape[0]),
        "dtype": "float32",
        "scaling": "NONE here; median-impute + StandardScaler fit WITHIN each training subsample (D-067b), Phase 5",
        "row_alignment": "row i aligns with row i of bace1_dataset.csv",
        "trainable_parameters": 0,
        "data_independent_selection": True,
        "file": art_path.name,
        "sha256": _sha256_file(art_path),
        "supersedes": "D-067a random projection (bace1_projection_2265to4.npz), which failed the D-068 gate",
    }
    (PROCESSED / "bace1_representation_apriori4.manifest.json").write_text(json.dumps(art_manifest, indent=2))

    # ---- gate report ----
    report = {
        "artifact": "D-068 representation signal gate — results",
        "generated_utc": _utcnow(),
        "prereg": "reports/d068_gate_prereg.json",
        "data": {"train_folds": TRAIN_FOLDS, "validation_fold": VAL_FOLD,
                 "fold0_used": False, "n_train": int(len(tr)), "n_val": int(len(va)),
                 "n_fold0_held_out": len(test0_ids)},
        "models": {"ridge": "Ridge(alpha=1.0)",
                   "rf": f"RandomForestRegressor(n_estimators={RF_TREES}, random_state={RF_SEED}, n_jobs=2)"},
        "mean_predictor_rmse": rmse_mean,
        "candidate_apriori4": {"descriptors": APRIORI4, **gate_c},
        "rejected_random_projection_D067a": {**gate_rp,
            "note": "historical reference; this is the method D-069 supersedes"},
        "upper_reference_full2265": {"ridge": probe_full["ridge"], "rf": probe_full["rf"],
            "note": "RF is the meaningful upper reference; ridge on standardized sparse ECFP bits is ill-conditioned and not interpreted"},
        "gate_outcome": "PASS" if gate_c["passed"] else "FAIL",
        "consequence": ("Phase 5/6 may proceed on the D-069 a-priori representation."
                        if gate_c["passed"] else
                        "Phase 5/6 do NOT start; representation returns to the owner (D-068)."),
        "no_hypothesis_test": True,
    }
    REPORTS.mkdir(parents=True, exist_ok=True)
    (REPORTS / "d068_representation_gate.json").write_text(json.dumps(report, indent=2))

    def pct(x): return f"{100*x:.2f}%"
    md = [
        "# D-068 — representation signal gate (results)",
        "",
        "_Generated by `scripts/32_representation_gate.py`. Representation diagnostic, "
        "NOT a hypothesis test. No model from the hypothesis test is trained. "
        "**Fold 0 (fixed test set) was not used.**_",
        "",
        f"- Train = folds {TRAIN_FOLDS} ({len(tr)} compounds); validation = fold {VAL_FOLD} "
        f"({len(va)} compounds); fold 0 held out ({len(test0_ids)} compounds, untouched).",
        f"- Models: Ridge(α=1.0), RandomForest({RF_TREES} trees, seed {RF_SEED}). "
        f"Imputation (train median) + StandardScaler fit on train folds only.",
        f"- Pass criterion (pre-registered): better of {{ridge, RF}} reduces validation RMSE "
        f"by ≥ {int(THRESHOLD*100)}% vs the mean predictor, neither worse than the mean.",
        "",
        "| representation | ridge RMSE | RF RMSE | best reduction vs mean | gate |",
        "|---|---|---|---|---|",
        f"| mean predictor | {rmse_mean:.4f} | {rmse_mean:.4f} | — | baseline |",
        f"| **a-priori 4 (D-069)** | {gate_c['ridge']:.4f} | {gate_c['rf']:.4f} | "
        f"**{pct(gate_c['best_relative_reduction'])}** | **{'PASS' if gate_c['passed'] else 'FAIL'}** |",
        f"| random projection (D-067a, rejected) | {gate_rp['ridge']:.4f} | {gate_rp['rf']:.4f} | "
        f"{pct(gate_rp['best_relative_reduction'])} | {'PASS' if gate_rp['passed'] else 'FAIL'} |",
        f"| full 2265 (RF upper ref.) | {probe_full['ridge']:.4f} | {probe_full['rf']:.4f} | "
        f"{pct((rmse_mean-min(probe_full['ridge'],probe_full['rf']))/rmse_mean)} | reference |",
        "",
        f"**Candidate a-priori-4 descriptors:** {', '.join(APRIORI4)} (Lipinski Ro5 + Veber).",
        f"**Gate outcome: {report['gate_outcome']}.** {report['consequence']}",
        "",
        "The D-067a random projection is kept as a historical record of the rejected method; "
        "it fails the gate (no better than the mean). The full-2265 RF reduction shows the data "
        "holds substantial signal; the ridge column on the full set is ill-conditioned "
        "(standardized sparse binary bits) and is not interpreted.",
    ]
    (REPORTS / "d068_representation_gate.md").write_text("\n".join(md) + "\n")

    print(f"train={len(tr)} val={len(va)} fold0_held_out={len(test0_ids)} (untouched)")
    print(f"mean RMSE {rmse_mean:.4f}")
    print(f"a-priori4: ridge {gate_c['ridge']:.4f} rf {gate_c['rf']:.4f} "
          f"best reduction {pct(gate_c['best_relative_reduction'])} -> {report['gate_outcome']}")
    print(f"random projection (rejected): ridge {gate_rp['ridge']:.4f} rf {gate_rp['rf']:.4f} "
          f"best reduction {pct(gate_rp['best_relative_reduction'])} -> "
          f"{'PASS' if gate_rp['passed'] else 'FAIL'}")
    print(f"full2265 (ref): ridge {probe_full['ridge']:.4f} rf {probe_full['rf']:.4f}")
    print(f"wrote artifact {art_path.name} + manifest + reports/d068_representation_gate.{{json,md}}")
    return 0 if gate_c["passed"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
