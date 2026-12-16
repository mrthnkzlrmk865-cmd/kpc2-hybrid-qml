#!/usr/bin/env python3
"""
Phase 5 — classical baselines under the FROZEN D-071 training protocol.

Runs, on the D-069 a-priori-4 representation:
  * the parameter-matched classical CONTROL (25 trainable params, tanh/tanh
    block + shared readout; src/classical/mlp.py), trained with the frozen
    D-071 protocol (Adam lr=1e-2, full-batch, max 3000 epochs, 20% inner-val
    early stopping patience 200, best-weight restore), and
  * two reference models for context: Ridge(alpha=1) and
    RandomForest(100 trees).

Protocol (all FROZEN before this script ran; see reports/d071_training_protocol.json):
  - D-050 training-size grid n = 25, 50, 100, 200, 400, and the full pool;
    sizes above the pool are skipped and logged (none here).
  - D-066: R = 45 repeats per n.
  - D-050 item 3: subsamples drawn ONLY from the training pool (folds 1-4),
    which is scaffold-disjoint from fold 0 (asserted). A random subsample of
    the pool is therefore scaffold-respecting by construction.
  - D-064: the FIXED TEST SET is scaffold fold 0 (1614 compounds), constant
    across all n and all repeats. This phase MAY evaluate on fold 0 (D-064
    froze it as the primary evaluation set) but NO hyperparameter is selected
    by looking at fold 0 — the protocol is fixed and early stopping uses only
    an inner split of each training subsample.
  - D-067b: median-impute + StandardScaler fit WITHIN each training subsample,
    applied unchanged to the fixed test set.
  - Seeds (D-064/D-071): subsample draw seed = 20260116 + 1000*k + r;
    model-init + inner-split seed = 20260201 + 1000*k + r.
  - D-071 validity gate: at the largest size, train the control on folds 1,2,3
    and evaluate on fold 4 (the D-068 split); require validation RMSE <= 1.2142
    (ridge floor). Reported; a failure marks that configuration under-trained.

The HYBRID arm is NOT trained here and D-064's paired Wilcoxon test is NOT run
(Phase 6). This script trains the classical arm and references only.

Outputs (reports/):
  d071_classical_baselines.json   full rows + per-n aggregates + gate + provenance
  d071_classical_baselines.md     human-readable summary
  d071_classical_baselines.manifest.sha256

Run: OMP_NUM_THREADS=1 python -I -B scripts/50_classical_baselines.py
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.classical import mlp  # noqa: E402

PROCESSED = ROOT / "data" / "processed"
REPORTS = ROOT / "reports"

# ---- frozen protocol constants (D-050 / D-064 / D-066 / D-071) ----
N_GRID_FIXED = [25, 50, 100, 200, 400]          # + full pool, appended at runtime
R_REPEATS = 45                                   # D-066
SUBSAMPLE_BASE = 20260116                        # D-064 subsample-draw base seed
INIT_BASE = 20260201                             # D-071 init + inner-split base seed
TRAIN_FOLDS = [1, 2, 3, 4]                        # training pool
GATE_TRAIN_FOLDS = [1, 2, 3]                       # D-068 / D-071 validity-gate train
GATE_VAL_FOLD = 4                                  # D-068 / D-071 validity-gate eval
TEST_FOLD = 0                                      # D-064 fixed test set
GATE_THRESHOLD = 1.2142                            # D-071 ridge floor
GATE_K = 900                                        # reserved seed index for the gate run
LR = 1e-2
MAX_EPOCHS = 3000
PATIENCE = 200
RF_TREES = 100


def _utcnow() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rmse(a, b) -> float:
    a = np.asarray(a, dtype=np.float64); b = np.asarray(b, dtype=np.float64)
    return float(np.sqrt(np.mean((a - b) ** 2)))


def fold_rows(fold_lists: dict, id2row: dict, folds: list[int]) -> np.ndarray:
    out = []
    for f in folds:
        out += [id2row[m] for m in fold_lists[str(f)]]
    return np.array(sorted(out), dtype=int)


def fit_prep(Xfit: np.ndarray):
    """Median-impute + StandardScaler statistics fit on Xfit (D-067b).
    Returns (median, mu, sd) with zero-variance columns guarded."""
    Xfit = np.asarray(Xfit, dtype=np.float64)
    med = np.nanmedian(Xfit, axis=0)
    med = np.where(np.isnan(med), 0.0, med)
    Ximp = np.where(np.isnan(Xfit), med, Xfit)
    mu = Ximp.mean(0)
    sd = Ximp.std(0)
    sd = np.where(sd == 0, 1.0, sd)
    return med, mu, sd


def apply_prep(X: np.ndarray, med, mu, sd) -> np.ndarray:
    X = np.asarray(X, dtype=np.float64)
    X = np.where(np.isnan(X), med, X)
    return (X - mu) / sd


def ridge_predict(Xtr, ytr, Xte, alpha=1.0):
    from sklearn.linear_model import Ridge
    return Ridge(alpha=alpha).fit(Xtr, ytr).predict(Xte)


def rf_predict(Xtr, ytr, Xte, seed):
    from sklearn.ensemble import RandomForestRegressor
    rf = RandomForestRegressor(n_estimators=RF_TREES, random_state=seed, n_jobs=1)
    return rf.fit(Xtr, ytr).predict(Xte)


def control_fit_predict(Xtr, ytr, Xte, init_seed, split_seed):
    res = mlp.train(Xtr, ytr, init_seed=init_seed, split_seed=split_seed,
                    lr=LR, max_epochs=MAX_EPOCHS, patience=PATIENCE)
    yhat = mlp.forward(res.params, Xte)
    return yhat, res


def aggregate(rows: list[dict], n: int, model: str) -> dict:
    vals = np.array([r["test_rmse"] for r in rows
                     if r["n"] == n and r["model"] == model], dtype=np.float64)
    return {"n": n, "model": model, "R": int(vals.size),
            "mean_rmse": float(vals.mean()), "std_rmse": float(vals.std(ddof=1)) if vals.size > 1 else 0.0,
            "median_rmse": float(np.median(vals)),
            "min_rmse": float(vals.min()), "max_rmse": float(vals.max())}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default=str(PROCESSED / "bace1_dataset.csv"))
    ap.add_argument("--repeats", type=int, default=R_REPEATS)
    args = ap.parse_args()
    import pandas as pd

    ds = pd.read_csv(args.dataset)
    ids = ds["molecule_chembl_id"].astype(str).tolist()
    id2row = {m: i for i, m in enumerate(ids)}
    y = ds["pIC50"].to_numpy(float)

    rep_path = PROCESSED / "bace1_representation_apriori4.npy"
    X_all = np.load(rep_path).astype(np.float64)            # (8066, 4) raw
    assert X_all.shape == (len(ids), 4), f"representation shape {X_all.shape}"

    split = json.load(open(PROCESSED / "bace1_split.json"))
    fl = split["fold_id_lists"]
    pool = fold_rows(fl, id2row, TRAIN_FOLDS)
    test0 = fold_rows(fl, id2row, [TEST_FOLD])
    gate_tr = fold_rows(fl, id2row, GATE_TRAIN_FOLDS)
    gate_va = fold_rows(fl, id2row, [GATE_VAL_FOLD])

    # HARD GUARDS: fold 0 disjoint from training pool and from gate splits.
    assert len(set(pool.tolist()) & set(test0.tolist())) == 0, "fold-0 leak into pool"
    assert len(set(gate_tr.tolist()) & set(gate_va.tolist())) == 0, "gate train/val overlap"
    assert len(set(np.concatenate([gate_tr, gate_va]).tolist()) & set(test0.tolist())) == 0, \
        "fold-0 leak into gate"

    pool_size = int(pool.size)
    n_grid = list(N_GRID_FIXED) + [pool_size]
    print(f"pool={pool_size}  fold0(test)={test0.size}  n_grid={n_grid}  R={args.repeats}")

    rows: list[dict] = []
    skipped: list[dict] = []
    Xte_raw = X_all[test0]
    yte = y[test0]

    for k, n in enumerate(n_grid):
        if n > pool_size:
            skipped.append({"n": n, "reason": "n exceeds training pool", "pool_size": pool_size})
            print(f"[skip] n={n} > pool {pool_size} (D-050 item 1)")
            continue
        for r in range(args.repeats):
            ss_seed = SUBSAMPLE_BASE + 1000 * k + r
            in_seed = INIT_BASE + 1000 * k + r
            draw = np.random.default_rng(ss_seed)
            if n >= pool_size:
                sub = pool.copy()                      # whole pool (deterministic in data)
            else:
                sub = np.sort(draw.choice(pool, size=n, replace=False))
            Xsub_raw, ysub = X_all[sub], y[sub]

            med, mu, sd = fit_prep(Xsub_raw)            # D-067b: fit within subsample
            Xsub = apply_prep(Xsub_raw, med, mu, sd)
            Xte = apply_prep(Xte_raw, med, mu, sd)

            # parameter-matched classical control (25 params)
            yhat_c, res = control_fit_predict(Xsub, ysub, Xte, in_seed, in_seed)
            rows.append({"k": k, "n": n, "r": r, "model": "control25",
                         "subsample_seed": ss_seed, "init_split_seed": in_seed,
                         "test_rmse": rmse(yhat_c, yte),
                         "inner_val_rmse": float(np.sqrt(res.best_inner_val_mse)),
                         "epochs_run": res.epochs_run, "best_epoch": res.best_epoch,
                         "stopped_early": res.stopped_early,
                         "n_inner_train": res.n_inner_train, "n_inner_val": res.n_inner_val})

            # reference: ridge(alpha=1)
            rows.append({"k": k, "n": n, "r": r, "model": "ridge",
                         "subsample_seed": ss_seed, "init_split_seed": in_seed,
                         "test_rmse": rmse(ridge_predict(Xsub, ysub, Xte), yte)})

            # reference: random forest (per-repeat seed)
            rf_seed = int(ss_seed % (2 ** 31 - 1))
            rows.append({"k": k, "n": n, "r": r, "model": "rf",
                         "subsample_seed": ss_seed, "init_split_seed": in_seed,
                         "rf_seed": rf_seed,
                         "test_rmse": rmse(rf_predict(Xsub, ysub, Xte, rf_seed), yte)})

            # trivial reference: predict subsample-train mean
            rows.append({"k": k, "n": n, "r": r, "model": "mean",
                         "subsample_seed": ss_seed, "init_split_seed": in_seed,
                         "test_rmse": rmse(np.full(yte.shape, ysub.mean()), yte)})
        done = aggregate(rows, n, "control25")
        print(f"n={n:>5}  control25 mean RMSE {done['mean_rmse']:.4f} +/- {done['std_rmse']:.4f} "
              f"(R={done['R']})")

    models = ["control25", "ridge", "rf", "mean"]
    aggs = [aggregate(rows, n, m) for n in n_grid if n <= pool_size for m in models]

    # ---- D-071 validity gate: control on folds 1,2,3 -> fold 4, RMSE <= 1.2142 ----
    gm, gmu, gsd = fit_prep(X_all[gate_tr])
    Xg_tr = apply_prep(X_all[gate_tr], gm, gmu, gsd)
    Xg_va = apply_prep(X_all[gate_va], gm, gmu, gsd)
    yg_tr, yg_va = y[gate_tr], y[gate_va]
    g_seed = INIT_BASE + 1000 * GATE_K
    yhat_g, gres = control_fit_predict(Xg_tr, yg_tr, Xg_va, g_seed, g_seed)
    gate_rmse = rmse(yhat_g, yg_va)
    # cross-check: reproduce the ridge floor on the same split (sanity vs D-068 1.2142)
    ridge_floor = rmse(ridge_predict(Xg_tr, yg_tr, Xg_va), yg_va)
    gate_pass = bool(gate_rmse <= GATE_THRESHOLD)
    validity_gate = {
        "definition": "control on folds 1,2,3 -> fold 4; require RMSE <= 1.2142 (D-071).",
        "train_folds": GATE_TRAIN_FOLDS, "eval_fold": GATE_VAL_FOLD,
        "n_train": int(gate_tr.size), "n_eval": int(gate_va.size),
        "threshold": GATE_THRESHOLD,
        "control_val_rmse": gate_rmse,
        "control_epochs_run": gres.epochs_run, "control_best_epoch": gres.best_epoch,
        "control_stopped_early": gres.stopped_early,
        "ridge_floor_recomputed": ridge_floor,
        "ridge_floor_prereg_D068": GATE_THRESHOLD,
        "passed": gate_pass,
        "consequence": ("classical control is adequately trained at the largest "
                        "configuration; Phase-5 baselines are valid."
                        if gate_pass else
                        "classical control FAILS the floor -> under-trained; this "
                        "configuration's comparison is INVALID (reported, not dropped)."),
        "seed": g_seed,
    }
    print(f"validity gate: control RMSE {gate_rmse:.4f} vs floor {GATE_THRESHOLD} "
          f"(ridge recomputed {ridge_floor:.4f}) -> {'PASS' if gate_pass else 'FAIL'}")

    import importlib.metadata as md
    report = {
        "artifact": "D-071 Phase-5 classical baselines (classical control + references)",
        "generated_utc": _utcnow(),
        "protocol_freeze": "reports/d071_training_protocol.json",
        "representation": "D-069 a-priori 4 descriptors {MolWt, MolLogP, TPSA, NumHDonors}",
        "representation_sha256": _sha256_file(rep_path),
        "scope": {
            "hybrid_trained": False, "paired_wilcoxon_run": False,
            "note": "Phase 5 trains the classical arm + references only; the hybrid "
                    "arm and D-064's paired test are Phase 6 (D-071 not_in_this_phase).",
            "fold0_used_as_eval": True,
            "fold0_used_for_selection": False,
        },
        "protocol": {
            "n_grid": n_grid, "pool_size": pool_size, "R": args.repeats,
            "subsample_base_seed": SUBSAMPLE_BASE, "init_split_base_seed": INIT_BASE,
            "train_folds": TRAIN_FOLDS, "test_fold": TEST_FOLD,
            "optimizer": "Adam(lr=1e-2, b1=0.9, b2=0.999, eps=1e-8), full-batch",
            "max_epochs": MAX_EPOCHS, "patience": PATIENCE,
            "early_stopping": "20% seeded inner-val of each subsample, restore best",
            "scaling": "median-impute + StandardScaler fit within each subsample (D-067b)",
            "control_params": {"block": mlp.N_BLOCK_PARAMS, "readout": mlp.N_READOUT_PARAMS,
                               "total": mlp.N_TOTAL_PARAMS},
            "references": {"ridge": "Ridge(alpha=1.0)",
                           "rf": f"RandomForestRegressor({RF_TREES} trees, per-repeat seed, n_jobs=1)",
                           "mean": "predict subsample-train mean"},
        },
        "aggregates": aggs,
        "validity_gate": validity_gate,
        "skipped_configurations": skipped,
        "rows": rows,
        "provenance": {
            "python": sys.version.split()[0],
            "numpy": md.version("numpy"), "scipy": md.version("scipy"),
            "scikit_learn": md.version("scikit-learn"), "pandas": md.version("pandas"),
            "dataset_sha256": _sha256_file(pathlib.Path(args.dataset)),
            "split_sha256": _sha256_file(PROCESSED / "bace1_split.json"),
            "fold0_ordered_ids_sha256": split["fixed_test_set"]["ordered_ids_sha256"],
            "omp_num_threads": "1",
        },
    }

    REPORTS.mkdir(parents=True, exist_ok=True)
    out_json = REPORTS / "d071_classical_baselines.json"
    out_json.write_text(json.dumps(report, indent=2))
    if out_json.stat().st_size > 50 * 1024 * 1024:
        raise SystemExit("D-057 STOP: baseline report > 50 MB")

    # ---- markdown summary ----
    def agg_for(n, m):
        return next(a for a in aggs if a["n"] == n and a["model"] == m)
    md_lines = [
        "# D-071 — Phase 5 classical baselines (results)",
        "",
        "_Generated by `scripts/50_classical_baselines.py` under the FROZEN D-071 "
        "training protocol (`reports/d071_training_protocol.json`). The HYBRID arm is "
        "NOT trained and D-064's paired Wilcoxon test is NOT run here (Phase 6)._",
        "",
        f"- Representation: D-069 a-priori 4 descriptors (0 trainable encoder params).",
        f"- Training pool = folds {TRAIN_FOLDS} ({pool_size} compounds); fixed test set = "
        f"fold {TEST_FOLD} ({test0.size} compounds, used as the D-064 evaluation set; no "
        f"hyperparameter selected on it).",
        f"- Grid n = {n_grid}; R = {args.repeats} repeats; subsample seed "
        f"{SUBSAMPLE_BASE}+1000k+r, init/inner-split seed {INIT_BASE}+1000k+r.",
        f"- Control = 25 trainable params ({mlp.N_BLOCK_PARAMS} block + {mlp.N_READOUT_PARAMS} "
        f"shared readout), Adam lr {LR}, max {MAX_EPOCHS} epochs, patience {PATIENCE}.",
        "",
        "## Fixed-test-set RMSE (mean ± sd over repeats)",
        "",
        "| n | control (25p) | ridge | random forest | mean predictor |",
        "|---:|---|---|---|---|",
    ]
    for n in n_grid:
        if n > pool_size:
            continue
        c, ri, rf, me = (agg_for(n, "control25"), agg_for(n, "ridge"),
                         agg_for(n, "rf"), agg_for(n, "mean"))
        md_lines.append(
            f"| {n} | {c['mean_rmse']:.4f} ± {c['std_rmse']:.4f} | "
            f"{ri['mean_rmse']:.4f} ± {ri['std_rmse']:.4f} | "
            f"{rf['mean_rmse']:.4f} ± {rf['std_rmse']:.4f} | "
            f"{me['mean_rmse']:.4f} ± {me['std_rmse']:.4f} |")
    md_lines += [
        "",
        "## D-071 validity gate (classical control)",
        "",
        f"- Train folds {GATE_TRAIN_FOLDS} ({gate_tr.size}) → eval fold {GATE_VAL_FOLD} "
        f"({gate_va.size}); require RMSE ≤ {GATE_THRESHOLD} (D-068 ridge floor).",
        f"- Control validation RMSE = **{gate_rmse:.4f}** "
        f"(ridge floor recomputed on this split = {ridge_floor:.4f}).",
        f"- **Gate: {'PASS' if gate_pass else 'FAIL'}.** {validity_gate['consequence']}",
        "",
        "_All numbers are produced by the frozen protocol; no value is hand-tuned and "
        "the fixed test set was never used for any selection decision._",
    ]
    out_md = REPORTS / "d071_classical_baselines.md"
    out_md.write_text("\n".join(md_lines) + "\n")

    # ---- SHA-256 manifest ----
    manifest = {
        "generated_utc": _utcnow(),
        out_json.name: _sha256_file(out_json),
        out_md.name: _sha256_file(out_md),
        "inputs": {
            "bace1_dataset.csv": _sha256_file(pathlib.Path(args.dataset)),
            "bace1_representation_apriori4.npy": _sha256_file(rep_path),
            "bace1_split.json": _sha256_file(PROCESSED / "bace1_split.json"),
            "src/classical/mlp.py": _sha256_file(ROOT / "src" / "classical" / "mlp.py"),
            "scripts/50_classical_baselines.py": _sha256_file(pathlib.Path(__file__)),
        },
    }
    (REPORTS / "d071_classical_baselines.manifest.sha256").write_text(
        json.dumps(manifest, indent=2))

    print(f"wrote {out_json.name}, {out_md.name}, manifest ({len(rows)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
