#!/usr/bin/env python3
"""
Phase 6 — hybrid quantum-classical ARM under the FROZEN D-071 training protocol.

Trains the 25-parameter hybrid model (architecture F n=4/L=2, 20 circuit params
+ 5 shared readout) with the IDENTICAL protocol used for the Phase-5 classical
control (same (k,r) seeds -> same subsamples and same inner splits, same Adam/
LR/epochs/early-stopping, per-subsample scaling D-067b, a-priori-4 representation
D-069). Evaluates on the FIXED TEST SET fold 0 (D-064 eval set; never used for
any selection). Applies the D-071 validity gate (train folds 1,2,3 -> fold 4,
require RMSE <= 1.2142; failure => INVALID, skipped, reported).

The circuit forward/Jacobian use the batch-vectorized fast path
(src/hybrid/vectorized_circuit.py), parity-checked to machine precision against
the frozen ReferenceCircuit and PennyLane (scripts/test_hybrid_vectorized_parity.py).

This script does NOT run D-064's paired Wilcoxon test (that is commit D,
scripts/52_paired_test.py) and does NOT modify any frozen source. It writes
hybrid per-(k,n,r) RMSE so the paired test can join on (k,n,r) with the Phase-5
classical rows.

Outputs (reports/):
  d071_hybrid_arm.json   per-(k,n,r) rows + per-n aggregates + validity gate + provenance
  d071_hybrid_arm.md     human-readable summary
  d071_hybrid_arm.manifest.sha256

Run (full):      OMP_NUM_THREADS=1 python -I -B scripts/51_hybrid_arm.py
Run (measure):   OMP_NUM_THREADS=1 python -I -B scripts/51_hybrid_arm.py --only-n 100 --repeats 1 --measure
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import pathlib
import sys
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.hybrid import model as hybrid  # noqa: E402

PROCESSED = ROOT / "data" / "processed"
REPORTS = ROOT / "reports"

# ---- frozen protocol constants (must match scripts/50_classical_baselines.py) ----
N_GRID_FIXED = [25, 50, 100, 200, 400]
R_REPEATS = 45
SUBSAMPLE_BASE = 20260116
INIT_BASE = 20260201
TRAIN_FOLDS = [1, 2, 3, 4]
GATE_TRAIN_FOLDS = [1, 2, 3]
GATE_VAL_FOLD = 4
TEST_FOLD = 0
GATE_THRESHOLD = 1.2142
GATE_K = 900
LR = 1e-2
MAX_EPOCHS = 3000
PATIENCE = 200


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
    Xfit = np.asarray(Xfit, dtype=np.float64)
    med = np.nanmedian(Xfit, axis=0)
    med = np.where(np.isnan(med), 0.0, med)
    Ximp = np.where(np.isnan(Xfit), med, Xfit)
    mu = Ximp.mean(0); sd = Ximp.std(0); sd = np.where(sd == 0, 1.0, sd)
    return med, mu, sd


def apply_prep(X, med, mu, sd) -> np.ndarray:
    X = np.asarray(X, dtype=np.float64)
    X = np.where(np.isnan(X), med, X)
    return (X - mu) / sd


def hybrid_fit_predict(Xtr, ytr, Xte, init_seed, split_seed):
    res = hybrid.train(Xtr, ytr, init_seed=init_seed, split_seed=split_seed,
                       lr=LR, max_epochs=MAX_EPOCHS, patience=PATIENCE)
    model = hybrid.HybridModel()
    yhat = model.predict(res.params, Xte)
    return yhat, res


def aggregate(rows, n) -> dict:
    vals = np.array([r["test_rmse"] for r in rows if r["n"] == n], dtype=np.float64)
    return {"n": n, "model": "hybrid25", "R": int(vals.size),
            "mean_rmse": float(vals.mean()),
            "std_rmse": float(vals.std(ddof=1)) if vals.size > 1 else 0.0,
            "median_rmse": float(np.median(vals)),
            "min_rmse": float(vals.min()), "max_rmse": float(vals.max())}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default=str(PROCESSED / "bace1_dataset.csv"))
    ap.add_argument("--repeats", type=int, default=R_REPEATS)
    ap.add_argument("--only-n", default="", help="comma list of n to run (default: full grid)")
    ap.add_argument("--measure", action="store_true", help="timing only; do not write reports")
    ap.add_argument("--no-gate", action="store_true", help="skip the validity gate (measurement)")
    args = ap.parse_args()
    import pandas as pd

    ds = pd.read_csv(args.dataset)
    ids = ds["molecule_chembl_id"].astype(str).tolist()
    id2row = {m: i for i, m in enumerate(ids)}
    y = ds["pIC50"].to_numpy(float)

    rep_path = PROCESSED / "bace1_representation_apriori4.npy"
    X_all = np.load(rep_path).astype(np.float64)
    assert X_all.shape == (len(ids), 4)

    split = json.load(open(PROCESSED / "bace1_split.json"))
    fl = split["fold_id_lists"]
    pool = fold_rows(fl, id2row, TRAIN_FOLDS)
    test0 = fold_rows(fl, id2row, [TEST_FOLD])
    gate_tr = fold_rows(fl, id2row, GATE_TRAIN_FOLDS)
    gate_va = fold_rows(fl, id2row, [GATE_VAL_FOLD])
    assert len(set(pool.tolist()) & set(test0.tolist())) == 0, "fold-0 leak into pool"

    pool_size = int(pool.size)
    if args.only_n:
        n_grid = [int(x) for x in args.only_n.split(",")]
        grid_index = {25: 0, 50: 1, 100: 2, 200: 3, 400: 4, pool_size: 5}
    else:
        n_grid = list(N_GRID_FIXED) + [pool_size]
        grid_index = {n: k for k, n in enumerate(n_grid)}
    print(f"pool={pool_size} fold0(test)={test0.size} n_grid={n_grid} R={args.repeats} "
          f"measure={args.measure}")

    rows = []; skipped = []
    Xte_raw = X_all[test0]; yte = y[test0]

    for n in n_grid:
        k = grid_index[n]
        if n > pool_size:
            skipped.append({"n": n, "reason": "n exceeds training pool", "pool_size": pool_size})
            print(f"[skip] n={n} > pool {pool_size}"); continue
        t_n = time.perf_counter()
        for r in range(args.repeats):
            ss_seed = SUBSAMPLE_BASE + 1000 * k + r
            in_seed = INIT_BASE + 1000 * k + r
            draw = np.random.default_rng(ss_seed)
            sub = pool.copy() if n >= pool_size else np.sort(draw.choice(pool, size=n, replace=False))
            med, mu, sd = fit_prep(X_all[sub])
            Xsub = apply_prep(X_all[sub], med, mu, sd); Xte = apply_prep(Xte_raw, med, mu, sd)
            t0 = time.perf_counter()
            yhat, res = hybrid_fit_predict(Xsub, y[sub], Xte, in_seed, in_seed)
            dt = time.perf_counter() - t0
            rows.append({"k": k, "n": n, "r": r, "model": "hybrid25",
                         "subsample_seed": ss_seed, "init_split_seed": in_seed,
                         "test_rmse": rmse(yhat, yte),
                         "inner_val_rmse": float(np.sqrt(res.best_inner_val_mse)),
                         "epochs_run": res.epochs_run, "best_epoch": res.best_epoch,
                         "stopped_early": res.stopped_early,
                         "n_inner_train": res.n_inner_train, "n_inner_val": res.n_inner_val,
                         "wall_s": dt})
            if args.measure:
                print(f"  n={n} r={r} rmse={rmse(yhat,yte):.4f} epochs={res.epochs_run} "
                      f"early={res.stopped_early} {dt:.1f}s")
        agg = aggregate(rows, n)
        print(f"n={n:>5} hybrid mean RMSE {agg['mean_rmse']:.4f} +/- {agg['std_rmse']:.4f} "
              f"(R={agg['R']}, {time.perf_counter()-t_n:.0f}s)")

    # ---- validity gate ----
    validity_gate = None
    if not args.no_gate:
        gm, gmu, gsd = fit_prep(X_all[gate_tr])
        Xg_tr = apply_prep(X_all[gate_tr], gm, gmu, gsd)
        Xg_va = apply_prep(X_all[gate_va], gm, gmu, gsd)
        g_seed = INIT_BASE + 1000 * GATE_K
        yhat_g, gres = hybrid_fit_predict(Xg_tr, y[gate_tr], Xg_va, g_seed, g_seed)
        gate_rmse = rmse(yhat_g, y[gate_va]); gate_pass = bool(gate_rmse <= GATE_THRESHOLD)
        validity_gate = {
            "definition": "hybrid on folds 1,2,3 -> fold 4; require RMSE <= 1.2142 (D-071).",
            "train_folds": GATE_TRAIN_FOLDS, "eval_fold": GATE_VAL_FOLD,
            "n_train": int(gate_tr.size), "n_eval": int(gate_va.size),
            "threshold": GATE_THRESHOLD, "hybrid_val_rmse": gate_rmse,
            "hybrid_epochs_run": gres.epochs_run, "hybrid_best_epoch": gres.best_epoch,
            "hybrid_stopped_early": gres.stopped_early, "passed": gate_pass,
            "consequence": ("hybrid adequately trained at the largest configuration."
                            if gate_pass else
                            "hybrid FAILS the floor -> under-trained; that configuration is "
                            "INVALID (reported, not dropped)."),
            "seed": g_seed}
        print(f"validity gate: hybrid RMSE {gate_rmse:.4f} vs floor {GATE_THRESHOLD} "
              f"-> {'PASS' if gate_pass else 'FAIL'}")

    if args.measure:
        print("[measure] no reports written")
        return 0

    aggs = [aggregate(rows, n) for n in n_grid if n <= pool_size]
    import importlib.metadata as md
    report = {
        "artifact": "D-071/Phase-6 hybrid arm (architecture F n=4/L=2, 25 trainable params)",
        "generated_utc": _utcnow(),
        "protocol_freeze": "reports/d071_training_protocol.json",
        "representation": "D-069 a-priori 4 descriptors",
        "representation_sha256": _sha256_file(rep_path),
        "fast_path": "src/hybrid/vectorized_circuit.py (parity-proven vs ReferenceCircuit & PennyLane)",
        "scope": {"paired_wilcoxon_run": False,
                  "note": "paired test is commit D (scripts/52_paired_test.py).",
                  "fold0_used_as_eval": True, "fold0_used_for_selection": False},
        "protocol": {"n_grid": n_grid, "pool_size": pool_size, "R": args.repeats,
                     "subsample_base_seed": SUBSAMPLE_BASE, "init_split_base_seed": INIT_BASE,
                     "optimizer": "Adam(lr=1e-2, b1=0.9, b2=0.999, eps=1e-8), full-batch",
                     "max_epochs": MAX_EPOCHS, "patience": PATIENCE,
                     "circuit": "architecture F (n=4,L=2): 20 trainable + 5 shared readout = 25"},
        "aggregates": aggs, "validity_gate": validity_gate,
        "skipped_configurations": skipped, "rows": rows,
        "provenance": {"python": sys.version.split()[0], "numpy": md.version("numpy"),
                       "pennylane": md.version("pennylane"),
                       "dataset_sha256": _sha256_file(pathlib.Path(args.dataset)),
                       "split_sha256": _sha256_file(PROCESSED / "bace1_split.json"),
                       "fold0_ordered_ids_sha256": split["fixed_test_set"]["ordered_ids_sha256"],
                       "omp_num_threads": "1"},
    }
    REPORTS.mkdir(parents=True, exist_ok=True)
    out_json = REPORTS / "d071_hybrid_arm.json"
    out_json.write_text(json.dumps(report, indent=2))
    if out_json.stat().st_size > 50 * 1024 * 1024:
        raise SystemExit("D-057 STOP: hybrid report > 50 MB")

    def agg_for(n):
        return next(a for a in aggs if a["n"] == n)
    md_lines = [
        "# D-071 / Phase 6 — hybrid arm (results)", "",
        "_Generated by `scripts/51_hybrid_arm.py` under the FROZEN D-071 protocol. "
        "Circuit forward/Jacobian via the parity-proven vectorized fast path. "
        "D-064's paired Wilcoxon test is NOT run here (commit D)._", "",
        f"- Architecture F (n=4, L=2): 20 circuit + 5 shared readout = 25 trainable.",
        f"- Grid n = {n_grid}; R = {args.repeats}; same (k,r) seeds as the Phase-5 classical arm.",
        f"- Fixed test set = fold {TEST_FOLD} ({test0.size}); never used for selection.", "",
        "## Fixed-test-set RMSE (mean ± sd over repeats)", "",
        "| n | hybrid (25p) |", "|---:|---|"]
    for n in n_grid:
        if n > pool_size:
            continue
        a = agg_for(n)
        md_lines.append(f"| {n} | {a['mean_rmse']:.4f} ± {a['std_rmse']:.4f} |")
    if validity_gate is not None:
        md_lines += ["", "## D-071 validity gate (hybrid)", "",
                     f"- Train folds {GATE_TRAIN_FOLDS} → eval fold {GATE_VAL_FOLD}; "
                     f"require RMSE ≤ {GATE_THRESHOLD}.",
                     f"- Hybrid validation RMSE = **{validity_gate['hybrid_val_rmse']:.4f}**.",
                     f"- **Gate: {'PASS' if validity_gate['passed'] else 'FAIL'}.** "
                     f"{validity_gate['consequence']}"]
    (REPORTS / "d071_hybrid_arm.md").write_text("\n".join(md_lines) + "\n")

    manifest = {"generated_utc": _utcnow(),
                out_json.name: _sha256_file(out_json),
                "d071_hybrid_arm.md": _sha256_file(REPORTS / "d071_hybrid_arm.md"),
                "inputs": {
                    "bace1_representation_apriori4.npy": _sha256_file(rep_path),
                    "bace1_split.json": _sha256_file(PROCESSED / "bace1_split.json"),
                    "src/hybrid/model.py": _sha256_file(ROOT / "src" / "hybrid" / "model.py"),
                    "src/hybrid/vectorized_circuit.py": _sha256_file(ROOT / "src" / "hybrid" / "vectorized_circuit.py"),
                    "scripts/51_hybrid_arm.py": _sha256_file(pathlib.Path(__file__))}}
    (REPORTS / "d071_hybrid_arm.manifest.sha256").write_text(json.dumps(manifest, indent=2))
    print(f"wrote d071_hybrid_arm.json/.md/.manifest ({len(rows)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
