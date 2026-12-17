#!/usr/bin/env python3
"""
Phase 7 (D-074) — n=8 EXTENSION: hybrid (49p) vs matched classical control (49p).

Runs the owner-approved n=8 extension under the rest of the frozen D-071 protocol
EXACTLY (D-066 seeds, D-067b per-subsample scaling), on the LOW grid only
(n=25..400, R=45), with max_epochs=5000 (the D-073(c) confound-relieved setting).
Both arms are trained here (the Phase-5 classical control was n=4-only). The
D-064 paired test is then applied VERBATIM via the frozen helpers in
scripts/52_paired_test.py. The n=4 primary (D-064 MIXED) is NOT touched.

Pre-registration: reports/d074_prereg.json. Representation gate (PASS):
reports/d074_representation_gate.*. Fast-path parity at n=8:
scripts/test_hybrid_vectorized_parity_n8.py.

Validity floor = a-priori-8 ridge validation RMSE (read from the gate report);
same construction as D-071's 1.2142 floor on a-priori-4. n=6452 is NOT run.

Outputs (reports/):
  d074_n8_extension.json / .md / .manifest.sha256
Resumable + parallel; --time-budget-s self-stops; --assemble-only finalizes.

Run:  OMP_NUM_THREADS=1 python -I -B scripts/61_n8_extension.py --workers 2 \
          --time-budget-s 6600 --checkpoint <path>
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import importlib.util
import json
import os
import pathlib
import sys
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.hybrid.model_nq import (                                         # noqa: E402
    HybridModelNQ, HybridParamsNQ, train as hybrid_train)
from src.classical.control_nq import Control, train as control_train      # noqa: E402
from src.classical.mlp import Adam, inner_split, mse_loss                  # noqa: E402

PROCESSED = ROOT / "data" / "processed"
REPORTS = ROOT / "reports"

N_QUBITS = 8
N_GRID_LOW = [25, 50, 100, 200, 400]
FULL_GRID = [25, 50, 100, 200, 400, 6452]     # k index must match the n=4 primary (D-066)
R_REPEATS = 45
SUBSAMPLE_BASE = 20260116
INIT_BASE = 20260201
TRAIN_FOLDS = [1, 2, 3, 4]
GATE_TRAIN_FOLDS = [1, 2, 3]
GATE_VAL_FOLD = 4
TEST_FOLD = 0
GATE_K = 900
LR = 1e-2
MAX_EPOCHS = 5000
PATIENCE = 200
GATE_CKPT_EVERY = 100     # snapshot the (long) hybrid gate fit every N epochs (resume)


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


def fold_rows(fold_lists, id2row, folds):
    out = []
    for f in folds:
        out += [id2row[m] for m in fold_lists[str(f)]]
    return np.array(sorted(out), dtype=int)


def fit_prep(Xfit):
    Xfit = np.asarray(Xfit, dtype=np.float64)
    med = np.nanmedian(Xfit, axis=0); med = np.where(np.isnan(med), 0.0, med)
    Ximp = np.where(np.isnan(Xfit), med, Xfit)
    mu = Ximp.mean(0); sd = Ximp.std(0); sd = np.where(sd == 0, 1.0, sd)
    return med, mu, sd


def apply_prep(X, med, mu, sd):
    X = np.asarray(X, dtype=np.float64)
    X = np.where(np.isnan(X), med, X)
    return (X - mu) / sd


def _load_paired_helpers():
    path = ROOT / "scripts" / "52_paired_test.py"
    spec = importlib.util.spec_from_file_location("_paired52", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["_paired52"] = mod
    spec.loader.exec_module(mod)
    return mod


def _gate_threshold() -> float:
    """a-priori-8 ridge validation RMSE = the D-071-style validity floor."""
    g = json.load(open(REPORTS / "d074_representation_gate.json"))
    return float(g["candidate_apriori8"]["ridge"])


# ---------------------------------------------------------------------------
_W: dict = {}


def _init_worker(dataset: str):
    import pandas as pd
    ds = pd.read_csv(dataset)
    ids = ds["molecule_chembl_id"].astype(str).tolist()
    id2row = {m: i for i, m in enumerate(ids)}
    split = json.load(open(PROCESSED / "bace1_split.json"))
    fl = split["fold_id_lists"]
    _W["y"] = ds["pIC50"].to_numpy(float)
    X = np.load(PROCESSED / "bace1_representation_apriori8.npy").astype(np.float64)
    assert X.shape[1] == N_QUBITS
    _W["X"] = X
    _W["pool"] = fold_rows(fl, id2row, TRAIN_FOLDS)
    _W["test0"] = fold_rows(fl, id2row, [TEST_FOLD])
    _W["gate_tr"] = fold_rows(fl, id2row, GATE_TRAIN_FOLDS)
    _W["gate_va"] = fold_rows(fl, id2row, [GATE_VAL_FOLD])
    _W["pool_size"] = int(_W["pool"].size)


def _train_predict(arm, Xtr, ytr, Xte, init_seed, split_seed):
    if arm == "hybrid":
        res = hybrid_train(Xtr, ytr, n_qubits=N_QUBITS, init_seed=init_seed,
                           split_seed=split_seed, lr=LR, max_epochs=MAX_EPOCHS, patience=PATIENCE)
        yhat = HybridModelNQ(N_QUBITS).predict(res.params, Xte)
    else:
        res = control_train(Xtr, ytr, n_features=N_QUBITS, init_seed=init_seed,
                            split_seed=split_seed, lr=LR, max_epochs=MAX_EPOCHS, patience=PATIENCE)
        yhat = Control(N_QUBITS).forward(res.params, Xte)
    return yhat, res


def _run_job(job):
    X = _W["X"]; y = _W["y"]; pool = _W["pool"]; pool_size = _W["pool_size"]
    kind = job[0]
    if kind == "gate":
        arm = job[1]
        gm, gmu, gsd = fit_prep(X[_W["gate_tr"]])
        Xg_tr = apply_prep(X[_W["gate_tr"]], gm, gmu, gsd)
        Xg_va = apply_prep(X[_W["gate_va"]], gm, gmu, gsd)
        g_seed = INIT_BASE + 1000 * GATE_K
        t0 = time.perf_counter()
        yhat, res = _train_predict(arm, Xg_tr, y[_W["gate_tr"]], Xg_va, g_seed, g_seed)
        gr = rmse(yhat, y[_W["gate_va"]])
        return {"job": "gate", "arm": arm, "val_rmse": gr, "epochs_run": res.epochs_run,
                "best_epoch": res.best_epoch, "stopped_early": res.stopped_early,
                "seed": g_seed, "n_train": int(_W["gate_tr"].size),
                "n_eval": int(_W["gate_va"].size), "wall_s": time.perf_counter() - t0}
    _, arm, k, n, r = job
    ss_seed = SUBSAMPLE_BASE + 1000 * k + r
    in_seed = INIT_BASE + 1000 * k + r
    draw = np.random.default_rng(ss_seed)
    sub = pool.copy() if n >= pool_size else np.sort(draw.choice(pool, size=n, replace=False))
    med, mu, sd = fit_prep(X[sub])
    Xsub = apply_prep(X[sub], med, mu, sd); Xte = apply_prep(X[_W["test0"]], med, mu, sd)
    t0 = time.perf_counter()
    yhat, res = _train_predict(arm, Xsub, y[sub], Xte, in_seed, in_seed)
    return {"job": "grid", "arm": arm, "k": k, "n": n, "r": r,
            "subsample_seed": ss_seed, "init_split_seed": in_seed,
            "test_rmse": rmse(yhat, y[_W["test0"]]),
            "test_pred": [float(v) for v in yhat],
            "inner_val_rmse": float(np.sqrt(res.best_inner_val_mse)),
            "epochs_run": res.epochs_run, "best_epoch": res.best_epoch,
            "stopped_early": res.stopped_early, "wall_s": time.perf_counter() - t0}


def _job_key(job) -> str:
    return f"gate:{job[1]}" if job[0] == "gate" else f"{job[1]}:{job[3]}:{job[4]}"


def _ceiling_hits(rows, arm, n):
    v = [r for r in rows if r["arm"] == arm and r["n"] == n]
    hits = sum(1 for r in v if not r["stopped_early"])
    mean_ep = float(np.mean([r["epochs_run"] for r in v])) if v else 0.0
    return hits, len(v), mean_ep


def _aggregate(rows, arm, n):
    vals = np.array([r["test_rmse"] for r in rows if r["arm"] == arm and r["n"] == n], float)
    hits, R, mean_ep = _ceiling_hits(rows, arm, n)
    return {"n": n, "arm": arm, "R": int(vals.size),
            "mean_rmse": float(vals.mean()), "std_rmse": float(vals.std(ddof=1)) if vals.size > 1 else 0.0,
            "median_rmse": float(np.median(vals)), "ceiling_hits": hits, "mean_epochs": mean_ep}


# ---------------------------------------------------------------------------
# Resumable single-job fit for the (long) n=8 hybrid validity gate.
#
# The gate trains one hybrid model on folds 1,2,3 (4839 compounds) for up to
# MAX_EPOCHS, which at n=8 can exceed a single background window. Adam is a
# deterministic function of its state (t, m, v) and the current params, and the
# inner-validation split is a deterministic function of (n, split_seed), so a
# snapshot of (params, best, Adam state, patience counter, epoch index) can be
# restored to continue a run BIT-IDENTICALLY to one that never paused. This is
# proven in scripts/test_gate_resume.py (one-shot hybrid_train == resumable, run
# straight AND run with a forced pause+resume). It changes NO numerics of the
# pre-registered protocol; it only lets the single long job span windows.
# ---------------------------------------------------------------------------
def _save_snapshot(path, p, best, best_mse, best_epoch, since, epoch_next, opt, n_total):
    tmp = str(path) + ".writing"
    m = opt.m if opt.m is not None else np.zeros(n_total)
    v = opt.v if opt.v is not None else np.zeros(n_total)
    with open(tmp, "wb") as fh:
        np.savez(fh, w_full=p.w_full, Wr=p.Wr, br=p.br,
                 bw_full=best.w_full, bWr=best.Wr, bbr=best.br,
                 opt_m=m, opt_v=v, opt_t=np.int64(opt.t),
                 best_mse=np.float64(best_mse), best_epoch=np.int64(best_epoch),
                 since=np.int64(since), epoch_next=np.int64(epoch_next))
    os.replace(tmp, str(path))


def _load_snapshot(path):
    if not pathlib.Path(path).exists():
        return None
    d = np.load(path, allow_pickle=False)
    return {k: d[k].copy() for k in d.files}


def _resumable_hybrid_fit(X, y, *, n_qubits, init_seed, split_seed, lr, max_epochs,
                          patience, val_frac, snap_path, budget_s, ckpt_every, t0):
    """Replicates src.hybrid.model_nq.train's loop EXACTLY, with snapshot/resume.
    Returns ("paused", epoch_next) if the wall budget is hit, else ("done", result)."""
    X = np.asarray(X, dtype=np.float64); y = np.asarray(y, dtype=np.float64)
    n = X.shape[0]
    model = HybridModelNQ(n_qubits)
    tr_idx, va_idx = inner_split(n, split_seed, val_frac=val_frac)
    Xtr, ytr = X[tr_idx], y[tr_idx]
    Xva, yva = X[va_idx], y[va_idx]
    opt = Adam(lr=lr)

    snap = _load_snapshot(snap_path)
    if snap is None:
        p = model.init_params(init_seed)
        best = p.copy(); best_mse = float("inf"); best_epoch = -1
        since = 0; start = 0
    else:
        p = HybridParamsNQ(snap["w_full"], snap["Wr"], snap["br"])
        best = HybridParamsNQ(snap["bw_full"], snap["bWr"], snap["bbr"])
        best_mse = float(snap["best_mse"]); best_epoch = int(snap["best_epoch"])
        since = int(snap["since"]); start = int(snap["epoch_next"])
        opt.t = int(snap["opt_t"]); opt.m = snap["opt_m"]; opt.v = snap["opt_v"]

    epochs_run = start
    stopped_early = False
    for epoch in range(start, max_epochs):
        epochs_run = epoch + 1
        g = model.grad(p, Xtr, ytr)
        theta = opt.step(model.ravel(p), g)
        p = model.unravel(theta, p)
        va_mse = mse_loss(model.predict(p, Xva), yva)
        if va_mse < best_mse - 1e-12:
            best_mse = va_mse; best = p.copy(); best_epoch = epoch; since = 0
        else:
            since += 1
            if since >= patience:
                stopped_early = True
                break
        nxt = epoch + 1
        if nxt < max_epochs:
            over = (time.perf_counter() - t0) > budget_s
            if (nxt % ckpt_every == 0) or over:
                _save_snapshot(snap_path, p, best, best_mse, best_epoch,
                               since, nxt, opt, model.n_total)
                if over:
                    return ("paused", nxt)

    result = {"best_inner_val_mse": best_mse, "best_epoch": best_epoch,
              "epochs_run": epochs_run, "stopped_early": stopped_early,
              "n_inner_train": len(tr_idx), "n_inner_val": len(va_idx),
              "best_params": best, "model": model}
    return ("done", result)


def _run_gate_resumable(arm, X_all, y, id2row, fl, ckpt, t0, budget_s):
    """Run ONE validity-gate fit (resumable for the long hybrid arm), append its
    result row to the checkpoint JSONL in the same schema/key as the pool path."""
    gate_tr = fold_rows(fl, id2row, GATE_TRAIN_FOLDS)
    gate_va = fold_rows(fl, id2row, [GATE_VAL_FOLD])
    gm, gmu, gsd = fit_prep(X_all[gate_tr])
    Xg_tr = apply_prep(X_all[gate_tr], gm, gmu, gsd)
    Xg_va = apply_prep(X_all[gate_va], gm, gmu, gsd)
    g_seed = INIT_BASE + 1000 * GATE_K
    snap_path = pathlib.Path(str(ckpt) + f".gate_{arm}.snap.npz")

    if arm == "hybrid":
        status, payload = _resumable_hybrid_fit(
            Xg_tr, y[gate_tr], n_qubits=N_QUBITS, init_seed=g_seed, split_seed=g_seed,
            lr=LR, max_epochs=MAX_EPOCHS, patience=PATIENCE, val_frac=0.20,
            snap_path=snap_path, budget_s=budget_s, ckpt_every=GATE_CKPT_EVERY, t0=t0)
        if status == "paused":
            return ("paused", payload)
        res = payload
        yhat = res["model"].predict(res["best_params"], Xg_va)
        rec = {"job": "gate", "arm": arm, "val_rmse": rmse(yhat, y[gate_va]),
               "epochs_run": res["epochs_run"], "best_epoch": res["best_epoch"],
               "stopped_early": res["stopped_early"], "seed": g_seed,
               "n_train": int(gate_tr.size), "n_eval": int(gate_va.size),
               "wall_s": time.perf_counter() - t0}
    else:
        yhat, r = _train_predict(arm, Xg_tr, y[gate_tr], Xg_va, g_seed, g_seed)
        rec = {"job": "gate", "arm": arm, "val_rmse": rmse(yhat, y[gate_va]),
               "epochs_run": r.epochs_run, "best_epoch": r.best_epoch,
               "stopped_early": r.stopped_early, "seed": g_seed,
               "n_train": int(gate_tr.size), "n_eval": int(gate_va.size),
               "wall_s": time.perf_counter() - t0}

    rec["_key"] = f"gate:{arm}"
    with open(ckpt, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
    if snap_path.exists():
        snap_path.unlink()
    return ("done", rec)


def main() -> int:
    import multiprocessing as mp
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default=str(PROCESSED / "bace1_dataset.csv"))
    ap.add_argument("--repeats", type=int, default=R_REPEATS)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--time-budget-s", type=float, default=10 ** 9)
    ap.add_argument("--checkpoint", default="")
    ap.add_argument("--assemble-only", action="store_true")
    ap.add_argument("--run-gate", choices=["hybrid", "classical"], default="",
                    help="run ONLY this validity gate (resumable), then exit")
    ap.add_argument("--gate-budget-s", type=float, default=6600.0,
                    help="wall budget for a --run-gate chunk before a clean pause")
    args = ap.parse_args()
    import pandas as pd

    ds = pd.read_csv(args.dataset)
    ids = ds["molecule_chembl_id"].astype(str).tolist()
    id2row = {m: i for i, m in enumerate(ids)}
    y = ds["pIC50"].to_numpy(float)
    rep_path = PROCESSED / "bace1_representation_apriori8.npy"
    X_all = np.load(rep_path).astype(np.float64)
    assert X_all.shape == (len(ids), N_QUBITS), f"expected ({len(ids)},8) got {X_all.shape}"
    split = json.load(open(PROCESSED / "bace1_split.json"))
    fl = split["fold_id_lists"]
    pool = fold_rows(fl, id2row, TRAIN_FOLDS)
    test0 = fold_rows(fl, id2row, [TEST_FOLD])
    assert len(set(pool.tolist()) & set(test0.tolist())) == 0, "fold-0 leak into pool"
    pool_size = int(pool.size)
    yte = y[test0]; n_test = test0.size
    grid_index = {n: k for k, n in enumerate(FULL_GRID)}
    gate_threshold = _gate_threshold()

    ckpt = pathlib.Path(args.checkpoint) if args.checkpoint else (REPORTS / "d074_n8.partial.jsonl")

    jobs = []
    for arm in ("hybrid", "classical"):
        for n in N_GRID_LOW:
            for r in range(args.repeats):
                jobs.append(("grid", arm, grid_index[n], n, r))
        jobs.append(("gate", arm))

    done = {}
    if ckpt.exists():
        for line in ckpt.read_text().splitlines():
            line = line.strip()
            if line:
                rec = json.loads(line); done[rec["_key"]] = rec
    remaining = [j for j in jobs if _job_key(j) not in done]
    print(f"pool={pool_size} low_grid={N_GRID_LOW} R={args.repeats} jobs={len(jobs)} "
          f"done={len(done)} remaining={len(remaining)} workers={args.workers} "
          f"epochs={MAX_EPOCHS} gate_floor={gate_threshold:.4f} ckpt={ckpt}")

    if args.run_gate:
        arm = args.run_gate
        if f"gate:{arm}" in done:
            print(f"[gate] gate:{arm} already complete "
                  f"(val_rmse={done[f'gate:{arm}']['val_rmse']:.4f}); nothing to do")
            return 0
        ckpt.parent.mkdir(parents=True, exist_ok=True)
        t0 = time.perf_counter()
        print(f"[gate] running gate:{arm} resumable "
              f"(ckpt_every={GATE_CKPT_EVERY} budget={args.gate_budget_s:.0f}s)", flush=True)
        status, payload = _run_gate_resumable(arm, X_all, y, id2row, fl, ckpt, t0,
                                              args.gate_budget_s)
        if status == "paused":
            print(f"[gate] PAUSED at epoch {payload} (snapshot saved); re-run to resume")
        else:
            ok = payload["val_rmse"] <= gate_threshold
            print(f"[gate] DONE gate:{arm} val_rmse={payload['val_rmse']:.4f} "
                  f"floor={gate_threshold:.4f} -> {'PASS' if ok else 'FAIL'} "
                  f"(epochs={payload['epochs_run']}, early={payload['stopped_early']}, "
                  f"{payload['wall_s']:.0f}s)")
        return 0

    if remaining and not args.assemble_only:
        ckpt.parent.mkdir(parents=True, exist_ok=True)
        t_start = time.perf_counter()
        fh = open(ckpt, "a")
        with mp.Pool(args.workers, initializer=_init_worker, initargs=(args.dataset,)) as pp:
            for rec in pp.imap_unordered(_run_job, remaining):
                rec["_key"] = (f"gate:{rec['arm']}" if rec["job"] == "gate"
                               else f"{rec['arm']}:{rec['n']}:{rec['r']}")
                fh.write(json.dumps(rec) + "\n"); fh.flush()
                done[rec["_key"]] = rec
                extra = (f"rmse={rec['test_rmse']:.4f} ep={rec['epochs_run']}"
                         if rec["job"] == "grid" else f"gate_rmse={rec['val_rmse']:.4f}")
                print(f"  [{len(done)}/{len(jobs)}] {rec['_key']} {extra} ({rec['wall_s']:.0f}s)")
                if time.perf_counter() - t_start > args.time_budget_s:
                    print("[budget] time budget reached; stopping — resume to continue")
                    pp.terminate(); break
        fh.close()

    remaining = [j for j in jobs if _job_key(j) not in done]
    if remaining:
        print(f"INCOMPLETE: {len(remaining)} jobs left; re-run to resume. No report written.")
        return 0

    # ---- assemble ----
    H = _load_paired_helpers()
    grid_rows = [rec for rec in done.values() if rec["job"] == "grid"]

    # per-compound fold-0 predictions, by arm
    def preds(arm):
        d = {}
        for rec in grid_rows:
            if rec["arm"] == arm:
                d[(rec["n"], rec["r"])] = np.asarray(rec["test_pred"], dtype=np.float64)
        return d
    hyb_pred = preds("hybrid"); clf_pred = preds("classical")

    # consistency: stored preds reproduce stored scalar RMSE
    max_err = 0.0
    for rec in grid_rows:
        p = np.asarray(rec["test_pred"], dtype=np.float64)
        max_err = max(max_err, abs(rmse(p, yte) - rec["test_rmse"]))
    assert max_err < 1e-9, f"stored preds vs scalar RMSE mismatch {max_err}"

    # paired diffs (full test set): diff = RMSE_classical - RMSE_hybrid
    diff_by_n = {}
    for n in N_GRID_LOW:
        d = []
        for r in range(args.repeats):
            rc = H.rmse_sub(clf_pred[(n, r)], yte, np.arange(n_test))
            rh = H.rmse_sub(hyb_pred[(n, r)], yte, np.arange(n_test))
            d.append(rc - rh)
        diff_by_n[n] = np.array(d, dtype=np.float64)

    analysis = H.analyze(diff_by_n, N_GRID_LOW, "d074_n8")
    # validity gates
    gates = {}
    for arm in ("hybrid", "classical"):
        g = done[f"gate:{arm}"]
        gates[arm] = {"val_rmse": g["val_rmse"], "epochs_run": g["epochs_run"],
                      "stopped_early": g["stopped_early"], "passed": bool(g["val_rmse"] <= gate_threshold),
                      "threshold": gate_threshold}
    for e in analysis["per_n"]:
        if not gates["hybrid"]["passed"]:
            e["invalid"] = True
            e["invalid_reason"] = "hybrid failed the D-074 validity floor (a-priori-8 ridge RMSE)"
    analysis["verdict_bh"] = H.verdict(analysis["per_n"])

    # D-065 test-set bootstrap
    d065 = []
    for n in N_GRID_LOW:
        k = grid_index[n]
        cl = np.stack([clf_pred[(n, r)] for r in range(args.repeats)])
        hy = np.stack([hyb_pred[(n, r)] for r in range(args.repeats)])
        meds = np.empty(H.B_TEST)
        for b in range(H.B_TEST):
            rng = np.random.default_rng(H.TEST_BOOT_BASE + 1000 * k + b)
            bi = rng.integers(0, n_test, size=n_test); yb = yte[bi]
            rc = np.sqrt(((cl[:, bi] - yb) ** 2).mean(axis=1))
            rh = np.sqrt(((hy[:, bi] - yb) ** 2).mean(axis=1))
            meds[b] = np.median(rc - rh)
        d065.append({"n": n, "median_diff_test_boot_ci":
                     [float(np.percentile(meds, 2.5)), float(np.percentile(meds, 97.5))],
                     "median_diff_test_boot_mean": float(meds.mean())})

    aggs = [_aggregate(grid_rows, arm, n) for arm in ("hybrid", "classical") for n in N_GRID_LOW]

    import importlib.metadata as md
    report = {
        "artifact": "D-074 n=8 extension (hybrid 49p vs matched classical 49p) — Phase 7",
        "generated_utc": _utcnow(),
        "decision": "D-074 (NEW owner-approved; NOT a triggered D-070). The n=4 primary (D-064 MIXED) is UNCHANGED.",
        "prereg": "reports/d074_prereg.json",
        "representation": "D-074 a-priori 8 descriptors",
        "representation_sha256": _sha256_file(rep_path),
        "param_match": {"hybrid": 49, "classical": 49,
                        "hybrid_detail": "circuit 3nL-n=40 + readout n+1=9",
                        "classical_detail": "block 2nh+n=40 (h=2) + readout 9"},
        "fast_path_parity_n8": "scripts/test_hybrid_vectorized_parity_n8.py (vs ReferenceCircuit & PennyLane)",
        "protocol": {"grid": N_GRID_LOW, "R": args.repeats, "max_epochs": MAX_EPOCHS,
                     "patience": PATIENCE, "lr": LR, "subsample_base_seed": SUBSAMPLE_BASE,
                     "init_split_base_seed": INIT_BASE, "scaling": "D-067b per-subsample",
                     "n6452_run": False},
        "validity_floor": {"construction": "a-priori-8 ridge validation RMSE "
                           "(same construction as D-071's 1.2142 on a-priori-4); NOT a relaxation.",
                           "threshold": gate_threshold, "gates": gates},
        "diff_convention": "diff = RMSE_classical - RMSE_hybrid; diff>0 => hybrid better.",
        "aggregates": aggs,
        "primary": analysis,
        "d065_test_set_bootstrap": {"B_test": H.B_TEST, "seed_base": H.TEST_BOOT_BASE, "per_n": d065},
        "success_criterion_verdict": analysis["verdict_bh"],
        "barren_plateau_note": "Var~2^-n: n=8 gradients ~16x smaller than n=4; ceiling-hit rates "
                               "per n reported in aggregates; non-convergence is itself a finding.",
        "framing": "Narrow claim (D-053 comparative, D-065 conditional, D-015 null valid). "
                   "a-priori representation deliberately weak; both arms carry the identical handicap.",
        "provenance": {"python": sys.version.split()[0], "numpy": md.version("numpy"),
                       "pennylane": md.version("pennylane"),
                       "representation_apriori8_sha256": _sha256_file(rep_path),
                       "gate_report_sha256": _sha256_file(REPORTS / "d074_representation_gate.json"),
                       "dataset_sha256": _sha256_file(pathlib.Path(args.dataset)),
                       "split_sha256": _sha256_file(PROCESSED / "bace1_split.json"),
                       "prereg_sha256": _sha256_file(REPORTS / "d074_prereg.json"),
                       "omp_num_threads": "1"},
    }
    REPORTS.mkdir(parents=True, exist_ok=True)
    out_json = REPORTS / "d074_n8_extension.json"
    out_json.write_text(json.dumps(report, indent=2))

    def agg(arm, n): return next(a for a in aggs if a["arm"] == arm and a["n"] == n)
    def fmt(e):
        inv = " (INVALID)" if e.get("invalid") else ""
        return (f"| {e['n']} | {e['median_diff']:+.4f} [{e['median_ci'][0]:+.4f}, {e['median_ci'][1]:+.4f}] | "
                f"{e['dz']:+.3f} [{e['dz_ci_low']:+.3f}, {e['dz_ci_high']:+.3f}] | "
                f"{e['q_bh']:.3g} | {agg('hybrid',e['n'])['ceiling_hits']}/{agg('hybrid',e['n'])['R']} | "
                f"{agg('classical',e['n'])['ceiling_hits']}/{agg('classical',e['n'])['R']} |{inv}")
    gl = gates
    mdl = [
        "# D-074 — n=8 extension (hybrid 49p vs matched classical 49p)", "",
        "_NEW owner-approved decision (not a triggered D-070). Rest of D-071 applied EXACTLY; "
        "max_epochs=5000 (D-073(c) confound-relieved). D-064 metric/test/criterion verbatim. "
        "**The n=4 primary verdict (MIXED) is UNCHANGED; this is a separate extension.**_", "",
        f"- Representation: D-074 a-priori 8 descriptors (0 trainable encoder params); "
        f"parameter match 49 == 49 (circuit 40 + readout 9).",
        f"- Low grid n = {N_GRID_LOW}; R = {args.repeats}; same D-066 (k,r) seeds as the primary; "
        f"fixed test set = fold 0 ({n_test}); n=6452 NOT run.",
        f"- Validity floor = a-priori-8 ridge RMSE {gate_threshold:.4f} (same construction as D-071's 1.2142). "
        f"Hybrid gate RMSE {gl['hybrid']['val_rmse']:.4f} ({'PASS' if gl['hybrid']['passed'] else 'FAIL'}); "
        f"classical gate RMSE {gl['classical']['val_rmse']:.4f} ({'PASS' if gl['classical']['passed'] else 'FAIL'}).",
        "",
        "## Fixed-test-set RMSE (mean ± sd over repeats)", "",
        "| n | hybrid (49p) | classical (49p) |", "|---:|---|---|",
    ]
    for n in N_GRID_LOW:
        mdl.append(f"| {n} | {agg('hybrid',n)['mean_rmse']:.4f} ± {agg('hybrid',n)['std_rmse']:.4f} | "
                   f"{agg('classical',n)['mean_rmse']:.4f} ± {agg('classical',n)['std_rmse']:.4f} |")
    mdl += ["", f"## Paired test — success criterion verdict: **{analysis['verdict_bh']}**", "",
            "diff = RMSE_classical − RMSE_hybrid (diff > 0 ⇒ hybrid better).", "",
            "| n | median diff [95% CI] | dz [95% CI] | q(BH) | hyb ceil-hit | clf ceil-hit |",
            "|---:|---|---|---|---|---|"]
    mdl += [fmt(e) for e in analysis["per_n"]]
    mdl += ["", "## D-065 test-set bootstrap (B=1000) — median diff 95% CI", "",
            "| n | test-boot 95% CI |", "|---:|---|"]
    mdl += [f"| {e['n']} | [{e['median_diff_test_boot_ci'][0]:+.4f}, {e['median_diff_test_boot_ci'][1]:+.4f}] |"
            for e in d065]
    mdl += ["", "## Ceiling-hit rates (barren-plateau check, Var~2^-n)", "",
            "| n | hybrid mean epochs | hybrid ceil-hit | classical mean epochs | classical ceil-hit |",
            "|---:|---:|---:|---:|---:|"]
    for n in N_GRID_LOW:
        ah = agg('hybrid', n); ac = agg('classical', n)
        mdl.append(f"| {n} | {ah['mean_epochs']:.0f} | {ah['ceiling_hits']}/{ah['R']} | "
                   f"{ac['mean_epochs']:.0f} | {ac['ceiling_hits']}/{ac['R']} |")
    mdl += ["", "_D-064 criterion applied verbatim; the n=4 primary verdict (MIXED) is unchanged. "
            "Claim is narrow (D-053 comparative, D-065 conditional, D-015 null valid)._"]
    (REPORTS / "d074_n8_extension.md").write_text("\n".join(mdl) + "\n")

    manifest = {"generated_utc": _utcnow(),
                "d074_n8_extension.json": _sha256_file(out_json),
                "d074_n8_extension.md": _sha256_file(REPORTS / "d074_n8_extension.md"),
                "inputs": report["provenance"]}
    (REPORTS / "d074_n8_extension.manifest.sha256").write_text(json.dumps(manifest, indent=2))
    print(f"\nintegrity: stored preds vs scalar RMSE max err {max_err:.2e}")
    print(f"VERDICT (n=8 extension): {analysis['verdict_bh']}")
    print("wrote d074_n8_extension.json/.md/.manifest")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
