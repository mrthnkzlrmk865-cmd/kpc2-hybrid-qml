#!/usr/bin/env python3
"""
Phase 6 — pre-registered RETRAINING sensitivities for the D-064 comparison,
scoped to the LOW grid n in {25,50,100,200,400} (owner-approved; see D-073(c)).

These probe whether the MIXED verdict / the low-data classical advantage is an
artifact of the frozen 3000-epoch ceiling (which binds the hybrid, not the
classical — D-073(c)) or of the init/LR knobs. They INFORM INTERPRETATION ONLY
and DO NOT change the frozen D-064 metric/statistic/success-criterion or the
primary MIXED verdict (which stays as committed in reports/d064_paired_test.*).

Everything except the one varied knob is the FROZEN D-071 protocol: identical
(k,r) seeds -> identical subsamples and inner splits (k is the index into the
FULL grid [25,50,100,200,400,6452], so the low grid uses k=0..4, matching the
primary), per-subsample scaling (D-067b), a-priori-4 representation (D-069),
Adam, full-batch, 20% inner-val early stop patience 200 with best-weight
restore, evaluation on the FIXED test set fold 0 (never used for selection).

Sensitivities (each on the low grid, R=45):
  epochs5000  : max_epochs 3000 -> 5000, BOTH arms.          (answers under-training)
  qinit0.005  : hybrid circuit init scale 0.01 -> 0.005, classical = frozen primary.
  qinit0.02   : hybrid circuit init scale 0.01 -> 0.02,  classical = frozen primary.
  lr1e-3      : LR 1e-2 -> 1e-3, BOTH arms.                  (one-directional; completeness)
  lr3e-3      : LR 1e-2 -> 3e-3, BOTH arms.                  (one-directional; completeness)

n=6452 at 5000 epochs is DELIBERATELY NOT RUN (~10 h; a D-073 different estimand;
effect inside test-set noise, D-065 CI straddles zero) — stated in the report.

diff = RMSE_classical - RMSE_hybrid (diff>0 => hybrid better). Per n: two-sided
Wilcoxon signed-rank, BH FDR across the 5-n family (BY sensitivity), Cohen's dz
+ 95% CI, median diff + 95% bootstrap CI, D-065 test-set bootstrap (B=1000), and
the hybrid epoch ceiling-hit rate under the new budget.

Integrity guard: the 'primary_classical' pairing baseline (3000 ep, LR 1e-2,
glorot) is re-derived here and asserted bit-identical to the committed Phase-5
classical RMSEs before any sensitivity verdict is formed.

Outputs: reports/d064_sensitivities.{json,md} + manifest.
Run: OMP_NUM_THREADS=1 python -I -B scripts/53_sensitivity_runs.py \
        --workers 2 --time-budget-s 6600 --checkpoint <path>
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import importlib.util
import json
import pathlib
import sys
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.classical import mlp                      # noqa: E402
from src.hybrid import model as hybrid             # noqa: E402
from src.hybrid.model import N_LAYERS, N_QUBITS    # noqa: E402

PROCESSED = ROOT / "data" / "processed"
REPORTS = ROOT / "reports"

# ---- frozen protocol constants (identical to 50/51/52) --------------------
N_GRID_LOW = [25, 50, 100, 200, 400]
FULL_GRID = [25, 50, 100, 200, 400, 6452]          # k-index source (matches primary)
R_REPEATS = 45
SUBSAMPLE_BASE = 20260116
INIT_BASE = 20260201
TEST_BOOT_BASE = 20260117                           # D-065
TRAIN_FOLDS = [1, 2, 3, 4]
TEST_FOLD = 0
B_TEST = 1000
FROZEN_LR = 1e-2
FROZEN_EPOCHS = 3000
PATIENCE = 200

# name -> (max_epochs, lr, q_scale, arms_to_train, classical_pair)
CONFIGS = {
    "primary_classical": (3000, 1e-2, None,  ("classical",), None),
    "epochs5000": (5000, 1e-2, 0.01, ("hybrid", "classical"), "epochs5000"),
    "qinit0.005": (3000, 1e-2, 0.005, ("hybrid",), "primary_classical"),
    "qinit0.02":  (3000, 1e-2, 0.02, ("hybrid",), "primary_classical"),
    "lr1e-3": (3000, 1e-3, 0.01, ("hybrid", "classical"), "lr1e-3"),
    "lr3e-3": (3000, 3e-3, 0.01, ("hybrid", "classical"), "lr3e-3"),
}
SENSITIVITIES = ["epochs5000", "qinit0.005", "qinit0.02", "lr1e-3", "lr3e-3"]


def _utcnow() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def fold_rows(fold_lists, id2row, folds):
    out = []
    for f in folds:
        out += [id2row[m] for m in fold_lists[str(f)]]
    return np.array(sorted(out), dtype=int)


def fit_prep(Xfit):
    Xfit = np.asarray(Xfit, dtype=np.float64)
    med = np.nanmedian(Xfit, axis=0)
    med = np.where(np.isnan(med), 0.0, med)
    Ximp = np.where(np.isnan(Xfit), med, Xfit)
    mu = Ximp.mean(0); sd = Ximp.std(0); sd = np.where(sd == 0, 1.0, sd)
    return med, mu, sd


def apply_prep(X, med, mu, sd):
    X = np.asarray(X, dtype=np.float64)
    X = np.where(np.isnan(X), med, X)
    return (X - mu) / sd


def hybrid_init(seed: int, q_scale: float) -> "hybrid.HybridParams":
    """Reproduce HybridModel.init_params exactly, but scale the circuit block by
    q_scale. The rng draw ORDER is identical (circuit, then Wr, then br), so
    q_scale=0.01 reproduces the frozen primary init bit-for-bit; the readout
    init is unchanged across the quantum-init sensitivity."""
    rng = np.random.default_rng(seed)
    w = rng.standard_normal((N_LAYERS, N_QUBITS, 3))
    Wr = 0.01 * rng.standard_normal((1, 4))
    br = 0.01 * rng.standard_normal((1,))
    return hybrid.HybridParams(q_scale * w, Wr, br)


# ---------------- parallel, resumable worker ------------------------------
_W: dict = {}


def _init_worker(dataset: str):
    import pandas as pd
    ds = pd.read_csv(dataset)
    ids = ds["molecule_chembl_id"].astype(str).tolist()
    id2row = {m: i for i, m in enumerate(ids)}
    split = json.load(open(PROCESSED / "bace1_split.json"))
    fl = split["fold_id_lists"]
    _W["y"] = ds["pIC50"].to_numpy(float)
    _W["X"] = np.load(PROCESSED / "bace1_representation_apriori4.npy").astype(np.float64)
    _W["pool"] = fold_rows(fl, id2row, TRAIN_FOLDS)
    _W["test0"] = fold_rows(fl, id2row, [TEST_FOLD])
    _W["pool_size"] = int(_W["pool"].size)
    _W["grid_index"] = {n: k for k, n in enumerate(FULL_GRID)}


def _run_job(job):
    cfg_name, arm, n, r = job
    max_epochs, lr, q_scale, _, _ = CONFIGS[cfg_name]
    X = _W["X"]; y = _W["y"]; pool = _W["pool"]
    k = _W["grid_index"][n]
    ss_seed = SUBSAMPLE_BASE + 1000 * k + r
    in_seed = INIT_BASE + 1000 * k + r
    draw = np.random.default_rng(ss_seed)
    sub = np.sort(draw.choice(pool, size=n, replace=False))
    med, mu, sd = fit_prep(X[sub])
    Xsub = apply_prep(X[sub], med, mu, sd)
    Xte = apply_prep(X[_W["test0"]], med, mu, sd)
    ysub = y[sub]
    t0 = time.perf_counter()
    if arm == "hybrid":
        ip = hybrid_init(in_seed, q_scale)
        res = hybrid.train(Xsub, ysub, init_seed=in_seed, split_seed=in_seed,
                           lr=lr, max_epochs=max_epochs, patience=PATIENCE,
                           init_params=ip)
        yhat = hybrid.HybridModel().predict(res.params, Xte)
        er, se = res.epochs_run, res.stopped_early
    else:
        res = mlp.train(Xsub, ysub, init_seed=in_seed, split_seed=in_seed,
                        lr=lr, max_epochs=max_epochs, patience=PATIENCE,
                        init_scheme="glorot")
        yhat = mlp.forward(res.params, Xte)
        er, se = res.epochs_run, res.stopped_early
    return {"config": cfg_name, "arm": arm, "n": n, "r": r,
            "test_pred": [float(v) for v in yhat],
            "epochs_run": int(er), "stopped_early": bool(se),
            "wall_s": time.perf_counter() - t0}


def _job_key(job) -> str:
    cfg_name, arm, n, r = job
    return f"{cfg_name}:{arm}:{n}:{r}"


def _load_helpers():
    spec = importlib.util.spec_from_file_location(
        "paired52", str(ROOT / "scripts" / "52_paired_test.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main() -> int:
    import multiprocessing as mp
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default=str(PROCESSED / "bace1_dataset.csv"))
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--time-budget-s", type=float, default=10 ** 9)
    ap.add_argument("--checkpoint", default="")
    ap.add_argument("--assemble-only", action="store_true")
    args = ap.parse_args()

    # build job list: hybrid for each sensitivity; classical only where retrained
    jobs = []
    for cfg_name, (_, _, _, arms, _) in CONFIGS.items():
        for arm in arms:
            for n in N_GRID_LOW:
                for r in range(R_REPEATS):
                    jobs.append((cfg_name, arm, n, r))

    ckpt = pathlib.Path(args.checkpoint) if args.checkpoint else \
        (REPORTS / "d064_sensitivities.partial.jsonl")
    done = {}
    if ckpt.exists():
        for line in ckpt.read_text().splitlines():
            line = line.strip()
            if line:
                rec = json.loads(line)
                done[rec["_key"]] = rec
    remaining = [j for j in jobs if _job_key(j) not in done]
    print(f"jobs={len(jobs)} done={len(done)} remaining={len(remaining)} "
          f"workers={args.workers} budget={args.time_budget_s:.0f}s ckpt={ckpt}")

    if remaining and not args.assemble_only:
        ckpt.parent.mkdir(parents=True, exist_ok=True)
        t_start = time.perf_counter()
        fh = open(ckpt, "a")
        with mp.Pool(args.workers, initializer=_init_worker,
                     initargs=(args.dataset,)) as pp:
            for rec in pp.imap_unordered(_run_job, remaining):
                rec["_key"] = f"{rec['config']}:{rec['arm']}:{rec['n']}:{rec['r']}"
                fh.write(json.dumps(rec) + "\n"); fh.flush()
                done[rec["_key"]] = rec
                print(f"  [{len(done)}/{len(jobs)}] {rec['_key']} "
                      f"ep={rec['epochs_run']} ({rec['wall_s']:.0f}s)")
                if time.perf_counter() - t_start > args.time_budget_s:
                    print("[budget] time budget reached; stopping — resume to continue")
                    pp.terminate(); break
        fh.close()

    remaining = [j for j in jobs if _job_key(j) not in done]
    if remaining:
        print(f"INCOMPLETE: {len(remaining)} jobs left; re-run to resume. No report written.")
        return 0

    # ---------------- assemble ----------------
    H = _load_helpers()
    import pandas as pd
    ds = pd.read_csv(args.dataset)
    ids = ds["molecule_chembl_id"].astype(str).tolist()
    id2row = {m: i for i, m in enumerate(ids)}
    y = ds["pIC50"].to_numpy(float)
    split = json.load(open(PROCESSED / "bace1_split.json"))
    fl = split["fold_id_lists"]
    test0 = fold_rows(fl, id2row, [TEST_FOLD])
    yte = y[test0]
    n_test = test0.size
    keep_all = np.arange(n_test)

    def pred(cfg, arm, n, r):
        return np.asarray(done[f"{cfg}:{arm}:{n}:{r}"]["test_pred"], dtype=np.float64)

    # integrity guard: primary_classical reproduces committed Phase-5 classical RMSEs
    clf = json.load(open(REPORTS / "d071_classical_baselines.json"))
    clf_rmse = {(r["n"], r["r"]): r["test_rmse"]
                for r in clf["rows"] if r["model"] == "control25"}
    max_guard = 0.0
    for n in N_GRID_LOW:
        for r in range(R_REPEATS):
            got = float(np.sqrt(((pred("primary_classical", "classical", n, r) - yte) ** 2).mean()))
            max_guard = max(max_guard, abs(got - clf_rmse[(n, r)]))
    assert max_guard < 1e-9, f"primary_classical does not reproduce committed RMSEs: {max_guard}"
    print(f"integrity guard OK: primary_classical reproduces committed RMSEs (max err {max_guard:.2e})")

    def ceiling_hits(cfg, arm, n):
        recs = [done[f"{cfg}:{arm}:{n}:{r}"] for r in range(R_REPEATS)]
        return sum(1 for rc in recs if not rc["stopped_early"])

    def mean_epochs(cfg, arm, n):
        return float(np.mean([done[f"{cfg}:{arm}:{n}:{r}"]["epochs_run"] for r in range(R_REPEATS)]))

    results = {}
    for sens in SENSITIVITIES:
        max_epochs, lr, q_scale, arms, clf_pair = CONFIGS[sens]
        diff_by_n = {}
        per_n_extra = {}
        d065 = {}
        for n in N_GRID_LOW:
            k = {nn: kk for kk, nn in enumerate(FULL_GRID)}[n]
            cl = np.stack([pred(clf_pair, "classical", n, r) for r in range(R_REPEATS)])
            hy = np.stack([pred(sens, "hybrid", n, r) for r in range(R_REPEATS)])
            rc = np.sqrt(((cl - yte) ** 2).mean(axis=1))
            rh = np.sqrt(((hy - yte) ** 2).mean(axis=1))
            diff_by_n[n] = rc - rh
            # D-065 test-set bootstrap (B=1000), trained models fixed
            meds = np.empty(B_TEST)
            for b in range(B_TEST):
                rng = np.random.default_rng(TEST_BOOT_BASE + 1000 * k + b)
                bi = rng.integers(0, n_test, size=n_test)
                yb = yte[bi]
                rcb = np.sqrt(((cl[:, bi] - yb) ** 2).mean(axis=1))
                rhb = np.sqrt(((hy[:, bi] - yb) ** 2).mean(axis=1))
                meds[b] = np.median(rcb - rhb)
            d065[n] = [float(np.percentile(meds, 2.5)), float(np.percentile(meds, 97.5))]
            per_n_extra[n] = {
                "hybrid_mean_epochs": round(mean_epochs(sens, "hybrid", n)),
                "hybrid_ceiling_hits": f"{ceiling_hits(sens, 'hybrid', n)}/{R_REPEATS}",
                "classical_mean_epochs": round(mean_epochs(clf_pair, "classical", n)),
                "classical_ceiling_hits": f"{ceiling_hits(clf_pair, 'classical', n)}/{R_REPEATS}",
            }
        an = H.analyze(diff_by_n, N_GRID_LOW, sens)
        for e in an["per_n"]:
            e.update(per_n_extra[e["n"]])
            e["median_diff_test_boot_ci"] = d065[e["n"]]
        an["verdict_bh"] = H.verdict(an["per_n"])
        an["config"] = {"max_epochs": max_epochs, "lr": lr,
                        "quantum_init_scale": q_scale, "classical_pair": clf_pair}
        results[sens] = an
        print(f"{sens}: verdict={an['verdict_bh']}")

    report = {
        "artifact": "D-064 pre-registered retraining sensitivities (low grid) — Phase 6",
        "generated_utc": _utcnow(),
        "scope": "low grid n in [25,50,100,200,400], R=45; owner-approved narrowing (D-073(c)).",
        "frozen_refs": ["D-064 criterion (unchanged; informs interpretation only)",
                        "D-071 protocol (one knob varied per sensitivity)",
                        "D-073(c) epoch-ceiling confound", "D-065 test-set bootstrap"],
        "verdict_rule": "Sensitivities DO NOT change the D-064 primary MIXED verdict; "
                        "no result is re-interpreted and the criterion is not relaxed.",
        "n6452_at_5000_epochs": "DELIBERATELY NOT RUN (~10 h; D-073 different estimand; "
                                "effect inside test-set noise; D-065 CI straddles zero).",
        "primary_classical_integrity_max_err": max_guard,
        "sensitivities": results,
        "provenance": {
            "classical_baselines_sha256": _sha256_file(REPORTS / "d071_classical_baselines.json"),
            "hybrid_arm_sha256": _sha256_file(REPORTS / "d071_hybrid_arm.json"),
            "paired_test_sha256": _sha256_file(REPORTS / "d064_paired_test.json"),
            "dataset_sha256": _sha256_file(PROCESSED / "bace1_dataset.csv"),
            "omp_num_threads": "1",
        },
    }
    (REPORTS / "d064_sensitivities.json").write_text(json.dumps(report, indent=2))

    # markdown
    md = ["# D-064 — pre-registered retraining sensitivities (low grid)", "",
          "_Scope: n ∈ {25,50,100,200,400}, R=45 (owner-approved narrowing, D-073(c): "
          "~85% of compute is at n=6452 while the claim is low-data). Each sensitivity "
          "varies ONE knob from the frozen D-071 protocol; everything else is frozen. "
          "**These inform interpretation only — the D-064 primary verdict stays MIXED "
          "(`reports/d064_paired_test.*`); no result is re-interpreted.**_", "",
          "diff = RMSE_classical − RMSE_hybrid (diff > 0 ⇒ hybrid better).", "",
          f"Integrity guard: the `primary_classical` pairing baseline reproduces the "
          f"committed Phase-5 classical RMSEs to {max_guard:.1e}.", "",
          "**n=6452 @ 5000 epochs: NOT RUN** — ~10 h; a D-073 different estimand (whole "
          "pool, no subsample-draw variance); the effect is inside test-set noise and its "
          "D-065 bootstrap CI straddles zero.", ""]
    for sens in SENSITIVITIES:
        an = results[sens]
        c = an["config"]
        md.append(f"## {sens} — verdict **{an['verdict_bh']}** "
                  f"(max_epochs={c['max_epochs']}, LR={c['lr']}, "
                  f"q_init={c['quantum_init_scale']}, classical↔`{c['classical_pair']}`)")
        md.append("")
        md.append("| n | median diff [95% CI] | dz [95% CI] | q(BH) | D-065 CI | hyb ceil-hit | clf ceil-hit |")
        md.append("|---:|---|---|---|---|---|---|")
        for e in an["per_n"]:
            md.append(
                f"| {e['n']} | {e['median_diff']:+.4f} [{e['median_ci'][0]:+.4f}, "
                f"{e['median_ci'][1]:+.4f}] | {e['dz']:+.3f} "
                f"[{e['dz_ci_low']:+.3f}, {e['dz_ci_high']:+.3f}] | {e['q_bh']:.2e} | "
                f"[{e['median_diff_test_boot_ci'][0]:+.4f}, {e['median_diff_test_boot_ci'][1]:+.4f}] | "
                f"{e['hybrid_ceiling_hits']} | {e['classical_ceiling_hits']} |")
        md.append("")
    md.append("_The success criterion is applied verbatim per sensitivity; the primary "
              "D-064 verdict (MIXED) is unchanged (D-073(c))._")
    (REPORTS / "d064_sensitivities.md").write_text("\n".join(md) + "\n")

    # manifest
    manifest = {
        "generated_utc": _utcnow(),
        "d064_sensitivities.json": _sha256_file(REPORTS / "d064_sensitivities.json"),
        "d064_sensitivities.md": _sha256_file(REPORTS / "d064_sensitivities.md"),
        "inputs": report["provenance"],
    }
    (REPORTS / "d064_sensitivities.manifest.sha256").write_text(json.dumps(manifest, indent=2))
    print("wrote d064_sensitivities.json/.md/.manifest")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
