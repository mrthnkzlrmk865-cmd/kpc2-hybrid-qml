#!/usr/bin/env python3
"""
Phase 6 — D-064 paired comparison (classical control vs hybrid), run EXACTLY as
frozen. No deviation from D-064/D-065; no re-interpretation of the verdict.

Primary (D-064), per training size n:
  * paired difference diff_i = RMSE_classical_i - RMSE_hybrid_i on the fixed test
    set (fold 0), paired by the matched (k, r) subsample seed; diff_i > 0 => hybrid better.
  * two-sided Wilcoxon signed-rank (H0: median diff = 0);
  * Benjamini-Hochberg FDR (alpha=0.05) across the n-grid; Benjamini-Yekutieli as a sensitivity;
  * Cohen's dz = mean(diff)/sd(diff) with a 95% bootstrap CI, and the median diff
    with a 95% bootstrap CI, at EVERY n.
Success criterion (frozen, applied verbatim): SUPPORTS / FAVORS_CLASSICAL /
INCONCLUSIVE_NULL / MIXED.

D-065 mandatory addition: test-set bootstrap (B_test=1000, seed 20260117+1000k+b)
— resample the fixed-test compounds and recompute the per-n median paired diff
with the trained models held fixed; report a 95% percentile interval alongside.

Pre-registered sensitivities computed here (no retraining of the hybrid needed):
  paired t-test; BY correction; D-059 (exclude the 583 high-spread flagged);
  D-061 (exclude the 517 cross-assay-disagreement > 1 log); D-072 (classical
  SMALL-ANGLE init confound control, reported beside the primary with its
  pre-registered interpretation rule).
The retraining sensitivities (LR {1e-3,3e-3}, epochs {1000,5000}, quantum init
{0.005,0.02}) each require a full hybrid-grid re-run and are produced separately.

Inputs: reports/d071_classical_baselines.json, reports/d071_hybrid_arm.json,
reports/d071_hybrid_fold0_predictions.npz. Classical per-compound fold-0
predictions are re-derived here with the FROZEN protocol + identical seeds and
asserted to reproduce the committed classical RMSEs.

Outputs: reports/d064_paired_test.{json,md} + manifest.
Run: OMP_NUM_THREADS=1 python -I -B scripts/52_paired_test.py
"""
from __future__ import annotations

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

N_GRID_FIXED = [25, 50, 100, 200, 400]
R_REPEATS = 45
SUBSAMPLE_BASE = 20260116
INIT_BASE = 20260201
TEST_BOOT_BASE = 20260117      # D-065
TRAIN_FOLDS = [1, 2, 3, 4]
TEST_FOLD = 0
LR = 1e-2
MAX_EPOCHS = 3000
PATIENCE = 200
B_TEST = 1000                  # D-065
B_CI = 10000                   # bootstrap reps for dz / median CIs
ALPHA = 0.05


def _utcnow() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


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


def rmse_sub(pred, y, idx):
    d = pred[idx] - y[idx]
    return float(np.sqrt(np.mean(d * d)))


def wilcoxon_two_sided(diff):
    from scipy.stats import wilcoxon
    diff = np.asarray(diff, dtype=np.float64)
    if np.allclose(diff, 0.0):
        return 1.0
    try:
        return float(wilcoxon(diff, alternative="two-sided", zero_method="wilcox").pvalue)
    except ValueError:
        return 1.0


def cohen_dz(diff):
    diff = np.asarray(diff, dtype=np.float64)
    sd = diff.std(ddof=1)
    return float(diff.mean() / sd) if sd > 0 else 0.0


def boot_ci(stat_fn, diff, B, seed):
    rng = np.random.default_rng(seed)
    n = len(diff); idx = rng.integers(0, n, size=(B, n))
    vals = np.array([stat_fn(diff[i]) for i in idx])
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def _step_up_q(pvals, factor):
    """Benjamini step-up adjusted q-values. factor=1 -> BH; factor=sum(1/k) -> BY.
    q_(i) = min_{j>=i} ( m*factor/j * p_(j) ), enforced monotone, clipped to 1."""
    p = np.asarray(pvals, dtype=np.float64)
    m = p.size
    order = np.argsort(p)
    ps = p[order]
    ranks = np.arange(1, m + 1)
    raw = ps * (m * factor) / ranks
    # enforce monotone non-increasing from the largest rank downward
    q_sorted = np.minimum.accumulate(raw[::-1])[::-1]
    q_sorted = np.clip(q_sorted, 0.0, 1.0)
    q = np.empty(m)
    q[order] = q_sorted
    return q


def bh_by(pvals):
    p = np.asarray(pvals, dtype=np.float64)
    m = p.size
    c_m = float(np.sum(1.0 / np.arange(1, m + 1)))   # BY harmonic factor
    return _step_up_q(p, 1.0), _step_up_q(p, c_m)


def verdict(per_n):
    """Apply D-064's frozen success criterion verbatim to the primary results."""
    sig_hybrid = []; sig_classical = []
    for e in per_n:
        if e.get("invalid"):
            continue
        if e["q_bh"] < ALPHA:
            if e["median_diff"] > 0 and e["dz_ci_low"] > 0:
                sig_hybrid.append(e["n"])
            elif e["median_diff"] < 0 and e["dz_ci_high"] < 0:
                sig_classical.append(e["n"])
            else:
                e["significant_but_unclassified"] = True
    if not sig_hybrid and not sig_classical:
        # either nothing significant, or significant points not meeting dz-CI direction
        any_sig = any((not e.get("invalid")) and e["q_bh"] < ALPHA for e in per_n)
        return "MIXED" if any_sig and any(e.get("significant_but_unclassified") for e in per_n) \
            else "INCONCLUSIVE_NULL"
    if sig_hybrid and sig_classical:
        return "MIXED"
    return "SUPPORTS" if sig_hybrid else "FAVORS_CLASSICAL"


def analyze(diff_by_n, n_grid, tag):
    """Primary-style analysis for a set of per-n paired-diff vectors."""
    per_n = []
    pvals = []
    for n in n_grid:
        diff = diff_by_n[n]
        p = wilcoxon_two_sided(diff)
        pvals.append(p)
        dz = cohen_dz(diff)
        dz_lo, dz_hi = boot_ci(cohen_dz, diff, B_CI, seed=424242 + n)
        md = float(np.median(diff))
        md_lo, md_hi = boot_ci(lambda d: float(np.median(d)), diff, B_CI, seed=131313 + n)
        per_n.append({"n": n, "R": int(len(diff)), "mean_diff": float(diff.mean()),
                      "median_diff": md, "median_ci": [md_lo, md_hi],
                      "dz": dz, "dz_ci_low": dz_lo, "dz_ci_high": dz_hi,
                      "wilcoxon_p": p})
    q_bh, q_by = bh_by(pvals)
    for e, qb, qy in zip(per_n, q_bh, q_by):
        e["q_bh"] = float(qb); e["q_by"] = float(qy)
    return {"tag": tag, "per_n": per_n, "verdict_bh": verdict(per_n)}


def main() -> int:
    import pandas as pd
    ds = pd.read_csv(PROCESSED / "bace1_dataset.csv")
    ids = ds["molecule_chembl_id"].astype(str).tolist()
    id2row = {m: i for i, m in enumerate(ids)}
    y = ds["pIC50"].to_numpy(float)
    X_all = np.load(PROCESSED / "bace1_representation_apriori4.npy").astype(np.float64)
    split = json.load(open(PROCESSED / "bace1_split.json"))
    fl = split["fold_id_lists"]
    pool = fold_rows(fl, id2row, TRAIN_FOLDS)
    test0 = fold_rows(fl, id2row, [TEST_FOLD])
    pool_size = int(pool.size)
    n_grid = list(N_GRID_FIXED) + [pool_size]
    grid_index = {n: k for k, n in enumerate(n_grid)}
    yte = y[test0]
    n_test = test0.size

    # exclusion masks on the fold-0 test set (D-059, D-061), aligned to test0 order
    flag_hs = ds["flag_high_spread"].to_numpy(bool)[test0]
    flag_ca = ds["cross_assay_disagree_gt1log"].to_numpy(bool)[test0]
    keep_d059 = np.where(~flag_hs)[0]
    keep_d061 = np.where(~flag_ca)[0]
    keep_all = np.arange(n_test)

    clf = json.load(open(REPORTS / "d071_classical_baselines.json"))
    hyb = json.load(open(REPORTS / "d071_hybrid_arm.json"))
    clf_rmse = {(r["n"], r["r"]): r["test_rmse"] for r in clf["rows"] if r["model"] == "control25"}
    hyb_rmse = {(r["n"], r["r"]): r["test_rmse"] for r in hyb["rows"] if r["model"] == "hybrid25"}

    npz = np.load(REPORTS / "d071_hybrid_fold0_predictions.npz", allow_pickle=True)
    hyb_keys = [k for k in npz["keys"]]
    hyb_pred = {k: npz["preds"][i] for i, k in enumerate(hyb_keys)}
    assert np.array_equal(npz["test0_rows"], test0), "hybrid preds test-set order mismatch"
    assert np.allclose(npz["y_true"], yte), "hybrid preds y_true mismatch"

    # re-derive classical fold-0 predictions (frozen protocol + identical seeds),
    # for both the Glorot primary and the D-072 small-angle control
    print("re-deriving classical fold-0 predictions (glorot + small_angle)...")
    clf_pred = {}; clf_pred_sa = {}
    Xte_raw = X_all[test0]
    for n in n_grid:
        k = grid_index[n]
        for r in range(R_REPEATS):
            ss = SUBSAMPLE_BASE + 1000 * k + r
            ins = INIT_BASE + 1000 * k + r
            draw = np.random.default_rng(ss)
            sub = pool.copy() if n >= pool_size else np.sort(draw.choice(pool, size=n, replace=False))
            med, mu, sd = fit_prep(X_all[sub]); Xsub = apply_prep(X_all[sub], med, mu, sd)
            Xte = apply_prep(Xte_raw, med, mu, sd); ysub = y[sub]
            res = mlp.train(Xsub, ysub, init_seed=ins, split_seed=ins, lr=LR,
                            max_epochs=MAX_EPOCHS, patience=PATIENCE, init_scheme="glorot")
            clf_pred[(n, r)] = mlp.forward(res.params, Xte)
            res_sa = mlp.train(Xsub, ysub, init_seed=ins, split_seed=ins, lr=LR,
                               max_epochs=MAX_EPOCHS, patience=PATIENCE, init_scheme="small_angle")
            clf_pred_sa[(n, r)] = mlp.forward(res_sa.params, Xte)
        # consistency guard: re-derived glorot RMSE reproduces the committed value
        for r in range(R_REPEATS):
            got = rmse_sub(clf_pred[(n, r)], yte, keep_all)
            exp = clf_rmse[(n, r)]
            assert abs(got - exp) < 1e-9, f"classical RMSE mismatch n={n} r={r}: {got} vs {exp}"
        print(f"  n={n} classical re-derived + verified vs committed")

    # paired diffs on a given test-compound subset
    def diffs_on(keep, use_sa=False):
        out = {}
        for n in n_grid:
            d = []
            for r in range(R_REPEATS):
                rc = rmse_sub(clf_pred_sa[(n, r)] if use_sa else clf_pred[(n, r)], yte, keep)
                rh = rmse_sub(hyb_pred[f"{n}:{r}"], yte, keep)
                d.append(rc - rh)
            out[n] = np.array(d, dtype=np.float64)
        return out

    # sanity: full-set diffs reproduce committed scalar RMSEs
    primary_diffs = diffs_on(keep_all)
    for n in n_grid:
        for r in range(R_REPEATS):
            assert abs(rmse_sub(hyb_pred[f"{n}:{r}"], yte, keep_all) - hyb_rmse[(n, r)]) < 1e-9

    # validity-gate status from each arm's run; a failed hybrid gate marks n=max INVALID
    clf_gate = clf["validity_gate"]; hyb_gate = hyb["validity_gate"]
    gate_ok = bool(clf_gate["passed"] and hyb_gate["passed"])

    primary = analyze(primary_diffs, n_grid, "primary")
    for e in primary["per_n"]:
        if e["n"] == pool_size and not hyb_gate["passed"]:
            e["invalid"] = True
            e["invalid_reason"] = "hybrid failed the D-071 validity gate at the largest config"
    primary["verdict_bh"] = verdict(primary["per_n"])

    # ---- D-065 test-set bootstrap (B_test=1000) ----
    print("D-065 test-set bootstrap (B_test=1000)...")
    d065 = []
    for n in n_grid:
        k = grid_index[n]
        meds = np.empty(B_TEST)
        cl = np.stack([clf_pred[(n, r)] for r in range(R_REPEATS)])   # (R, n_test)
        hy = np.stack([hyb_pred[f"{n}:{r}"] for r in range(R_REPEATS)])
        for b in range(B_TEST):
            rng = np.random.default_rng(TEST_BOOT_BASE + 1000 * k + b)
            bi = rng.integers(0, n_test, size=n_test)
            yb = yte[bi]
            rc = np.sqrt(((cl[:, bi] - yb) ** 2).mean(axis=1))        # (R,)
            rh = np.sqrt(((hy[:, bi] - yb) ** 2).mean(axis=1))
            meds[b] = np.median(rc - rh)
        d065.append({"n": n, "median_diff_test_boot_ci":
                     [float(np.percentile(meds, 2.5)), float(np.percentile(meds, 97.5))],
                     "median_diff_test_boot_mean": float(meds.mean())})
        print(f"  n={n} test-boot median-diff 95% CI "
              f"[{d065[-1]['median_diff_test_boot_ci'][0]:.4f}, "
              f"{d065[-1]['median_diff_test_boot_ci'][1]:.4f}]")

    # ---- sensitivities ----
    # paired t-test (normality sensitivity) + its BH
    from scipy.stats import ttest_rel
    t_p = []
    for n in n_grid:
        d = primary_diffs[n]
        t_p.append(float(ttest_rel(d, np.zeros_like(d)).pvalue) if d.std() > 0 else 1.0)
    t_bh, _ = bh_by(t_p)

    d059 = analyze(diffs_on(keep_d059), n_grid, "D-059_exclude_flagged")
    d061 = analyze(diffs_on(keep_d061), n_grid, "D-061_exclude_cross_assay")
    d072 = analyze(diffs_on(keep_all, use_sa=True), n_grid, "D-072_classical_small_angle")
    # D-072 interpretation: did any small-n hybrid advantage vs glorot survive vs small-angle?
    d072_note = ("Per D-072: compare the primary (Glorot) verdict with this "
                 "small-angle control. Any small-n hybrid advantage that vanishes "
                 "here is attributed to initialization scale, not the quantum map.")

    report = {
        "artifact": "D-064 paired comparison (classical control vs hybrid) — Phase 6",
        "generated_utc": _utcnow(),
        "frozen_refs": ["D-064 metric/statistic/criterion", "D-065 test-set bootstrap",
                        "D-066 R=45", "D-071 protocol", "D-072 confound control",
                        "D-073 estimand caveats"],
        "estimand_conditionality": ("D-065: the inference is CONDITIONAL on this one fixed "
                                    "test set (fold 0); it does not generalize to new molecules. "
                                    "Comparative, per-trainable-parameter, low-data (D-053, D-015)."),
        "diff_convention": "diff = RMSE_classical - RMSE_hybrid; diff>0 => hybrid better.",
        "n_grid": n_grid, "R": R_REPEATS, "n_test": int(n_test),
        "validity_gates": {"classical_passed": bool(clf_gate["passed"]),
                           "classical_rmse": clf_gate["control_val_rmse"],
                           "hybrid_passed": bool(hyb_gate["passed"]),
                           "hybrid_rmse": hyb_gate["hybrid_val_rmse"],
                           "threshold": clf_gate["threshold"],
                           "both_valid": gate_ok},
        "primary": primary,
        "d065_test_set_bootstrap": {"B_test": B_TEST, "seed_base": TEST_BOOT_BASE, "per_n": d065},
        "sensitivities": {
            "paired_t": {"per_n": [{"n": n, "t_p": p, "t_q_bh": float(q)}
                                   for n, p, q in zip(n_grid, t_p, t_bh)]},
            "BY_correction": {"note": "q_by reported per n inside primary.per_n"},
            "D-059_exclude_flagged": d059,
            "D-061_exclude_cross_assay": d061,
            "D-072_classical_small_angle": {**d072, "interpretation_rule": d072_note},
        },
        "retraining_sensitivities_not_in_this_run": {
            "note": "LR {1e-3,3e-3}, epochs {1000,5000}, quantum init {0.005,0.02} each "
                    "require a full hybrid-grid re-run; produced separately (budget-gated).",
        },
        "success_criterion_verdict": primary["verdict_bh"],
        "provenance": {
            "classical_json_sha256": _sha256_file(REPORTS / "d071_classical_baselines.json"),
            "hybrid_json_sha256": _sha256_file(REPORTS / "d071_hybrid_arm.json"),
            "hybrid_pred_npz_sha256": _sha256_file(REPORTS / "d071_hybrid_fold0_predictions.npz"),
            "dataset_sha256": _sha256_file(PROCESSED / "bace1_dataset.csv"),
            "omp_num_threads": "1",
        },
    }
    REPORTS.mkdir(parents=True, exist_ok=True)
    out_json = REPORTS / "d064_paired_test.json"
    out_json.write_text(json.dumps(report, indent=2))

    def fmt(e):
        inv = " (INVALID)" if e.get("invalid") else ""
        return (f"| {e['n']} | {e['median_diff']:+.4f} "
                f"[{e['median_ci'][0]:+.4f}, {e['median_ci'][1]:+.4f}] | "
                f"{e['dz']:+.3f} [{e['dz_ci_low']:+.3f}, {e['dz_ci_high']:+.3f}] | "
                f"{e['wilcoxon_p']:.3g} | {e['q_bh']:.3g} | {e['q_by']:.3g} |{inv}")
    md = [
        "# D-064 — paired comparison (classical control vs hybrid)", "",
        "_diff = RMSE_classical − RMSE_hybrid (diff > 0 ⇒ hybrid better). Two-sided "
        "Wilcoxon signed-rank per n; BH FDR α=0.05 (BY as sensitivity); Cohen's dz and "
        "median diff with 95% bootstrap CIs. **Result is CONDITIONAL on the fixed test "
        "set (D-065); comparative, per-parameter, low-data only (D-053, D-015).**_", "",
        f"- Validity gates: classical {clf_gate['control_val_rmse']:.4f} "
        f"({'PASS' if clf_gate['passed'] else 'FAIL'}), hybrid "
        f"{hyb_gate['hybrid_val_rmse']:.4f} ({'PASS' if hyb_gate['passed'] else 'FAIL'}); "
        f"threshold ≤ {clf_gate['threshold']}.", "",
        f"## Primary — success criterion verdict: **{primary['verdict_bh']}**", "",
        "| n | median diff [95% CI] | dz [95% CI] | Wilcoxon p | q(BH) | q(BY) |",
        "|---:|---|---|---|---|---|",
    ]
    md += [fmt(e) for e in primary["per_n"]]
    md += ["", "## D-065 test-set bootstrap (B=1000) — median diff 95% CI", "",
           "| n | median-diff test-boot 95% CI |", "|---:|---|"]
    md += [f"| {e['n']} | [{e['median_diff_test_boot_ci'][0]:+.4f}, "
           f"{e['median_diff_test_boot_ci'][1]:+.4f}] |" for e in d065]
    md += ["", "## Sensitivities (verdicts)", "",
           f"- paired t-test: q(BH) per n in the JSON.",
           f"- D-059 (exclude {int(flag_hs.sum())} high-spread flagged): **{d059['verdict_bh']}**.",
           f"- D-061 (exclude {int(flag_ca.sum())} cross-assay > 1 log): **{d061['verdict_bh']}**.",
           f"- D-072 (classical small-angle init control): **{d072['verdict_bh']}**. {d072_note}",
           "- Retraining sensitivities (LR, epochs, quantum init) require full hybrid "
           "re-runs and are produced separately (budget-gated).", "",
           "_No number is hand-tuned; the success criterion is applied verbatim and the "
           "verdict is not re-interpreted (D-064)._"]
    (REPORTS / "d064_paired_test.md").write_text("\n".join(md) + "\n")

    manifest = {"generated_utc": _utcnow(),
                "d064_paired_test.json": _sha256_file(out_json),
                "d064_paired_test.md": _sha256_file(REPORTS / "d064_paired_test.md"),
                "inputs": report["provenance"]}
    (REPORTS / "d064_paired_test.manifest.sha256").write_text(json.dumps(manifest, indent=2))
    print(f"\nVERDICT: {primary['verdict_bh']}")
    print(f"wrote d064_paired_test.json/.md/.manifest")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
