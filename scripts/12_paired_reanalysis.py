"""
Phase 9A - paired re-analysis of the Phase 8B final-ring contrast, with
sample-level output, bootstrap confidence intervals and FDR control.

WHY THIS EXISTS
---------------
Two defects in scripts/08b_full_readout_diagnostics.py were found by the
Phase 9A audit:

  1. NOT REPRODUCIBLE. Its `seed_for()` derives seeds from Python's `hash()`
     of strings, which is salted per process (PYTHONHASHSEED). Two runs of
     that script produce different random draws, so the committed CSV cannot
     be regenerated. Verified: hash('A_hist_default_ring') % 100003 returned
     44447, 88118, 96325, 72299 in four fresh interpreters.
  2. NO SAMPLE-LEVEL OUTPUT. Only per-condition aggregates were written, so
     bootstrap confidence intervals are impossible from the artifacts.

This script fixes both and additionally improves the DESIGN:

  - Deterministic seeds via zlib.crc32 (stable across processes).
  - PAIRED comparison: for each (n, depth, init) one set of random
    (weights, features) draws is generated ONCE and BOTH architectures are
    evaluated on exactly the same draws. Phase 8B drew independently per
    architecture, which is the weaker, higher-variance design.
  - Raw per-initialization gradients saved to .npz.
  - Bootstrap CIs on the variance ratio, resampling initializations.
  - Benjamini-Hochberg FDR control across the 32 contrasts.

The original script and its artifacts are left untouched; this is an
additional analysis, not a replacement.

Run:  python3 -I scripts/12_paired_reanalysis.py
"""
from __future__ import annotations

import csv
import json
import pathlib
import platform
import sys
import time
import zlib

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from src.quantum.reference_circuit import ARCHITECTURES, ReferenceCircuit  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "reports" / "phase9a"
OUT.mkdir(parents=True, exist_ok=True)

SEED = 90100          # Phase 9A seed, distinct from Phase 8 and 8B
N_INIT = 200
N_HEADS = 8
N_BOOT = 4000
QUBITS = [4, 6, 8, 10]
DEPTHS = [1, 2, 4, 8]
INITS = {"small_angle_0.01": 0.01, "uniform_0_2pi": None}
PARAM_INDEX = (0, 0, 1)
FEATURE_RANGE = (-np.pi / 2, np.pi / 2)
CONTRASTS = [("pennylane_default", "A_hist_default_ring", "C_corr_default_3p"),
             ("fixed_1", "B_hist_range1_ring", "D_corr_range1_3p")]


def det_seed(*parts) -> np.random.Generator:
    """Deterministic across processes, unlike hash()."""
    key = "|".join(str(p) for p in parts).encode()
    return np.random.default_rng([SEED, zlib.crc32(key)])


def bh_fdr(pvals: np.ndarray, alpha: float = 0.05):
    """Benjamini-Hochberg. Returns (rejected mask, adjusted p-values)."""
    p = np.asarray(pvals, float)
    m = p.size
    order = np.argsort(p)
    ranked = p[order]
    adj = ranked * m / (np.arange(m) + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0, 1)
    out = np.empty(m)
    out[order] = adj
    return out <= alpha, out


def run():
    rows, raw = [], {}
    t0 = time.time()
    total = len(CONTRASTS) * len(QUBITS) * len(DEPTHS) * len(INITS)
    done = 0

    for sched, hist_name, corr_name in CONTRASTS:
        for n in QUBITS:
            heads = np.random.default_rng([SEED, 777, n]).standard_normal(
                (N_HEADS, n)) / np.sqrt(n)
            for L in DEPTHS:
                hist = ReferenceCircuit(n, L, **ARCHITECTURES[hist_name])
                corr = ReferenceCircuit(n, L, **ARCHITECTURES[corr_name])
                for init_name, scale in INITS.items():
                    rng = det_seed(sched, n, L, init_name)

                    # ONE set of draws, shared by both architectures (paired).
                    if scale is None:
                        W = rng.uniform(0, 2 * np.pi, (N_INIT, L, n, 3))
                    else:
                        W = scale * rng.standard_normal((N_INIT, L, n, 3))
                    X = rng.uniform(*FEATURE_RANGE, size=(N_INIT, n))

                    dz_h = np.empty((N_INIT, n))
                    dz_c = np.empty((N_INIT, n))
                    for i in range(N_INIT):
                        dz_h[i] = hist.grad_observables(X[i], W[i], PARAM_INDEX)
                        dz_c[i] = corr.grad_observables(X[i], W[i], PARAM_INDEX)

                    g_h = dz_h @ heads.T          # (N_INIT, N_HEADS)
                    g_c = dz_c @ heads.T

                    v_h = g_h.var(axis=0, ddof=1).mean()
                    v_c = g_c.var(axis=0, ddof=1).mean()
                    ratio = v_c / v_h

                    # Bootstrap over initializations (the resampling unit).
                    brng = np.random.default_rng([SEED, 42, n, L,
                                                  len(sched), len(init_name)])
                    idx = brng.integers(0, N_INIT, size=(N_BOOT, N_INIT))
                    bh = g_h[idx].var(axis=1, ddof=1).mean(axis=1)
                    bc = g_c[idx].var(axis=1, ddof=1).mean(axis=1)
                    br = bc / bh
                    lo, hi = np.percentile(br, [2.5, 97.5])
                    # Two-sided bootstrap p-value for H0: ratio == 1
                    frac_le1 = float((br <= 1.0).mean())
                    pval = 2 * min(frac_le1, 1 - frac_le1)
                    pval = min(max(pval, 1.0 / N_BOOT), 1.0)

                    # How much did pairing help?
                    corr_coef = float(np.corrcoef(g_h[:, 0], g_c[:, 0])[0, 1])

                    key = f"{sched}|n{n}|L{L}|{init_name}"
                    raw[key + "|hist"] = g_h
                    raw[key + "|corr"] = g_c

                    rows.append({
                        "schedule": sched, "hist": hist_name, "corr": corr_name,
                        "n_qubits": n, "n_layers": L, "init": init_name,
                        "n_init": N_INIT, "n_heads": N_HEADS, "n_boot": N_BOOT,
                        "var_hist": float(v_h), "var_corr": float(v_c),
                        "ratio": float(ratio),
                        "ci_lo": float(lo), "ci_hi": float(hi),
                        "p_boot": float(pval),
                        "ci_excludes_1": bool(lo > 1.0 or hi < 1.0),
                        "paired_corr_head0": corr_coef,
                    })
                    done += 1
                    if done % 8 == 0 or done == total:
                        print(f"  [{done:3d}/{total}] {sched:18s} n={n:2d} L={L} "
                              f"{init_name:17s} ratio={ratio:6.2f} "
                              f"CI[{lo:.2f},{hi:.2f}]", flush=True)

    # FDR across the 32 uniform-init contrasts (the set Phase 8B reported)
    sel = [r for r in rows if r["init"] == "uniform_0_2pi"]
    rej, adj = bh_fdr(np.array([r["p_boot"] for r in sel]))
    for r, a, k in zip(sel, adj, rej):
        r["p_bh"] = float(a)
        r["significant_bh"] = bool(k)
    for r in rows:
        r.setdefault("p_bh", "")
        r.setdefault("significant_bh", "")

    print(f"\nelapsed {time.time()-t0:.1f}s")
    return rows, raw


if __name__ == "__main__":
    print("Phase 9A paired re-analysis (deterministic seeds, bootstrap, FDR)\n")
    rows, raw = run()

    csv_path = OUT / "phase9a_paired_final_ring.csv"
    with csv_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    npz_path = OUT / "phase9a_raw_gradients.npz"
    np.savez_compressed(npz_path, **raw)
    prov = {
        "script": "scripts/12_paired_reanalysis.py",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "seed": SEED, "seed_scheme": "zlib.crc32 (process-stable)",
        "design": "PAIRED: both architectures evaluated on identical draws",
        "n_init": N_INIT, "n_heads": N_HEADS, "n_boot": N_BOOT,
        "qubits": QUBITS, "depths": DEPTHS, "inits": dict(INITS),
        "param_index": list(PARAM_INDEX), "feature_range": list(FEATURE_RANGE),
        "bootstrap_unit": "initialization (weights, features) pairs",
        "multiple_comparisons": "Benjamini-Hochberg FDR at alpha=0.05 over the "
                                "32 uniform-init contrasts",
        "supersedes_for_this_contrast": "scripts/08b_full_readout_diagnostics.py "
                                        "(non-reproducible seeds, unpaired, no CIs)",
        "python": platform.python_version(), "numpy": np.__version__,
    }
    (OUT / "phase9a_paired_provenance.json").write_text(json.dumps(prov, indent=2))
    for p in (csv_path, npz_path, OUT / "phase9a_paired_provenance.json"):
        print(f"wrote {p.relative_to(ROOT)}")
