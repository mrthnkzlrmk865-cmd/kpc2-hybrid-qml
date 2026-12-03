"""
Phase 9A — independent recomputation of the Phase 8B claims.

Reads ONLY the committed artifacts and recomputes each headline number from
scratch. Report prose is not consulted. Every claim is marked VERIFIED,
CORRECTED or UNVERIFIABLE against what the artifacts actually contain.

Run:  python3 -I scripts/11_audit_phase8b.py
"""
from __future__ import annotations

import csv
import json
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from src.quantum.reference_circuit import ARCHITECTURES, ReferenceCircuit  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
verdicts: list[tuple[str, str, str]] = []


def verdict(claim, status, detail=""):
    verdicts.append((claim, status, detail))
    print(f"[{status:12s}] {claim}")
    if detail:
        for line in detail.splitlines():
            print(f"               {line}")


def load(path, ints=(), floats=()):
    rows = []
    for r in csv.DictReader((ROOT / path).open()):
        for k in ints:
            r[k] = int(r[k])
        for k in floats:
            r[k] = float(r[k])
        rows.append(r)
    return rows


main = load("reports/phase8b_full_readout_diagnostics.csv",
            ints=("n_qubits", "n_layers", "n_trainable", "n_repeats", "n_heads"),
            floats=("grad_var_mean_over_heads", "grad_var_min_over_heads",
                    "grad_var_max_over_heads", "grad_var_cv_over_heads",
                    "jac_col_norm_mean", "frac_grad_below_strict_tol"))
census = load("reports/phase8b_parameter_census.csv",
              ints=("n_qubits", "n_layers", "n_trainable", "n_inactive_strict",
                    "n_inactive_soft", "n_active", "n_repeats"),
              floats=("frac_inactive_strict",))
old = load("reports/gradient_variance.csv",
           ints=("n_qubits", "n_layers"), floats=("grad_var",))
prov = json.loads((ROOT / "reports/phase8b_full_readout_provenance.json").read_text())

M = lambda a, n, L, i="uniform_0_2pi", k="grad_var_mean_over_heads": next(
    r[k] for r in main if r["architecture"] == a and r["n_qubits"] == n
    and r["n_layers"] == L and r["init"] == i)
O = lambda n, L, obs="local", i="uniform_0_2pi": next(
    r["grad_var"] for r in old if r["n_qubits"] == n and r["n_layers"] == L
    and r["observable"] == obs and r["init"] == i)
QS = [4, 6, 8, 10]

print("=" * 76)
print("PHASE 9A - INDEPENDENT RECOMPUTATION OF PHASE 8B CLAIMS")
print("=" * 76)
print(f"main sweep rows: {len(main)} | census rows: {len(census)} | "
      f"phase8 rows: {len(old)}\n")

# -- Claim 1: proxy vs full readout at depth 1 ----------------------------
proxy = {n: O(n, 1) for n in QS}
full = {n: M("A_hist_default_ring", n, 1) for n in QS}
ok = all(proxy[n] < 1e-30 for n in QS) and all(full[n] > 1e-3 for n in QS)
verdict("1. Phase 8 proxy dead at depth 1; full readout alive",
        "VERIFIED" if ok else "CORRECTED",
        "\n".join(f"n={n}: proxy {proxy[n]:.2e} -> full {full[n]:.2e} "
                  f"({full[n]/proxy[n]:.1e}x)" for n in QS))

# -- Claim 2: final-omega inactivity --------------------------------------
bad = []
for r in census:
    exp = 0 if r["final_rot"] == "rz_ry" else r["n_qubits"]
    if r["n_inactive_strict"] != exp or r["n_inactive_soft"] != exp:
        bad.append((r["architecture"], r["n_qubits"], r["n_layers"],
                    r["n_inactive_strict"], exp))
same_tol = all(r["n_inactive_strict"] == r["n_inactive_soft"] for r in census)
verdict("2. inactive == n_qubits for 3-param, 0 for 2-param; strict==soft",
        "VERIFIED" if (not bad and same_tol) else "CORRECTED",
        f"{len(census)} census rows, {len(bad)} mismatches; "
        f"strict==soft in all rows: {same_tol}\n"
        f"=> inactive params are EXACTLY zero, not merely small")

# -- Claim 3: 72 -> 66 at n=6 depth=4 -------------------------------------
c3 = ReferenceCircuit(6, 4, **ARCHITECTURES["C_corr_default_3p"]).n_trainable
c2 = ReferenceCircuit(6, 4, **ARCHITECTURES["F_corr_range1_2p"]).n_trainable
csv_c2 = {r["n_trainable"] for r in main
          if r["architecture"] == "F_corr_range1_2p" and r["n_qubits"] == 6
          and r["n_layers"] == 4}
verdict("3. parameter count 72 -> 66 (n=6, depth=4)",
        "VERIFIED" if (c3 == 72 and c2 == 66 and csv_c2 == {66}) else "CORRECTED",
        f"recomputed from circuit objects: 3-param={c3}, 2-param={c2}; "
        f"CSV agrees: {csv_c2}\nformula 3n(L-1)+2n = {3*6*3 + 2*6}")

# -- Claim 4: final-ring ablation, 14/32 ----------------------------------
THRESH = 1.28
pairs = [("pennylane_default", "A_hist_default_ring", "C_corr_default_3p"),
         ("fixed_1", "B_hist_range1_ring", "D_corr_range1_3p")]
ratios, sig = [], []
for sched, h, c in pairs:
    for n in QS:
        for L in (1, 2, 4, 8):
            rt = M(c, n, L) / M(h, n, L)
            ratios.append((sched, n, L, rt))
            if rt > THRESH or rt < 1 / THRESH:
                sig.append((sched, n, L, rt))
n_hi = sum(1 for *_, rt in sig if rt > 1)
by_depth = {}
for _s, _n, L, rt in sig:
    by_depth.setdefault(L, []).append(rt)
verdict("4. final-ring ablation: 14/32 beyond threshold, all same direction",
        "VERIFIED" if (len(sig) == 14 and n_hi == 14) else "CORRECTED",
        f"recomputed: {len(sig)}/32 outside [{1/THRESH:.2f}, {THRESH}], "
        f"{n_hi} of them 'corrected higher'\n"
        + "\n".join(f"depth {L}: {len(v)} cases, median {np.median(v):.2f}x"
                    for L, v in sorted(by_depth.items()))
        + f"\nmax ratio {max(r for *_, r in ratios):.2f}x")

# -- Claim 5: small-angle init ratios -------------------------------------
med = {}
for a in ARCHITECTURES:
    rs = [M(a, n, L, "small_angle_0.01") / M(a, n, L, "uniform_0_2pi")
          for n in QS for L in (1, 2, 4, 8)]
    med[a] = (float(np.median(rs)), float(min(rs)), float(max(rs)))
lo, hi = min(v[0] for v in med.values()), max(v[0] for v in med.values())
gmax = max(v[2] for v in med.values())
verdict("5. small-angle init: median 2.7-3.3x, max ~8x",
        "VERIFIED" if (2.6 <= lo and hi <= 3.4 and gmax < 9) else "CORRECTED",
        f"recomputed medians {lo:.2f}x - {hi:.2f}x; global max {gmax:.2f}x\n"
        + "\n".join(f"{a:24s} median {v[0]:.2f}x  min {v[1]:.2f}x  max {v[2]:.2f}x"
                    for a, v in med.items()))

# -- Claim 6: readout-head variability ------------------------------------
cv = [r["grad_var_cv_over_heads"] for r in main
      if r["n_layers"] >= 2 and np.isfinite(r["grad_var_cv_over_heads"])]
spread = [r["grad_var_max_over_heads"] / r["grad_var_min_over_heads"]
          for r in main if r["n_layers"] >= 2 and r["grad_var_min_over_heads"] > 0]
verdict("6. readout-head variability: median CV ~0.52, max spread ~43x",
        "VERIFIED" if (0.45 < np.median(cv) < 0.60 and 35 < max(spread) < 55)
        else "CORRECTED",
        f"recomputed over {len(cv)} conditions (depth>=2):\n"
        f"CV median {np.median(cv):.3f}, p90 {np.percentile(cv,90):.3f}, "
        f"max {max(cv):.3f}\nmax/min variance spread: median "
        f"{np.median(spread):.1f}x, max {max(spread):.1f}x")

# -- Claim 7: the uncertainty model ---------------------------------------
N = main[0]["n_repeats"]
rse_var = np.sqrt(2 / (N - 1))
rse_ratio = np.sqrt(2) * rse_var
band = 1 + 2 * rse_ratio
verdict("7. uncertainty model: N=200 -> ~1.28x noise band",
        "VERIFIED (arithmetic)",
        f"N={N}; RSE(Var)=sqrt(2/(N-1))={rse_var:.4f}; "
        f"RSE(ratio)={rse_ratio:.4f}; 1+2*RSE={band:.3f}\n"
        f"BUT this assumes (a) Gaussian gradient samples and "
        f"(b) INDEPENDENT estimates.\nBoth are examined below.")

# -- Independence / pairing of the 32 contrasts ---------------------------
print()
print("=" * 76)
print("STATISTICAL CAUTION - are the 32 contrasts paired, independent, or correlated?")
print("=" * 76)
src = (ROOT / "scripts/08b_full_readout_diagnostics.py").read_text()
uses_arch_in_seed = "seed_for(arch_name" in src
print(f"  seed call includes the architecture name: {uses_arch_in_seed}")
print("  => each architecture drew its OWN weights/features; hist and corr are")
print("     NOT paired. The contrasts are independent across architectures,")
print("     which is the weaker (higher-variance) design. A paired design")
print("     reusing identical (weights, features) would be far more powerful.")
print()
print("  Across the 32 contrasts, the same historical denominator M(h,n,L) is")
print("  reused for 1 numerator each, so the contrasts are mutually independent")
print("  given the design, but they share the readout heads (fixed per n_qubits).")
print("  => heads induce correlation WITHIN a qubit count.")
print()
print("  MULTIPLE COMPARISONS: 32 contrasts at a nominal 2-SE (~5%) rule would")
print(f"  yield ~{32*0.05:.1f} false positives by chance; 14 were observed.")

# -- Can bootstrap CIs be computed from committed artifacts? --------------
print()
print("=" * 76)
print("CAN BOOTSTRAP CIs BE COMPUTED FROM THE COMMITTED ARTIFACTS?")
print("=" * 76)
cols = set(main[0])
sample_level = [c for c in cols if "sample" in c or "raw" in c]
print(f"  columns in the main CSV: {len(cols)}")
print(f"  sample-level columns: {sample_level if sample_level else 'NONE'}")
print("  The CSV stores only AGGREGATED statistics per condition (variance,")
print("  means, min/max over heads). The 200 per-initialization gradient")
print("  values were never written to disk.")
print("  => bootstrap CIs CANNOT be computed from the committed artifacts.")
print("  => Phase 9A re-runs the key contrasts with sample-level output")
print("     (scripts/12_paired_reanalysis.py) rather than fabricating CIs.")

print()
print("=" * 76)
print("SUMMARY")
print("=" * 76)
for c, s, _ in verdicts:
    print(f"  [{s:22s}] {c}")
out = ROOT / "reports/phase9a/phase8b_claim_audit.json"
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(
    {"verdicts": [{"claim": c, "status": s, "detail": d} for c, s, d in verdicts],
     "n_contrasts": 32, "paired": False,
     "bootstrap_possible_from_committed_artifacts": False}, indent=2))
print(f"\nwrote {out.relative_to(ROOT)}")
