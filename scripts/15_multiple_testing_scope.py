"""
Phase 9A.1 - multiple-testing scope correction for the final-ring contrast.

Phase 9A adjusted p-values for ONLY the 32 uniform-initialization contrasts
(scripts/12_paired_reanalysis.py selects `init == "uniform_0_2pi"` before
calling BH). That was a scope error: the RECOMMENDED architecture (D-022,
D-029) uses small-angle initialization, so the uniform family is not the
evidence base for it.

This script recomputes, from the raw NPZ where possible and from the stored
p_boot otherwise:

  * BH-FDR over the 32 small-angle contrasts   (PRIMARY family)
  * BH-FDR over the 32 uniform contrasts       (secondary)
  * BH-FDR over all 64 contrasts               (sensitivity)
  * BY-FDR over each of the above              (dependence-robust sensitivity)

It writes a NEW file and leaves every original value untouched.

Run:  python3 -I scripts/15_multiple_testing_scope.py
"""
from __future__ import annotations

import csv
import hashlib
import json
import pathlib
import platform
import sys
import time

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = ROOT / "reports/phase9a/phase9a_paired_final_ring.csv"
NPZ = ROOT / "reports/phase9a/phase9a_raw_gradients.npz"
OUT = ROOT / "reports/phase9a"


def bh(p):
    """Benjamini-Hochberg adjusted p-values."""
    p = np.asarray(p, float); m = p.size
    o = np.argsort(p); r = p[o]
    adj = np.minimum.accumulate((r * m / (np.arange(m) + 1))[::-1])[::-1]
    out = np.empty(m); out[o] = np.clip(adj, 0, 1)
    return out


def by(p):
    """Benjamini-Yekutieli: BH inflated by the harmonic number c(m).
    Valid under ARBITRARY dependence between tests."""
    p = np.asarray(p, float); m = p.size
    c = np.sum(1.0 / np.arange(1, m + 1))
    return np.clip(bh(p) * c, 0, 1), c


rows = list(csv.DictReader(SRC.open()))
for r in rows:
    r["p_boot"] = float(r["p_boot"]); r["ratio"] = float(r["ratio"])
    r["n_qubits"] = int(r["n_qubits"]); r["n_layers"] = int(r["n_layers"])

print("=" * 76)
print("PHASE 9A.1 - MULTIPLE-TESTING SCOPE CORRECTION")
print("=" * 76)
print(f"source CSV rows: {len(rows)}  (original values preserved, not modified)")

# ---- verify p_boot against the raw samples before adjusting anything ----
z = np.load(NPZ)
SEED, N_BOOT = 90100, 4000
worst = 0.0
for r in rows:
    key = f"{r['schedule']}|n{r['n_qubits']}|L{r['n_layers']}|{r['init']}"
    gh, gc = z[key + "|hist"], z[key + "|corr"]
    brng = np.random.default_rng([SEED, 42, r["n_qubits"], r["n_layers"],
                                  len(r["schedule"]), len(r["init"])])
    idx = brng.integers(0, gh.shape[0], size=(N_BOOT, gh.shape[0]))
    br = (gc[idx].var(axis=1, ddof=1).mean(axis=1)
          / gh[idx].var(axis=1, ddof=1).mean(axis=1))
    f = float((br <= 1.0).mean())
    p = min(max(2 * min(f, 1 - f), 1.0 / N_BOOT), 1.0)
    worst = max(worst, abs(p - r["p_boot"]))
print(f"max |p_boot recomputed from raw NPZ - stored| = {worst:.3e}  "
      f"({'exact' if worst == 0 else 'MISMATCH'})\n")

FAMILIES = {
    "primary_small_angle": [r for r in rows if r["init"] == "small_angle_0.01"],
    "secondary_uniform": [r for r in rows if r["init"] == "uniform_0_2pi"],
    "sensitivity_combined": rows,
}

print(f"{'family':24s} {'m':>4} {'BH sig':>7} {'>1':>4} {'<1':>4} "
      f"{'BY sig':>7} {'>1':>4} {'<1':>4} {'c(m)':>6}")
summary = {}
annot: dict[int, dict] = {}
for name, fam in FAMILIES.items():
    p = np.array([r["p_boot"] for r in fam])
    a_bh = bh(p); a_by, c = by(p)
    sig_bh, sig_by = a_bh <= 0.05, a_by <= 0.05
    up = np.array([r["ratio"] > 1 for r in fam])
    summary[name] = dict(
        m=len(fam), bh_sig=int(sig_bh.sum()),
        bh_up=int((sig_bh & up).sum()), bh_down=int((sig_bh & ~up).sum()),
        by_sig=int(sig_by.sum()),
        by_up=int((sig_by & up).sum()), by_down=int((sig_by & ~up).sum()),
        c_m=float(c))
    s = summary[name]
    print(f"{name:24s} {s['m']:>4} {s['bh_sig']:>7} {s['bh_up']:>4} "
          f"{s['bh_down']:>4} {s['by_sig']:>7} {s['by_up']:>4} "
          f"{s['by_down']:>4} {c:>6.3f}")
    for r, pb, pby, kb, ky in zip(fam, a_bh, a_by, sig_bh, sig_by):
        d = annot.setdefault(id(r), {})
        d[f"p_bh_{name}"] = float(pb)
        d[f"sig_bh_{name}"] = bool(kb)
        d[f"p_by_{name}"] = float(pby)
        d[f"sig_by_{name}"] = bool(ky)

print()
print("CROSS-CHECK against the values supplied in the Phase 9A.1 brief:")
exp = {"primary_small_angle": (21, 17, 4), "secondary_uniform": (18, 15, 3),
       "sensitivity_combined": (39, 32, 7)}
for k, (e_s, e_u, e_d) in exp.items():
    s = summary[k]
    ok = (s["bh_sig"], s["bh_up"], s["bh_down"]) == (e_s, e_u, e_d)
    print(f"  {k:24s} expected {e_s}/{e_u}/{e_d}  got "
          f"{s['bh_sig']}/{s['bh_up']}/{s['bh_down']}  "
          f"{'MATCH' if ok else 'DISCREPANCY'}")

# ---- n=6 operating point, both initializations --------------------------
print()
print("=" * 76)
print("n=6 OPERATING POINT - final-ring omission, BOTH initializations")
print("=" * 76)
print(f"{'depth':>5} {'init':18s} {'schedule':18s} {'ratio':>7} {'p_BH(family)':>13} {'verdict':>10}")
n6 = []
for L in (1, 2, 4, 8):
    for init in ("small_angle_0.01", "uniform_0_2pi"):
        fam = "primary_small_angle" if init == "small_angle_0.01" else "secondary_uniform"
        for sched in ("fixed_1", "pennylane_default"):
            r = next(x for x in rows if x["n_qubits"] == 6 and x["n_layers"] == L
                     and x["init"] == init and x["schedule"] == sched)
            a = annot[id(r)]
            sig = a[f"sig_bh_{fam}"]
            v = ("HIGHER" if r["ratio"] > 1 else "LOWER") if sig else "ns"
            n6.append((L, init, sched, r["ratio"], a[f"p_bh_{fam}"], v))
            print(f"{L:>5} {init:18s} {sched:18s} {r['ratio']:>7.2f} "
                  f"{a[f'p_bh_{fam}']:>13.4f} {v:>10}")

# ---- supplementary: correlation across ALL heads ------------------------
print()
print("=" * 76)
print("SUPPLEMENTARY: paired correlation using ALL 8 heads (not head 0 only)")
print("=" * 76)
corr_all = {}
for r in rows:
    key = f"{r['schedule']}|n{r['n_qubits']}|L{r['n_layers']}|{r['init']}"
    gh, gc = z[key + "|hist"], z[key + "|corr"]
    cs = [np.corrcoef(gh[:, h], gc[:, h])[0, 1] for h in range(gh.shape[1])]
    corr_all[id(r)] = float(np.mean(cs))
for nm, sub in (("all 64", rows),
                ("small-angle", [r for r in rows if r["init"] == "small_angle_0.01"]),
                ("uniform", [r for r in rows if r["init"] == "uniform_0_2pi"])):
    v = [corr_all[id(r)] for r in sub]
    h0 = [float(r["paired_corr_head0"]) for r in sub]
    print(f"  {nm:12s} mean-over-heads: median {np.median(v):+.3f} "
          f"[{min(v):+.3f},{max(v):+.3f}]   head0-only: median {np.median(h0):+.3f} "
          f"[{min(h0):+.3f},{max(h0):+.3f}]")

# ---- write the new CSV ---------------------------------------------------
fields = list(rows[0].keys()) + ["paired_corr_mean_all_heads"] + sorted(
    {k for d in annot.values() for k in d})
out_csv = OUT / "phase9a_multiple_testing_scope_audit.csv"
with out_csv.open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fields)
    w.writeheader()
    for r in rows:
        rec = dict(r)
        rec["paired_corr_mean_all_heads"] = corr_all[id(r)]
        rec.update(annot[id(r)])
        w.writerow(rec)

prov = {
    "script": "scripts/15_multiple_testing_scope.py",
    "script_sha256": hashlib.sha256(
        pathlib.Path(__file__).read_bytes()).hexdigest(),
    "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    "inputs": {
        p.name: hashlib.sha256(p.read_bytes()).hexdigest()
        for p in (SRC, NPZ)},
    "p_boot_reverified_from_raw_npz": {"max_abs_diff": worst},
    "families": summary,
    "primary_family": "primary_small_angle",
    "primary_family_rationale":
        "D-022/D-029 recommend 0.01*randn initialization, so the small-angle "
        "contrasts are the evidence base for the recommended architecture. "
        "Phase 9A adjusted only the uniform family.",
    "bh_alpha": 0.05,
    "by_note": "Benjamini-Yekutieli valid under arbitrary dependence; readout "
               "heads are shared across conditions with the same n_qubits, "
               "which induces dependence.",
    "n6_operating_point": [
        {"depth": L, "init": i, "schedule": s, "ratio": rt, "p_bh": p, "verdict": v}
        for (L, i, s, rt, p, v) in n6],
    "python": platform.python_version(), "numpy": np.__version__,
}
(OUT / "phase9a_multiple_testing_provenance.json").write_text(
    json.dumps(prov, indent=2))
out_hash = hashlib.sha256(out_csv.read_bytes()).hexdigest()
(OUT / "phase9a_multiple_testing_provenance.json").write_text(
    json.dumps({**prov, "output_sha256": {out_csv.name: out_hash}}, indent=2))
print(f"\nwrote {out_csv.relative_to(ROOT)}  sha256 {out_hash[:32]}")
print(f"wrote reports/phase9a/phase9a_multiple_testing_provenance.json")
