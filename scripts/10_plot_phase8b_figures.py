"""
Render the Phase 8B figure from the committed CSVs. Computes nothing new
except the Phase 8 comparison values, which are read from the Phase 8 CSV.

Run:  python3 -I scripts/10_plot_phase8b_figures.py
"""
from __future__ import annotations

import csv
import pathlib
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
FIGS = ROOT / "reports" / "figures"
FIGS.mkdir(parents=True, exist_ok=True)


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
            ints=("n_qubits", "n_layers", "n_trainable"),
            floats=("grad_var_mean_over_heads", "grad_var_min_over_heads",
                    "grad_var_max_over_heads", "jac_col_norm_mean"))
census = load("reports/phase8b_parameter_census.csv",
              ints=("n_qubits", "n_layers", "n_trainable",
                    "n_inactive_strict", "n_active"))
old = load("reports/gradient_variance.csv",
           ints=("n_qubits", "n_layers"), floats=("grad_var",))

ARCH = ["A_hist_default_ring", "B_hist_range1_ring", "C_corr_default_3p",
        "D_corr_range1_3p", "E_corr_default_2p", "F_corr_range1_2p"]
SHORT = {"A_hist_default_ring": "A hist/default", "B_hist_range1_ring": "B hist/range1",
         "C_corr_default_3p": "C corr/default 3p", "D_corr_range1_3p": "D corr/range1 3p",
         "E_corr_default_2p": "E corr/default 2p", "F_corr_range1_2p": "F corr/range1 2p"}
COL = dict(zip(ARCH, ["#8e44ad", "#c0392b", "#2d6cdf", "#16a085", "#e07b39", "#3f9b5c"]))
QS = [4, 6, 8, 10]


def M(a, n, L, i="uniform_0_2pi", key="grad_var_mean_over_heads"):
    return next(r[key] for r in main if r["architecture"] == a
                and r["n_qubits"] == n and r["n_layers"] == L and r["init"] == i)


def O(n, L, obs="local", i="uniform_0_2pi"):
    return next(r["grad_var"] for r in old if r["n_qubits"] == n
                and r["n_layers"] == L and r["observable"] == obs and r["init"] == i)


fig = plt.figure(figsize=(14, 8.6))
gs = fig.add_gridspec(2, 3, hspace=0.46, wspace=0.30)

# -- (a) the proxy artifact ------------------------------------------------
ax = fig.add_subplot(gs[0, 0])
xs = np.arange(len(QS))
proxy = [max(O(n, 1), 1e-34) for n in QS]
full = [M("A_hist_default_ring", n, 1) for n in QS]
ax.bar(xs - 0.2, proxy, 0.4, color="#c0392b", label=r"Phase 8 proxy: $\langle Z_0\rangle$ only")
ax.bar(xs + 0.2, full, 0.4, color="#2d6cdf", label="Phase 8B: full readout")
ax.set_yscale("log"); ax.set_ylim(1e-36, 1e3)
ax.set_xticks(xs, [f"n={n}" for n in QS])
ax.set_ylabel(r"Var$[\partial C/\partial\theta_{0,0,\theta}]$")
ax.set_title("(a) The Phase 8 'dead parameter'\nwas a proxy artifact (depth 1)", fontsize=10.5)
ax.legend(fontsize=7, loc="lower center")
ax.grid(True, axis="y", alpha=0.25)

# -- (b) final-ring removal ------------------------------------------------
ax = fig.add_subplot(gs[0, 1])
depths = [1, 2, 4, 8]
for sched, h, c, mk in (("default", "A_hist_default_ring", "C_corr_default_3p", "-o"),
                        ("range 1", "B_hist_range1_ring", "D_corr_range1_3p", "--s")):
    for n in QS:
        ax.plot(depths, [M(c, n, L) / M(h, n, L) for L in depths], mk, ms=4,
                color=COL[c if sched == "default" else "D_corr_range1_3p"],
                alpha=0.45 + 0.14 * QS.index(n))
ax.axhline(1.0, color="k", ls=":", lw=1.4)
ax.axhspan(1 / 1.28, 1.28, color="grey", alpha=0.18)
ax.text(5.2, 1.0, "noise band\n(N=200)", fontsize=7, ha="center", va="center")
ax.set_xscale("log", base=2); ax.set_yscale("log")
ax.set_xlabel("circuit depth"); ax.set_ylabel("Var(no final ring) / Var(full ring)")
ax.set_title("(b) Removing the final ring RAISES\ngradient variance at shallow depth", fontsize=10.5)
ax.grid(True, which="both", alpha=0.22)

# -- (c) scaling in qubit count -------------------------------------------
ax = fig.add_subplot(gs[0, 2])
for a in ARCH:
    ax.plot(QS, [M(a, n, 4) for n in QS], "-o", ms=4, color=COL[a], label=SHORT[a])
ref = [M("A_hist_default_ring", 4, 4) * 2.0 ** (-(n - 4)) for n in QS]
ax.plot(QS, ref, ":", color="grey", lw=2, label=r"$\propto 2^{-n}$")
ax.set_yscale("log"); ax.set_xticks(QS)
ax.set_xlabel("number of qubits"); ax.set_ylabel("head-averaged gradient variance")
ax.set_title("(c) Consistent with exponential\nconcentration over 4-10 qubits (depth 4)", fontsize=10.5)
ax.legend(fontsize=6.3, ncol=2); ax.grid(True, which="both", alpha=0.22)

# -- (d) inactive parameters ----------------------------------------------
ax = fig.add_subplot(gs[1, 0])
xs = np.arange(len(ARCH))
vals, labels = [], []
for a in ARCH:
    sub = [r for r in census if r["architecture"] == a and r["n_qubits"] == 6
           and r["n_layers"] == 4 and r["init"] == "uniform_0_2pi"][0]
    vals.append(sub["n_inactive_strict"])
    labels.append(f"{sub['n_inactive_strict']}/{sub['n_trainable']}")
bars = ax.bar(xs, vals, color=[COL[a] for a in ARCH])
for b, lab in zip(bars, labels):
    ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.12, lab,
            ha="center", fontsize=7.5)
ax.set_xticks(xs, [SHORT[a].split()[0] for a in ARCH])
ax.set_ylabel("structurally inactive parameters")
ax.set_ylim(0, max(vals) * 1.35 + 0.5)
ax.set_title("(d) Final-layer $\\omega$ is inert in every\n3-param variant (n=6, depth 4)", fontsize=10.5)
ax.grid(True, axis="y", alpha=0.25)

# -- (e) readout-head sensitivity -----------------------------------------
ax = fig.add_subplot(gs[1, 1])
for a in ("A_hist_default_ring", "C_corr_default_3p", "E_corr_default_2p"):
    lo = [M(a, n, 4, key="grad_var_min_over_heads") for n in QS]
    hi = [M(a, n, 4, key="grad_var_max_over_heads") for n in QS]
    mid = [M(a, n, 4) for n in QS]
    ax.fill_between(QS, lo, hi, color=COL[a], alpha=0.22)
    ax.plot(QS, mid, "-o", ms=4, color=COL[a], label=SHORT[a])
ax.set_yscale("log"); ax.set_xticks(QS)
ax.set_xlabel("number of qubits"); ax.set_ylabel("gradient variance")
ax.set_title("(e) Spread across 8 random readout\nheads (shaded) is large", fontsize=10.5)
ax.legend(fontsize=6.8); ax.grid(True, which="both", alpha=0.22)

# -- (f) summary text ------------------------------------------------------
ax = fig.add_subplot(gs[1, 2]); ax.axis("off")
ax.text(0.0, 1.0, "(f) Phase 8B outcome", fontsize=10.5, weight="bold",
        va="top", transform=ax.transAxes)
ax.text(0.0, 0.90,
        "1. Phase 8's depth-1 'dead parameter' does NOT\n"
        "   exist under the real readout. It was an artifact\n"
        "   of measuring a single observable.\n\n"
        "2. The final layer's RZ($\\omega$) IS exactly inert --\n"
        "   in EVERY variant tested, with or without a final\n"
        "   ring. CNOT is Clifford, so an all-Z measurement\n"
        "   stays diagonal, and RZ is diagonal too.\n"
        "   Cost: n of 3nL parameters (8-33%).\n\n"
        "3. Removing the final entangling ring still helps,\n"
        "   but for a different reason than Phase 8 gave:\n"
        "   it raises gradient variance ~2-10x at depth 1-2\n"
        "   (14/32 conditions beyond noise), and saves n\n"
        "   two-qubit gates.\n\n"
        "4. Gradient variance is consistent with exponential\n"
        "   concentration over 4-10 qubits. Four qubit counts\n"
        "   do not establish a universal law.\n\n"
        "5. Conclusions must not rest on one readout head:\n"
        "   variance varies up to 43x across heads.",
        fontsize=7.8, va="top", transform=ax.transAxes)

fig.suptitle("Phase 8B - full-readout gradient diagnostics "
             "(200 initializations/condition, 8 readout heads, exact parameter-shift)",
             fontsize=12, y=0.975)
out = FIGS / "phase8b_gradient_variance.png"
fig.savefig(out, dpi=150, bbox_inches="tight")
print(f"wrote {out.relative_to(ROOT)}")
