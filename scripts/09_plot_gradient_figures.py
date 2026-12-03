"""
Render the Phase 8 figures from reports/gradient_variance.csv.

Kept separate from the experiment so figures can be restyled without
re-running the sweep. Reads only the committed CSV; computes nothing new.

Run:  python3 -I scripts/09_plot_gradient_figures.py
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
CSV = ROOT / "reports" / "gradient_variance.csv"
FIGS = ROOT / "reports" / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

if not CSV.exists():
    sys.exit(f"missing {CSV}; run scripts/08_gradient_variance.py first")

rows = []
for r in csv.DictReader(CSV.open()):
    r["n_qubits"] = int(r["n_qubits"])
    r["n_layers"] = int(r["n_layers"])
    for k in ("grad_var", "grad_abs_mean"):
        r[k] = float(r[k])
    rows.append(r)

QUBITS = sorted({r["n_qubits"] for r in rows})
DEPTHS = sorted({r["n_layers"] for r in rows})
COLORS = dict(zip(QUBITS, ["#2d6cdf", "#e07b39", "#3f9b5c", "#c0392b"]))


def get(n, L, obs, init):
    return next(r["grad_var"] for r in rows
                if r["n_qubits"] == n and r["n_layers"] == L
                and r["observable"] == obs and r["init"] == init)


fig = plt.figure(figsize=(13.5, 8.2))
gs = fig.add_gridspec(2, 3, hspace=0.42, wspace=0.28)

# -- (a) depth-1 structural zero ------------------------------------------
ax = fig.add_subplot(gs[0, 0])
w = 0.35
xs = np.arange(len(QUBITS))
loc1 = [max(get(n, 1, "local", "uniform_0_2pi"), 1e-34) for n in QUBITS]
glo1 = [get(n, 1, "global", "uniform_0_2pi") for n in QUBITS]
ax.bar(xs - w / 2, loc1, w, label=r"local $\langle Z_0\rangle$", color="#c0392b")
ax.bar(xs + w / 2, glo1, w, label=r"global $\langle Z_0..Z_{n-1}\rangle$", color="#2d6cdf")
ax.set_yscale("log")
ax.set_xticks(xs, [f"n={n}" for n in QUBITS])
ax.set_ylabel(r"Var$[\partial C/\partial\theta_0]$")
ax.set_title("(a) Depth 1: a structurally\nuntrainable parameter", fontsize=10.5)
ax.set_ylim(1e-36, 1e3)
ax.axhspan(1e-36, 1e-28, color="#c0392b", alpha=0.07)
ax.text(len(QUBITS) / 2 - 0.5, 1e-24,
        "machine precision:\ngradient is exactly zero",
        ha="center", fontsize=8, color="#c0392b",
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#c0392b", alpha=0.9))
ax.legend(fontsize=7.5, loc="upper center", framealpha=0.95)
ax.grid(True, axis="y", alpha=0.25)

# -- (b) local vs global, depth >= 2 --------------------------------------
ax = fig.add_subplot(gs[0, 1])
d2 = [d for d in DEPTHS if d >= 2]
for n in QUBITS:
    ax.plot(d2, [get(n, L, "local", "uniform_0_2pi") for L in d2],
            "-o", ms=4, color=COLORS[n], label=f"local n={n}")
    ax.plot(d2, [get(n, L, "global", "uniform_0_2pi") for L in d2],
            "--s", ms=3.5, color=COLORS[n], alpha=0.65)
ax.set_xscale("log", base=2)
ax.set_yscale("log")
ax.set_xlabel("circuit depth")
ax.set_ylabel(r"Var$[\partial C/\partial\theta_0]$")
ax.set_title("(b) Local (solid) vs global (dashed):\nno separation", fontsize=10.5)
ax.legend(fontsize=7, ncol=2)
ax.grid(True, which="both", alpha=0.22)

# -- (c) exponential decay in qubit count ---------------------------------
ax = fig.add_subplot(gs[0, 2])
for obs, mk, lbl in (("local", "-o", "local"), ("global", "--s", "global")):
    ys = [get(n, 4, obs, "uniform_0_2pi") for n in QUBITS]
    ax.plot(QUBITS, ys, mk, ms=5, label=lbl)
ref = [get(4, 4, "local", "uniform_0_2pi") * 2.0 ** (-(n - 4)) for n in QUBITS]
ax.plot(QUBITS, ref, ":", color="grey", lw=2, label=r"$\propto 2^{-n}$ reference")
ax.set_yscale("log")
ax.set_xticks(QUBITS)
ax.set_xlabel("number of qubits")
ax.set_ylabel(r"Var$[\partial C/\partial\theta_0]$")
ax.set_title("(c) Exponential decay in $n$\nis already present (depth 4)", fontsize=10.5)
ax.legend(fontsize=7.5)
ax.grid(True, which="both", alpha=0.22)

# -- (d) initialization comparison ----------------------------------------
ax = fig.add_subplot(gs[1, 0])
for n in QUBITS:
    ratios = [get(n, L, "local", "small_angle_0.01")
              / get(n, L, "local", "uniform_0_2pi") for L in d2]
    ax.plot(d2, ratios, "-o", ms=4, color=COLORS[n], label=f"n={n}")
ax.axhline(1.0, color="grey", ls=":", lw=1.5)
ax.set_xscale("log", base=2)
ax.set_yscale("log")
ax.set_xlabel("circuit depth")
ax.set_ylabel("Var(small-angle) / Var(uniform)")
ax.set_title("(d) Small-angle init raises\ngradient variance 2-35x", fontsize=10.5)
ax.legend(fontsize=7.5)
ax.grid(True, which="both", alpha=0.22)

# -- (e) depth saturation --------------------------------------------------
ax = fig.add_subplot(gs[1, 1])
for n in QUBITS:
    ys = [get(n, L, "local", "uniform_0_2pi") for L in d2]
    ax.plot(d2, np.array(ys) / ys[0], "-o", ms=4, color=COLORS[n], label=f"n={n}")
ax.axhline(1.0, color="grey", ls=":", lw=1.5)
ax.set_xscale("log", base=2)
ax.set_xlabel("circuit depth")
ax.set_ylabel("variance relative to depth 2")
ax.set_title("(e) Depth saturates past 2-4 layers;\nqubit count drives decay", fontsize=10.5)
ax.legend(fontsize=7.5)
ax.grid(True, which="both", alpha=0.22)

# -- (f) the fix -----------------------------------------------------------
ax = fig.add_subplot(gs[1, 2])
ax.axis("off")
ax.text(0.0, 1.0, "(f) Mechanism and fix", fontsize=10.5, weight="bold",
        va="top", transform=ax.transAxes)
ax.text(0.0, 0.88,
        "A full CNOT ring each layer maps, in the\nHeisenberg picture:\n\n"
        r"    $Z_0 \;\rightarrow\; Z_1 Z_2 \cdots Z_{n-1}$"
        "\n\nNo support remains on qubit 0, so every layer-0\n"
        "qubit-0 parameter is exactly untrainable at depth 1.\n\n"
        "Verified three ways:\n"
        "  1. perturbing $w[0,0,:]$ changes cost by $<2\\times10^{-16}$\n"
        "  2. $\\langle Z_0\\rangle$ after ring $=\\langle Z_1Z_2Z_3\\rangle$ before (7e-17)\n"
        "  3. qubits 1-3 keep normal gradients\n\n"
        "FIX: omit the entangling ring in the final layer.\n"
        "   depth-1 variance:  ~1e-32  →  ~3e-1\n\n"
        "Same mechanism explains panel (b): after one ring\n"
        "a single-qubit Z is no longer local, so the\n"
        "local-observable mitigation does not apply here.",
        fontsize=7.9, va="top", transform=ax.transAxes, family="DejaVu Sans")

fig.suptitle("Phase 8 — gradient-concentration diagnostics for the proposed ansatz "
             "(200 random initializations per condition, exact parameter-shift)",
             fontsize=12, y=0.975)
out = FIGS / "gradient_diagnostics_summary.png"
fig.savefig(out, dpi=150, bbox_inches="tight")
print(f"wrote {out.relative_to(ROOT)}")
