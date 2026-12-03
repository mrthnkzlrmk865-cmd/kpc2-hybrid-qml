"""
Phase 8 (partial): gradient-concentration diagnostics for the proposed ansatz.

WHY THIS CAN RUN BEFORE ANY DATA EXISTS
---------------------------------------
Gradient variance at initialization depends on the ansatz, the observable and
the initialization distribution. It does not depend on the training labels.
So this experiment is independent of ChEMBL data availability and is run first.

PROTOCOL (following the standard barren-plateau measurement protocol of
McClean et al. 2018, adapted to this project's ansatz)
------------------------------------------------------------------------
For each condition (n_qubits, n_layers, observable, initialization):
  repeat N_REPEATS times:
      draw weights from the initialization distribution
      draw an input feature vector from U(-pi/2, pi/2), which is the output
        range of the architecture's `tanh * pi/2` bottleneck
      compute the exact parameter-shift derivative of the cost with respect to
        ONE fixed parameter (layer 0, qubit 0, the RY angle)
  report Var[gradient], mean|gradient|, and max|gradient| over the repeats.

The fixed-parameter convention matters: variance is taken over random
initializations, not over parameters within one circuit.

WHAT THIS EXPERIMENT CAN AND CANNOT CONCLUDE
--------------------------------------------
CAN: whether, over the tested range, gradient magnitude for this specific
     ansatz concentrates as qubit count or depth grows, and whether the local
     observable shows weaker concentration than the global one.
CANNOT: that barren plateaus are "eliminated" or "solved". Absence of
     concentration at 4-10 qubits is NOT evidence about large-qubit behaviour,
     and this measures initialization only, not the full optimization
     trajectory. Report it as measured, bounded by the tested range.

Run:  python3 -I scripts/08_gradient_variance.py
Outputs: reports/gradient_variance.csv, reports/figures/gradient_variance.png
"""
from __future__ import annotations

import json
import pathlib
import platform
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.quantum.numpy_sim import (  # noqa: E402
    QuantumLayer, small_angle_init, uniform_init,
)

ROOT = pathlib.Path(__file__).resolve().parents[1]
REPORTS = ROOT / "reports"
FIGS = REPORTS / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

# ---- experiment configuration (recorded in the output for reproducibility)
SEED = 20261201
N_REPEATS = 200
QUBIT_COUNTS = [4, 6, 8, 10]
LAYER_COUNTS = [1, 2, 4, 8, 16]
OBSERVABLES = ["local", "global"]
INITS = {"small_angle_0.01": 0.01, "uniform_0_2pi": None}
PARAM_INDEX = (0, 0, 1)        # layer 0, qubit 0, RY angle of Rot
FEATURE_RANGE = (-np.pi / 2, np.pi / 2)   # matches tanh * pi/2 bottleneck
DATA_REUPLOADING = True


def run() -> list[dict]:
    rows: list[dict] = []
    t0 = time.time()
    total = (len(QUBIT_COUNTS) * len(LAYER_COUNTS)
             * len(OBSERVABLES) * len(INITS))
    done = 0

    for n in QUBIT_COUNTS:
        for L in LAYER_COUNTS:
            for obs in OBSERVABLES:
                for init_name, scale in INITS.items():
                    # Independent seed per condition, derived from SEED so the
                    # whole experiment is reproducible from one integer.
                    rng = np.random.default_rng(
                        [SEED, n, L, OBSERVABLES.index(obs),
                         list(INITS).index(init_name)]
                    )
                    layer = QuantumLayer(
                        n, L,
                        data_reuploading=DATA_REUPLOADING,
                        observable=obs,
                    )
                    grads = np.empty(N_REPEATS)
                    for i in range(N_REPEATS):
                        if scale is None:
                            w = uniform_init(L, n, rng)
                        else:
                            w = small_angle_init(L, n, scale, rng)
                        x = rng.uniform(*FEATURE_RANGE, size=n)
                        grads[i] = layer.grad_param(x, w, PARAM_INDEX)

                    rows.append({
                        "n_qubits": n,
                        "n_layers": L,
                        "observable": obs,
                        "init": init_name,
                        "n_params": layer.n_params,
                        "n_repeats": N_REPEATS,
                        "grad_var": float(np.var(grads, ddof=1)),
                        "grad_std": float(np.std(grads, ddof=1)),
                        "grad_abs_mean": float(np.mean(np.abs(grads))),
                        "grad_abs_max": float(np.max(np.abs(grads))),
                        "grad_mean": float(np.mean(grads)),
                    })
                    done += 1
                    print(f"  [{done:3d}/{total}] n={n:2d} L={L:2d} {obs:6s} "
                          f"{init_name:17s} Var={rows[-1]['grad_var']:.3e}",
                          flush=True)
    print(f"\nelapsed: {time.time() - t0:.1f}s")
    return rows


def write_csv(rows: list[dict]) -> pathlib.Path:
    import csv
    path = REPORTS / "gradient_variance.csv"
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    return path


def write_provenance(rows: list[dict]) -> pathlib.Path:
    meta = {
        "script": "scripts/08_gradient_variance.py",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "seed": SEED,
        "n_repeats": N_REPEATS,
        "qubit_counts": QUBIT_COUNTS,
        "layer_counts": LAYER_COUNTS,
        "observables": OBSERVABLES,
        "inits": {k: v for k, v in INITS.items()},
        "param_index": list(PARAM_INDEX),
        "feature_range": list(FEATURE_RANGE),
        "data_reuploading": DATA_REUPLOADING,
        "simulator": "src/quantum/numpy_sim.py (validated by scripts/test_numpy_sim.py)",
        "python": platform.python_version(),
        "numpy": np.__version__,
        "n_conditions": len(rows),
    }
    path = REPORTS / "gradient_variance_provenance.json"
    path.write_text(json.dumps(meta, indent=2))
    return path


def plot(rows: list[dict]) -> pathlib.Path | None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:  # pragma: no cover
        print(f"plotting skipped: {exc}")
        return None

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    for ax, init_name in zip(axes, INITS):
        for obs, ls in (("local", "-"), ("global", "--")):
            for n in QUBIT_COUNTS:
                xs, ys = [], []
                for r in rows:
                    if (r["init"] == init_name and r["observable"] == obs
                            and r["n_qubits"] == n):
                        xs.append(r["n_layers"])
                        ys.append(r["grad_var"])
                order = np.argsort(xs)
                ax.plot(np.array(xs)[order], np.array(ys)[order],
                        ls, marker="o", ms=4,
                        label=f"{obs}, n={n}")
        ax.set_yscale("log")
        ax.set_xscale("log", base=2)
        ax.set_xlabel("circuit depth (n_layers)")
        ax.set_title(f"init: {init_name}")
        ax.grid(True, which="both", alpha=0.25)
    axes[0].set_ylabel(r"Var$[\partial C/\partial\theta_0]$")
    axes[1].legend(fontsize=7, ncol=2, loc="lower left")
    fig.suptitle("Gradient variance of the proposed ansatz "
                 f"({N_REPEATS} random initializations per point)", fontsize=11)
    fig.tight_layout()
    path = FIGS / "gradient_variance.png"
    fig.savefig(path, dpi=150)
    return path


def summarize(rows: list[dict]) -> None:
    print("\n=== Local vs global at matched (n, L), uniform init ===")
    print(f"{'n':>3} {'L':>3} {'Var local':>12} {'Var global':>12} {'ratio':>9}")
    for n in QUBIT_COUNTS:
        for L in LAYER_COUNTS:
            loc = next(r for r in rows if r["n_qubits"] == n and r["n_layers"] == L
                       and r["observable"] == "local" and r["init"] == "uniform_0_2pi")
            glo = next(r for r in rows if r["n_qubits"] == n and r["n_layers"] == L
                       and r["observable"] == "global" and r["init"] == "uniform_0_2pi")
            ratio = loc["grad_var"] / glo["grad_var"] if glo["grad_var"] > 0 else float("inf")
            print(f"{n:>3} {L:>3} {loc['grad_var']:>12.3e} "
                  f"{glo['grad_var']:>12.3e} {ratio:>9.1f}x")


if __name__ == "__main__":
    print("Phase 8 gradient-concentration diagnostics")
    print(f"conditions: {len(QUBIT_COUNTS)}x{len(LAYER_COUNTS)}x"
          f"{len(OBSERVABLES)}x{len(INITS)}, {N_REPEATS} repeats each\n")
    rows = run()
    csv_path = write_csv(rows)
    prov_path = write_provenance(rows)
    fig_path = plot(rows)
    summarize(rows)
    print(f"\nwrote {csv_path.relative_to(ROOT)}")
    print(f"wrote {prov_path.relative_to(ROOT)}")
    if fig_path:
        print(f"wrote {fig_path.relative_to(ROOT)}")
