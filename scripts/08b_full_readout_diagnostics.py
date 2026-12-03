"""
Phase 8B — full-readout gradient diagnostics.

WHAT THIS CLOSES
----------------
Phase 8 measured the gradient of a SINGLE observable (<Z_0>). The proposed
architecture does not use that quantity: it measures every qubit and combines
the results with a classical Linear(n_qubits, 1) head. This script measures
the gradient behaviour of that complete readout.

TWO EXPERIMENTS
---------------
A. MAIN SWEEP (readout-gradient variance).
   For one fixed quantum parameter (layer 0, qubit 0, theta), compute the
   exact parameter-shift derivative of the FULL measurement vector,
   dz/dtheta in R^n, over many random initializations. Then project it
   through several independently drawn readout heads. Because one
   parameter-shift pair yields the whole vector dz/dtheta, every extra
   readout head is free -- no additional circuit evaluations.
   Reported per condition: variance of the scalar readout gradient (per head,
   plus the spread across heads), and the readout-independent column norm
   ||dz/dtheta||_2.

B. PARAMETER CENSUS (structurally inactive parameters).
   Full Jacobian dz_i/dtheta_p for every trainable p, over fewer
   initializations. Deadness is a structural property, so it does not need
   large samples. Reported: how many trainable parameters never move any
   observable, under a strict (structural) and a soft (numerically small)
   threshold, so "exactly zero" is never conflated with "small".

ARCHITECTURES (a controlled 2x3 factorial; see reference_circuit.ARCHITECTURES)
   schedule in {PennyLane default, fixed range 1}
   x  final-layer treatment in {ring + 3-param Rot, no ring + 3-param,
                                no ring + 2-param}
Only one factor differs between any two adjacent cells, which is what licenses
attributing a difference to that factor.

SYNTHETIC TARGETS
-----------------
The optional MSE column uses a synthetic standard-normal target purely to
show how an MSE objective rescales the output gradient. It is NOT molecular
activity data and must never be presented as such.

Run:  python3 -I scripts/08b_full_readout_diagnostics.py
"""
from __future__ import annotations

import csv
import json
import pathlib
import platform
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.quantum.reference_circuit import ARCHITECTURES, ReferenceCircuit  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
REPORTS = ROOT / "reports"
REPORTS.mkdir(parents=True, exist_ok=True)

# ---- configuration (recorded verbatim in the provenance file) ------------
SEED = 20261201_8                      # distinct from the Phase 8 seed
N_REPEATS_MAIN = 200
N_REPEATS_CENSUS = 25
N_READOUT_HEADS = 8
QUBITS_MAIN = [4, 6, 8, 10]
DEPTHS_MAIN = [1, 2, 4, 8]
QUBITS_CENSUS = [4, 6, 8]
DEPTHS_CENSUS = [1, 2, 4]
INITS = {"small_angle_0.01": 0.01, "uniform_0_2pi": None}
PARAM_INDEX = (0, 0, 1)                # layer 0, qubit 0, theta
FEATURE_RANGE = (-np.pi / 2, np.pi / 2)   # output range of tanh * pi/2
STRICT_TOL = 1e-13                     # structural zero (machine precision)
SOFT_TOL = 1e-8                        # "numerically negligible but nonzero"


def draw_weights(rng, L, n, scale):
    if scale is None:
        return rng.uniform(0.0, 2.0 * np.pi, size=(L, n, 3))
    return scale * rng.standard_normal((L, n, 3))


def seed_for(*parts) -> np.random.Generator:
    return np.random.default_rng([SEED, *[abs(hash(p)) % 100003 if isinstance(p, str)
                                          else int(p) for p in parts]])


# =========================================================================
# EXPERIMENT A — main sweep
# =========================================================================
def run_main() -> list[dict]:
    rows: list[dict] = []
    total = (len(ARCHITECTURES) * len(QUBITS_MAIN) * len(DEPTHS_MAIN) * len(INITS))
    done, t0 = 0, time.time()

    for arch_name, arch in ARCHITECTURES.items():
        for n in QUBITS_MAIN:
            # Readout heads are fixed per qubit count so that every
            # architecture is compared through the SAME linear combinations.
            head_rng = np.random.default_rng([SEED, 777, n])
            heads = head_rng.standard_normal((N_READOUT_HEADS, n)) / np.sqrt(n)

            for L in DEPTHS_MAIN:
                circ = ReferenceCircuit(n, L, **arch)
                for init_name, scale in INITS.items():
                    rng = seed_for(arch_name, n, L, init_name)
                    dz = np.empty((N_REPEATS_MAIN, n))
                    preds = np.empty((N_REPEATS_MAIN, N_READOUT_HEADS))
                    for i in range(N_REPEATS_MAIN):
                        w = draw_weights(rng, L, n, scale)
                        x = rng.uniform(*FEATURE_RANGE, size=n)
                        dz[i] = circ.grad_observables(x, w, PARAM_INDEX)
                        preds[i] = heads @ circ.forward(x, w)

                    g = dz @ heads.T                      # (repeats, heads)
                    var_per_head = g.var(axis=0, ddof=1)
                    col_norm = np.linalg.norm(dz, axis=1)

                    # MSE objective against a synthetic target (diagnostic only)
                    y = rng.standard_normal((N_REPEATS_MAIN, 1))
                    g_mse = 2.0 * (preds - y) * g

                    rows.append({
                        "architecture": arch_name,
                        "schedule": circ.schedule_name,
                        "entangle_final_layer": circ.entangle_final_layer,
                        "final_rot": circ.final_rot,
                        "n_qubits": n, "n_layers": L,
                        "n_trainable": circ.n_trainable,
                        "init": init_name,
                        "n_repeats": N_REPEATS_MAIN,
                        "n_heads": N_READOUT_HEADS,
                        # readout-independent sensitivity of this parameter
                        "jac_col_norm_mean": float(col_norm.mean()),
                        "jac_col_norm_var": float(col_norm.var(ddof=1)),
                        # scalar readout-gradient variance, averaged over heads
                        "grad_var_mean_over_heads": float(var_per_head.mean()),
                        "grad_var_min_over_heads": float(var_per_head.min()),
                        "grad_var_max_over_heads": float(var_per_head.max()),
                        "grad_var_cv_over_heads": float(
                            var_per_head.std(ddof=1) / var_per_head.mean())
                        if var_per_head.mean() > 0 else float("nan"),
                        "grad_abs_mean": float(np.abs(g).mean()),
                        "frac_grad_below_strict_tol": float(
                            (np.abs(g) < STRICT_TOL).mean()),
                        "grad_var_mse_mean_over_heads": float(
                            g_mse.var(axis=0, ddof=1).mean()),
                    })
                    done += 1
                    if done % 12 == 0 or done == total:
                        print(f"  A [{done:3d}/{total}] {arch_name:22s} n={n:2d} "
                              f"L={L:2d} {init_name:17s} "
                              f"Var={rows[-1]['grad_var_mean_over_heads']:.3e}",
                              flush=True)
    print(f"  experiment A elapsed: {time.time() - t0:.1f}s")
    return rows


# =========================================================================
# EXPERIMENT B — parameter census
# =========================================================================
def run_census() -> list[dict]:
    rows: list[dict] = []
    total = (len(ARCHITECTURES) * len(QUBITS_CENSUS) * len(DEPTHS_CENSUS) * len(INITS))
    done, t0 = 0, time.time()

    for arch_name, arch in ARCHITECTURES.items():
        for n in QUBITS_CENSUS:
            for L in DEPTHS_CENSUS:
                circ = ReferenceCircuit(n, L, **arch)
                idxs = circ.trainable_indices()
                for init_name, scale in INITS.items():
                    rng = seed_for("census", arch_name, n, L, init_name)
                    peak = np.zeros(circ.n_trainable)
                    fro = np.empty(N_REPEATS_CENSUS)
                    for i in range(N_REPEATS_CENSUS):
                        w = draw_weights(rng, L, n, scale)
                        x = rng.uniform(*FEATURE_RANGE, size=n)
                        J = circ.jacobian(x, w)
                        peak = np.maximum(peak, np.max(np.abs(J), axis=0))
                        fro[i] = np.linalg.norm(J)
                    dead_strict = peak < STRICT_TOL
                    dead_soft = peak < SOFT_TOL
                    dead_idx = [idxs[j] for j in np.flatnonzero(dead_strict)]
                    # Are the structurally dead parameters exactly the final
                    # layer's omega (k == 2) entries?
                    all_final_omega = bool(
                        len(dead_idx) > 0
                        and all(k == 2 and l == L - 1 for (l, q, k) in dead_idx))
                    rows.append({
                        "architecture": arch_name,
                        "schedule": circ.schedule_name,
                        "entangle_final_layer": circ.entangle_final_layer,
                        "final_rot": circ.final_rot,
                        "n_qubits": n, "n_layers": L,
                        "n_trainable": circ.n_trainable,
                        "init": init_name,
                        "n_repeats": N_REPEATS_CENSUS,
                        "n_inactive_strict": int(dead_strict.sum()),
                        "n_inactive_soft": int(dead_soft.sum()),
                        "frac_inactive_strict": float(dead_strict.mean()),
                        "n_active": int((~dead_strict).sum()),
                        "dead_are_all_final_omega": all_final_omega,
                        "jac_fro_mean": float(fro.mean()),
                        "jac_fro_std": float(fro.std(ddof=1)),
                        "peak_sensitivity_min_active": float(
                            peak[~dead_strict].min()) if (~dead_strict).any() else 0.0,
                    })
                    done += 1
                    if done % 12 == 0 or done == total:
                        print(f"  B [{done:3d}/{total}] {arch_name:22s} n={n:2d} "
                              f"L={L:2d} {init_name:17s} "
                              f"inactive={rows[-1]['n_inactive_strict']:3d}/"
                              f"{circ.n_trainable}", flush=True)
    print(f"  experiment B elapsed: {time.time() - t0:.1f}s")
    return rows


def write_csv(rows, name):
    path = REPORTS / name
    with path.open("w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)
    return path


if __name__ == "__main__":
    print("Phase 8B full-readout gradient diagnostics")
    print(f"architectures: {list(ARCHITECTURES)}")
    print(f"A: {len(QUBITS_MAIN)}x{len(DEPTHS_MAIN)}x{len(INITS)}x{len(ARCHITECTURES)}"
          f" conditions, {N_REPEATS_MAIN} inits, {N_READOUT_HEADS} readout heads")
    print(f"B: {len(QUBITS_CENSUS)}x{len(DEPTHS_CENSUS)}x{len(INITS)}x"
          f"{len(ARCHITECTURES)} conditions, {N_REPEATS_CENSUS} inits\n")

    t0 = time.time()
    main_rows = run_main()
    census_rows = run_census()

    p1 = write_csv(main_rows, "phase8b_full_readout_diagnostics.csv")
    p2 = write_csv(census_rows, "phase8b_parameter_census.csv")

    prov = {
        "script": "scripts/08b_full_readout_diagnostics.py",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "seed": SEED,
        "experiment_A": {
            "n_repeats": N_REPEATS_MAIN, "qubits": QUBITS_MAIN,
            "depths": DEPTHS_MAIN, "n_readout_heads": N_READOUT_HEADS,
            "readout_head_distribution": "N(0,1)/sqrt(n_qubits), fixed per n_qubits",
            "param_index_layer_qubit_k": list(PARAM_INDEX),
        },
        "experiment_B": {
            "n_repeats": N_REPEATS_CENSUS, "qubits": QUBITS_CENSUS,
            "depths": DEPTHS_CENSUS,
        },
        "inits": {k: v for k, v in INITS.items()},
        "feature_range": list(FEATURE_RANGE),
        "strict_tol": STRICT_TOL, "soft_tol": SOFT_TOL,
        "architectures": {k: ARCHITECTURES[k] for k in ARCHITECTURES},
        "simulator": "src/quantum/reference_circuit.py",
        "simulator_validation": "scripts/test_reference_circuit.py (28/28)",
        "synthetic_targets_note": "The MSE column uses standard-normal synthetic "
                                  "targets for scaling illustration only. Not "
                                  "molecular activity data.",
        "python": platform.python_version(),
        "numpy": np.__version__,
        "total_runtime_s": round(time.time() - t0, 1),
    }
    p3 = REPORTS / "phase8b_full_readout_provenance.json"
    p3.write_text(json.dumps(prov, indent=2))

    for p in (p1, p2, p3):
        print(f"wrote {p.relative_to(ROOT)}")
