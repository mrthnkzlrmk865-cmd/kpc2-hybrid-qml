# KPC-2 Hybrid Quantum-Classical ML

A reproducible **computational** study testing whether a compact hybrid
quantum–classical neural network predicts **KPC-2 beta-lactamase inhibitor
activity** more efficiently — per trainable parameter, and under limited
training data — than a parameter-matched classical neural network.

**This project makes no claim of quantum advantage** and is not designed to
support one (decision D-015). All work is computational, on public data. No
wet-lab work. Computationally generated molecules, if any, are never described
as drugs or validated inhibitors.

> This README is the current entry point. The original handoff README is
> preserved verbatim at [`docs/README.handoff_original.md`](docs/README.handoff_original.md).
> Where the two differ, this file reflects the more recent state; the
> authoritative record is always `docs/SCIENTIFIC_DECISIONS.md` and
> `docs/RESEARCH_LOG.md`.

## Scope and status

Entirely computational, on public data. One of the two gates (D-023) is now
CONFIRMED within a narrow scope. The other (D-005) is still OPEN and blocks
all data and modelling work:

| Gate | Status | Meaning |
|---|---|---|
| **D-005** — is there enough KPC-2 data? | **OPEN** | No ChEMBL data has been retrieved in this environment (no network route to `www.ebi.ac.uk`). No target ID, record count or dataset size is asserted anywhere. |
| **D-023** — PennyLane numerical parity | **CONFIRMED (narrow scope)**, D-042; technical classification **PASS WITH CAVEATS** | Numerical parity between the NumPy reference circuit and the PennyLane implementation on statevector simulators, under the recorded configurations only. The evidence is in this repository under `reports/phase9b_d023/`. It is not a hardware, model-performance or quantum-advantage result. |

**D-005 remains OPEN.** The next project gate is **Phase 1 / D-005** (ChEMBL
data feasibility, `docs/LOCAL_EXECUTION_GUIDE.md` §4). No feature extraction,
training or modelling may begin until it is decided. Nothing here is a
model-performance result.

## D-023 verification — summary and where the evidence lives

The PennyLane parity test was corrected (D-023A–D) and then reproduced. It
checks 24 configurations, 208 checks in all.
- **Session runs:** 208/208 on `lightning.qubit` and on `default.qubit`.
- **This repository (Linux, Python 3.11.18):** 208/208.
- **The owner's local Windows project (Python 3.12.10):** 208/208.

The largest error against the NumPy reference is **1.97e-15**, against a
**1e-10** tolerance. This verifies numerical parity on a simulator. It is
**not** evidence of hardware behaviour, model performance or quantum
advantage.

- Decision record: `docs/SCIENTIFIC_DECISIONS.md`, entry **D-042**, which
  supersedes D-041.
- Session narrative: `docs/RESEARCH_LOG.md`, **Sessions 5 and 6**.
- Corrected test: `scripts/test_pennylane_parity.py`.
- **Evidence in this repository:** `reports/phase9b_d023/`. It contains:
  - the D-023A–D evidence;
  - the in-repository runs, under `runs/`;
  - the Windows local run, under `windows_local/`;
  - the SHA-256 manifests.
- **Original evidence archive (separate repository):**
  https://github.com/mrthnkzlrmk865-cmd/kpc2-hybrid-qml-d023-verification
  — run logs, diffs, JSON results, the environment freeze, and the two-device
  comparison. That archive is a read-only evidence bundle; this repository is
  the complete research project.

Caveats carried by the D-023 result (full list in D-042):
1. One random point per configuration.
2. The parity test used parameter-shift only. A separate test,
   `scripts/test_pennylane_training_diff.py`, also checks `backprop` on
   `default.qubit` and `adjoint` on `lightning.qubit` against the reference
   (720/720 checks; `reports/d042_training_diff/`).
   `scripts/test_pennylane_full_mse_gradient.py` checks, for the same two
   pairs, the gradient of a synthetic full-batch MSE loss: circuit, linear
   readout and loss. It covers architecture F, n = 4, L = 2, at five fixed
   parameter points (144/144 checks in each of two runs;
   `reports/d042_full_mse_gradient/`). These are fixed-point gradient checks,
   not training. Other methods, devices, the Torch interface and training
   remain untested.
3. pip-style environments only. The conda `environment.yml` has not been
   verified.
4. Results hold for the tested versions: NumPy 2.4.6, SciPy 1.17.1,
   PennyLane 0.45.1, PennyLane-Lightning 0.45.0, with Python 3.11.18 (Linux)
   or 3.12.10 (Windows).
5. `OMP_NUM_THREADS=1` is required for bitwise reproducibility on
   `lightning.qubit`.
6. Not tested:
   - shots;
   - noise;
   - hardware;
   - `TorchLayer`;
   - batching;
   - training;
   - the hybrid model.
7. Phase 6 must count only trainable parameters. The unused final-ω slots in
   architectures E/F would otherwise inflate the count from `3nL − n` to
   `3nL`.

> Some historical records still describe the parity test as BLOCKED or
> "exits 77", and they are intentionally not rewritten:
> - decisions D-023, D-030, D-040 and D-041;
> - Research Log Sessions 1–5;
> - `scripts/14_pennylane_source_parity.py` and its Phase 9A output;
> - the preserved original README.
>
> The authoritative current status is the table above and D-042.

## Layout

```
docs/     PROJECT_PLAN, SCIENTIFIC_DECISIONS (incl. D-041), RESEARCH_LOG
          (incl. Session 5), DATA_DICTIONARY, LOCAL_EXECUTION_GUIDE,
          README.handoff_original.md (the original handoff README, verbatim)
src/      chembl/ preprocess/ quantum/  (reference + PennyLane circuits, numpy sim)
scripts/  preflight, data-retrieval (gated), diagnostics, tests incl.
          test_pennylane_parity.py (the corrected D-023 parity test)
reports/  generated Phase 8/8B/9A results, audit tables, figures, provenance
data/     empty (data/.gitkeep) — no dataset exists in this repository yet
```

## Reproducibility

Every generated result carries provenance. See `docs/LOCAL_EXECUTION_GUIDE.md`
for building the environment and running the dependency-free test suites and
the parity check. `environment.yml` (conda) is the intended full environment;
it uses version bounds and should be pinned once it first builds.

## Licensing

No `LICENSE` file is present and no license is asserted. None has been
invented. Absent a license, default copyright applies; the author may add one
deliberately.
