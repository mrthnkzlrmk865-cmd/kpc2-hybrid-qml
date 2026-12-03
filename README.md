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

Entirely computational, on public data. The modelling work is gated behind two
open decisions that have not been satisfied:

| Gate | Status | Meaning |
|---|---|---|
| **D-005** — is there enough KPC-2 data? | **OPEN** | No ChEMBL data has been retrieved in this environment (no network route to `www.ebi.ac.uk`). No target ID, record count or dataset size is asserted anywhere. |
| **D-023** — PennyLane numerical parity | **formally OPEN**; technical test classification **PASS WITH CAVEATS** | The NumPy reference circuit and its PennyLane twin were verified to agree (see below), but the evidence is held in a separate archive, not yet promoted into this repository to the project's artifact standard (D-035). Formal closure is a future step. |

Neither modelling nor data retrieval may begin until both gates clear. Nothing
here is a model-performance result.

## D-023 verification — summary and where the evidence lives

The PennyLane parity check was corrected and run (sub-steps D-023A–D-023E):
24 configurations × 208 checks passed on **two** independent devices
(`lightning.qubit` and `default.qubit`); each device agrees with its own NumPy
reference to at most **1.33e-15** against a **1e-10** tolerance. This is a
test-harness verification, **not** evidence of model performance or quantum
advantage.

- Decision record: `docs/SCIENTIFIC_DECISIONS.md`, entry **D-041**.
- Session narrative: `docs/RESEARCH_LOG.md`, **Session 5**.
- Corrected test: `scripts/test_pennylane_parity.py`.
- **Full evidence archive (separate repository):**
  https://github.com/mrthnkzlrmk865-cmd/kpc2-hybrid-qml-d023-verification
  — run logs, diffs, JSON results, the environment freeze, and the two-device
  comparison. That archive is a read-only evidence bundle; this repository is
  the complete research project.

Caveats carried by the D-023 result (they do not disappear on any future
closure): one random point per configuration; both devices use the same
parameter-shift rule; the test ran in an isolated pip venv, not the conda
`environment.yml`; results hold for the tested version set (Python 3.11.18,
NumPy 2.4.6, SciPy 1.17.1, PennyLane 0.45.1, PennyLane-Lightning 0.45.0);
`OMP_NUM_THREADS=1` is required for bitwise reproducibility on `lightning.qubit`.

> Some in-tree documents written before the verification (`docs/PROJECT_PLAN.md`,
> `docs/LOCAL_EXECUTION_GUIDE.md`, the `src/quantum/pennylane_circuit.py`
> docstring, and the preserved original README) still describe the parity test
> as BLOCKED / "exits 77". Those are historical; they are intentionally not
> rewritten, because D-023 is not formally closed. The authoritative current
> status is the table above and D-041.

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
