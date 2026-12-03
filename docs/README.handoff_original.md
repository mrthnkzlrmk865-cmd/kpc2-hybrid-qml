# Hybrid quantum-classical models for KPC-2 beta-lactamase inhibitor activity

A reproducible computational study testing whether a compact hybrid
quantum-classical neural network predicts KPC-2 beta-lactamase inhibitor
activity more efficiently — **per trainable parameter**, and **under limited
training data** — than a parameter-matched classical neural network.

This repository makes no claim of quantum advantage, and is not designed to
support one. See `docs/SCIENTIFIC_DECISIONS.md` D-015.

**Scope:** entirely computational, on public data. No wet-lab work of any
kind. Computationally generated molecules are never described as drugs or as
validated inhibitors.

---

## Current status

| | |
|---|---|
| Phase 0 — environment, structure, docs | ✅ done |
| Phase 1 — ChEMBL data retrieval | 🚫 **blocked**: no network route to `www.ebi.ac.uk` |
| Phases 2-7, 9-12 | ⏸ code written or designed; gated on Phase 1 |
| Phase 8 — gradient diagnostics | ◐ **executed** (needs no dataset) |
| Phase 8B — architecture audit + full readout | ✅ **executed**; PennyLane parity BLOCKED |

**No dataset exists in this repository yet.** No ChEMBL target ID, record
count or dataset size is asserted anywhere, because none could be retrieved.
See `reports/data_feasibility_report.md`.

### What did produce results

Phases 8 and 8B need no data and ran in full. Phase 8B **retracted a Phase 8
conclusion and found a different, real defect.**

Phase 8 reported a structurally untrainable parameter at depth 1. It measured
`⟨Z₀⟩` alone. The architecture measures every qubit and combines them through
`Linear(n_qubits, 1)`:

> Under the real readout that parameter is **alive** (variance 1.8e-2 to
> 1.4e-1, against ~1e-32 for the proxy). The mechanism was real but applied to
> a cost function the architecture does not use.

The genuine defect is elsewhere, and present in every variant tested:

> The final rotation layer's `RZ(ω)` is **exactly unobservable** — with or
> without a final entangling ring. CNOT is Clifford, so an all-Z measurement
> stays diagonal under back-propagation, and `RZ` is diagonal too. That is
> `n` of `3nL` parameters (8–33%) contributing exactly nothing. Removing them
> costs **zero** expressivity.

This matters for the project's central comparison: Phase 5's
parameter-matched classical baseline is only fair against an honest quantum
parameter count.

Details, with uncertainty bands and scope limits:
`reports/phase8b_architecture_audit.md`.

---

## Quick start

```bash
# 1. Find out what this environment can do. Changes nothing.
python3 scripts/00_preflight.py

# 2. These run with no network and no RDKit/Torch/PennyLane:
python3 -I scripts/test_numpy_sim.py          # 10/10 historical simulator
python3 -I scripts/test_filters.py            # 20/20 filter chain
python3 -I scripts/test_reference_circuit.py  # 28/28 corrected circuit
python3 -I scripts/test_pennylane_parity.py   # exits 77 = BLOCKED, by design
python3 -I scripts/08_gradient_variance.py        # Phase 8,  ~1 min
python3 -I scripts/08b_full_readout_diagnostics.py # Phase 8B, ~5 min

# 3. Full environment (RDKit needs conda-forge; pip is unreliable for it):
conda env create -f environment.yml && conda activate kpc2-qml

# 4. Phase 1, once www.ebi.ac.uk is reachable:
python3 scripts/01_discover_targets.py           # then verify by hand
python3 scripts/02_fetch_activities.py --endpoint IC50 --probe-only
python3 scripts/02_fetch_activities.py --endpoint IC50
python3 scripts/02_fetch_activities.py --endpoint Ki
```

Step 3 of Phase 1 is deliberately manual: `02_fetch_activities.py` refuses to
run until a human has written `config/targets_confirmed.json`. No target ID is
hardcoded anywhere in this repository.

---

## Layout

```
docs/
  PROJECT_PLAN.md           phase plan with explicit entry gates
  SCIENTIFIC_DECISIONS.md   15 decisions, each tagged CONFIRMED/ASSUMPTION/UNVERIFIED/OPEN
  DATA_DICTIONARY.md        intended schemas; ChEMBL fields marked "to verify"
  RESEARCH_LOG.md           append-only session log
src/
  chembl/client.py          provenance-recording REST client
  preprocess/filters.py     audited filter chain (tested)
  preprocess/standardize.py RDKit standardization + scaffold splits
  quantum/numpy_sim.py      Phase 8 simulator (preserved, unchanged)
  quantum/reference_circuit.py  corrected circuit: full z vector, 6 variants
  quantum/pennylane_circuit.py  PennyLane twin (written, NEVER executed)
scripts/
  00_preflight.py           per-phase verdict for any environment
  01_discover_targets.py    candidate discovery; refuses to auto-select
  02_fetch_activities.py    schema probe, then retrieval
  08_gradient_variance.py   Phase 8 diagnostics
  test_numpy_sim.py         simulator validation
  test_filters.py           filter-chain tests
data/raw/                   immutable, timestamped, never overwritten
reports/                    generated results and audit tables
```

---

## Methodological rules this repository enforces

These are the rules most likely to be broken under time pressure, so they are
enforced in code rather than left to discipline:

1. **No invented data.** If a retrieval fails, the failure is reported; no
   plausible substitute is generated.
2. **No assumed field names.** The live ChEMBL schema is probed and recorded
   before any filter is written. The roadmap's proposed
   `assay_confidence_score` is explicitly checked for existence.
3. **No silent filtering.** `FilterLog.apply` cannot run a predicate without
   recording before / removed / after / reason. A filter that *can't* run is
   logged as `SKIPPED`, so a dataset is never described as quality-filtered
   when it wasn't.
4. **No auto-selected targets.** A name containing "KPC" is not evidence.
   UniProt accessions are verified by hand.
5. **IC50 and Ki never pooled.** Different experimental quantities, separate
   files, separate models.
6. **Stereochemistry preserved.** Enantiomers can differ by orders of
   magnitude; merging them destroys real signal.
7. **Disagreements flagged, not dropped.** A >1 log spread may be an error or
   two legitimate assay conditions; assay and document IDs are kept so the
   call can be made with evidence.
8. **Parameter-matched control.** No improvement is attributed to the quantum
   layer if a larger parameter count or longer training could explain it.
9. **Scaffold splits only.** Random splits inflate QSAR performance.
10. **Bounded claims.** Phase 8/8B results are labelled as
    initialization-only, noiseless, 4-10 qubits, depth ≤ 16. "Barren plateaus
    eliminated" is not a sentence this project can write, and four qubit
    counts do not establish a universal exponential law.
11. **No unearned cross-validation claims.** The NumPy reference has NOT been
    checked against PennyLane; `test_pennylane_parity.py` exits 77 until it
    has. No document may say otherwise.
12. **Simulator configurations must be expressible in PennyLane.** Ranges
    divisible by the qubit count are rejected, matching PennyLane, so a
    configuration cannot be studied here that could not be run there.

## Reproducibility

Every result carries its provenance: raw retrievals get a
`.provenance.json` sidecar recording URLs, UTC timestamps, HTTP statuses,
record counts and the **ChEMBL release** (activity records change between
releases). The gradient experiment records its seed, grid, parameter index,
simulator and library versions in
`reports/gradient_variance_provenance.json`.

`environment.yml` currently uses version bounds, which are a starting point,
not a reproducible record. Replace it with `conda env export --no-builds`
once the environment first builds.

**Credentials** (e.g. IBM Quantum) go in environment variables only — never
in source, never committed.
