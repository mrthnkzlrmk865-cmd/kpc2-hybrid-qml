# Phase 9A — audit note: verification, corrections and readiness

**Date:** 2026-12-01
**Scope:** independent verification of Phase 8B, architecture accounting,
PennyLane gating, ChEMBL feasibility. **No model training, no molecular
generation, no docking, no data retrieval took place.**

This is an **append-only audit note**. `reports/phase8b_architecture_audit.md`
and every Phase 8 artifact are unmodified. Corrections below supersede specific
claims; they do not rewrite the earlier documents.

---

## 0. Repository audit

Root `/home/claude/kpc2-hybrid-qml`, branch `main`, **0 commits**, no remotes,
all files untracked. Nothing deleted, reset or overwritten.

All Phase 8 and Phase 8B artifacts present and byte-identical to the end of the
previous session (mtimes 22:31–23:12; this session began 23:28).

| Suite | Result |
|---|---|
| `scripts/test_numpy_sim.py` | 10/10 |
| `scripts/test_filters.py` | 20/20 |
| `scripts/test_reference_circuit.py` | 28/28 |
| `scripts/test_pennylane_parity.py` | exit 77 — BLOCKED |

Two path discrepancies in the Phase 9A brief, noted for the record: there is
no `scripts/03_*` (Phase 2 was never reached), and the feasibility report is
at `reports/data_feasibility_report.md`, not `docs/DATA_FEASIBILITY_REPORT.md`.

---

## 1. Independent verification of Phase 8B

Every headline number was recomputed from the committed CSV/JSON artifacts by
`scripts/11_audit_phase8b.py`, without consulting the report prose.

| # | Claim | Verdict |
|---|---|---|
| 1 | Phase 8 proxy dead at depth 1; alive under full readout | **VERIFIED** — proxy 3.1e-33–8.1e-33 vs full 1.8e-2–5.0e-2 |
| 2 | Inactive = `n_qubits` for 3-param, 0 for 2-param; strict tol == soft tol | **VERIFIED** — 108/108 rows, 0 mismatches |
| 3 | 72 → 66 parameters at n=6, depth 4 | **VERIFIED** — recomputed from circuit objects; `3n(L−1)+2n` = 66 |
| 4 | Final-ring ablation: 14/32 beyond threshold | **VERIFIED as arithmetic** — but see correction C-3 |
| 5 | Small-angle init median 2.7–3.3×, max ~8× | **VERIFIED** — 2.69×–3.33×, global max 8.06× |
| 6 | Readout-head variability: median CV ≈0.52, max spread 43× | **VERIFIED** — CV 0.518, spread 43.4× |
| 7 | N=200 → ~1.28× noise band | **VERIFIED as arithmetic** — `1+2√2·√(2/199)` = 1.284 |

The reported numbers are correct. The problems found are in **reproducibility,
design and interpretation**, below.

---

## 2. Corrections

### C-1 — The Phase 8B experiment is NOT reproducible (defect in my own code)

`scripts/08b_full_readout_diagnostics.py` derives seeds through

```python
np.random.default_rng([SEED, *[abs(hash(p)) % 100003 ... ]])
```

Python salts `hash()` of strings per process (`PYTHONHASHSEED`). Measured:
`abs(hash('A_hist_default_ring')) % 100003` returned **44447, 88118, 96325,
72299** in four fresh interpreters. With `PYTHONHASHSEED=0` it is stable.

Consequence: the committed `phase8b_full_readout_diagnostics.csv` **cannot be
regenerated**, despite the provenance file recording `seed: 202612018`. This
violates the project's own reproducibility standard.

The script and its artifacts are left untouched so the record stays honest.
`scripts/12_paired_reanalysis.py` uses `zlib.crc32`, which is process-stable.
Anyone re-running the original must pin `PYTHONHASHSEED=0`, and even then will
not recover the committed numbers.

*(The readout heads were seeded `[SEED, 777, n]` with no strings, so those
were reproducible.)*

### C-2 — No sample-level data existed, so Phase 8B could not have had CIs

The CSV holds only per-condition aggregates; the 200 per-initialization
gradients were never written. Bootstrap confidence intervals are therefore
**impossible from the committed artifacts**. Rather than report that as a
dead end, Phase 9A re-ran the key contrast with sample-level output
(`reports/phase9a/phase9a_raw_gradients.npz`, 128 arrays).

### C-3 — "14/32, all in the same direction" does NOT survive — direction is not universal

Phase 8B compared architectures using **independent** draws per architecture
(the seed call includes the architecture name), a fixed 1.28× rule, and no
multiple-comparison control.

Phase 9A re-ran the same contrast with: a different seed, a **paired** design
(both architectures on identical draws), 4000-resample bootstrap CIs over
initializations, and Benjamini–Hochberg FDR at α=0.05.

| | Phase 8B | Phase 9A paired + FDR |
|---|---|---|
| significant contrasts | 14/32 | **18/32** |
| corrected HIGHER | 14 | **15** |
| corrected LOWER | 0 | **3** |

The three reversals, all with CIs excluding 1:

| schedule | n | depth | ratio | 95% CI | p_BH |
|---|---|---|---|---|---|
| fixed range 1 | 6 | 1 | 0.69 | [0.56, 0.87] | 0.0064 |
| PennyLane default | 6 | 1 | 0.72 | [0.57, 0.91] | 0.0100 |
| PennyLane default | 6 | 4 | 0.74 | [0.59, 0.92] | 0.0141 |

**What survives:** the depth-dependent tendency. Median ratio 2.46× at depth
1–2 versus 1.07× at depth 4–8; no contrast at depth 8 is significant.
**What does not:** that removing the final ring always helps. At n=6 it can
significantly hurt.

Incidental finding: pairing bought almost nothing — the correlation between
the two architectures' gradients on identical draws had median **0.014**
(range −0.318 to 0.138). Phase 8B's unpaired design was therefore not the main
problem; the non-reproducible seeds were.

### C-4 — The n=6 evidence specifically does not support the recommended configuration

n=6 is the proposed operating point. Restricting the paired re-analysis to it:

| schedule | depth | ratio | significant? |
|---|---|---|---|
| fixed range 1 | 1 | 0.69 | **yes — worse** |
| fixed range 1 | 2 | 1.95 | yes — better |
| fixed range 1 | 4 | 1.07 | no |
| fixed range 1 | 8 | 1.04 | no |
| default | 1 | 0.72 | **yes — worse** |
| default | 2 | 4.71 | yes — better |
| default | 4 | 0.74 | **yes — worse** |
| default | 8 | 0.92 | no |

At the recommended depth of 2, removing the final ring is clearly beneficial
(1.95×–4.71×). At depth 4 the evidence is null or adverse. The D-022
recommendation of "depth 2–4" is therefore supported at depth 2 and **not
supported at depth 4** on this evidence.

### C-5 — "Hardware-friendly / nearest-neighbour" was wrong as stated

Inspecting the emitted gate list for the candidate (n=6, depth 4) rather than
the prose:

```
layer 0: (0,1) (1,2) (2,3) (3,4) (4,5) (5,0)
layer 1: (0,1) (1,2) (2,3) (3,4) (4,5) (5,0)
layer 2: (0,1) (1,2) (2,3) (3,4) (4,5) (5,0)
layer 3 (FINAL): none
```

18 CNOTs, 6 distinct undirected pairs. **Only 5 of 6 are nearest-neighbour on
a linear chain**; the wraparound `(0,5)` spans distance n−1 and requires SWAPs
on a linear device and routing on heavy-hex.

The circuit is nearest-neighbour on a **ring** topology only. Hardware
compatibility is **UNVERIFIED** until a real backend coupling map is chosen
and the circuit transpiled. No backend was selected in this phase.

### C-6 — "66 parameters" is the quantum block, not the model

See §3. Stating 66 as the hybrid model's parameter count would be off by four
orders of magnitude.

---

## 3. End-to-end parameter accounting

Encoder as specified in `docs/PROJECT_PLAN.md`:
`Linear(d,256) → Linear(256,64) → Linear(64,n_qubits)`, readout
`Linear(n_qubits,1)` with bias. Input width `d = 2048 ECFP4 bits + D`
descriptors. **D is not yet known** — Phase 3 requires it be measured, not
assumed — so several values are tabulated.

| D | d | C: encoder | A: quantum | B: readout | **D: total** | quantum share |
|---|---|---|---|---|---|---|
| 0 | 2048 | 541,382 | 66 | 7 | **541,455** | 0.0122% |
| 100 | 2148 | 566,982 | 66 | 7 | **567,055** | 0.0116% |
| 200 | 2248 | 592,582 | 66 | 7 | **592,655** | 0.0111% |
| 210 | 2258 | 595,142 | 66 | 7 | **595,215** | 0.0111% |

Quantum-block size across the candidate grid (2-parameter final layer):

| n | depth 2 | depth 3 | depth 4 |
|---|---|---|---|
| 4 | 20 | 32 | 44 |
| 6 | 30 | 48 | 66 |

**The central methodological finding of Phase 9A:** the quantum block is
~0.011% of the trainable parameters. Swapping it for a classical block of
equal size changes the end-to-end total by about one part in nine thousand.

### Two comparison protocols

**Protocol 1 — end-to-end parameter matching.**
*Advantage:* answers the question a reviewer asks — is the whole model better
for its size?
*Limitation:* the encoder is 99.989% of the budget, so this protocol has
almost no power to detect a quantum-block effect, and it permits a confound
(a classical arm can reallocate budget into a larger encoder).

**Protocol 2 — matched-block comparison. [RECOMMENDED PRIMARY]**
Freeze the identical encoder and readout in both arms; replace only the
quantum block with a classical block of matched parameter count. The quantum
block maps ℝ⁶ → ℝ⁶, so the replacement must too. An **exact** 66-parameter
match exists, found by search over width and bias flags:

> `Linear(6, 5, bias=False) + Linear(5, 6, bias=True)` = 30 + 36 = **66**

*Advantage:* isolates the quantum block — the project's actual research
question (D-015). Identical inputs, readout and folds; one factor changed.
*Limitation:* a mechanism experiment, not a benchmark.

**Recommendation:** Protocol 2 as primary; Protocol 1 as supplementary against
Random Forest / LightGBM on the same features and scaffold folds, framed as
"is the pipeline competitive?" rather than as evidence about the quantum block.
Both must use the identical Phase 4 folds.

---

## 4. PennyLane cross-validation — still BLOCKED

`pennylane`, `pennylane-lightning` and `torch` are all absent; `pip` cannot
resolve PyPI (DNS failure); `conda` is not installed. Checked once, not
retried. `scripts/test_pennylane_parity.py` exits 77.

**D-023 remains OPEN. No document claims parity has passed.**

What Phase 9A *could* establish without PennyLane
(`scripts/14_pennylane_source_parity.py`, 6/6): a recording shim was
substituted for `qml`, the emitted gate list captured, and then **replayed
through the validated NumPy primitives**.

| Check | Result |
|---|---|
| Replayed op list reproduces the reference statevector | **max error 0.00e+00** |
| Final-layer rotation convention matches `final_rot` in all 6 variants | PASS |
| CNOT count matches `entangle_final_layer` across variants/depths | PASS |
| Emitted CNOT ranges match the declared schedule | PASS |
| Re-uploading emits one encoding block per layer | PASS |
| `Rot` receives `(φ, θ, ω)` from `weights[l,q,0..2]` in order | PASS |

**Establishes:** the PennyLane module's control flow, gate ordering, wire
assignment and parameter ordering are correct.
**Does not establish:** that PennyLane's own RY/RZ/Rot/CNOT and `qml.jacobian`
agree numerically. That is exactly what the blocked test covers.

---

## 5. ChEMBL feasibility — still BLOCKED

Preflight re-run once: `www.ebi.ac.uk` → ProxyError (policy refusal, not
retried); `pypi.org` → DNS failure. `rdkit`, `torch`, `pennylane` absent.

`data/raw/`, `data/interim/`, `data/processed/` contain only `.gitkeep`.
`config/targets_confirmed.json` does not exist, so
`scripts/02_fetch_activities.py` would refuse to run — the intended behaviour.

**No target ID, record count, compound count or activity value exists anywhere
in this repository.** D-005 cannot be applied; it stays OPEN.

A reproducible local execution guide is in
`docs/LOCAL_EXECUTION_GUIDE.md`.

---

## 6. Status

| Task | Status |
|---|---|
| Repository audit | COMPLETED |
| Phase 8B independent verification (7 claims) | COMPLETED |
| Statistical re-analysis (paired, bootstrap, FDR) | COMPLETED |
| Hardware-connectivity qualification | COMPLETED |
| End-to-end parameter accounting | COMPLETED |
| Comparison protocols defined | COMPLETED |
| PennyLane gate-sequence parity | COMPLETED |
| **PennyLane numerical parity** | **BLOCKED** (D-023) |
| **ChEMBL retrieval / D-005** | **BLOCKED** |
| Classical baseline implementation | NOT IMPLEMENTED (correctly deferred) |
| Molecular modelling / training | NOT STARTED |

### Recommended next phase

Nothing further can be learned about the architecture without PennyLane and
PyTorch, and nothing about the science without ChEMBL. Both are environment
problems, not research problems.

The user should run `docs/LOCAL_EXECUTION_GUIDE.md` in a network-accessible
Python 3.11 environment and return: the parity test output, the raw ChEMBL
JSON with provenance sidecars, and the filter audit table. Phase 9B then
applies D-005 to real counts and, only if it passes, begins Phase 2.
