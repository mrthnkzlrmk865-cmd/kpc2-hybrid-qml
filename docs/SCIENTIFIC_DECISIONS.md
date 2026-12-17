# Scientific decisions log

Every entry is tagged with an epistemic status. The four statuses are used
consistently across this repository:

| Status | Meaning |
|---|---|
| **CONFIRMED** | Verified by an execution in this repository, with an artifact on disk to back it up. |
| **ASSUMPTION** | A working choice adopted to make progress. Defensible, but not verified here. |
| **UNVERIFIED** | A claim from the roadmap or the literature that this project has not yet tested. |
| **OPEN** | Requires evidence that does not yet exist. Blocks a downstream decision. |

Nothing in this file may be upgraded to CONFIRMED without a committed artifact
(script output, CSV, JSON provenance file) produced by a real run.

---

## D-001 — Session environment cannot retrieve ChEMBL data
**Status: CONFIRMED** (2026-12-01, `reports/preflight.json`)

The scaffolding session had no route to `www.ebi.ac.uk`. The egress proxy
answered `HTTP 403 connect_rejected`, which is a policy refusal, not a
transient fault. `pypi.org` failed DNS resolution, so dependencies could not
be installed either.

Consequence: **Phase 1 was not executed.** No ChEMBL target ID, record count,
or dataset size appears anywhere in this repository as fact. The retrieval
code is written and reviewable, but unrun.

This is deliberately recorded rather than worked around. The alternative —
inventing plausible target IDs and counts — would have produced a repository
that looks complete and is scientifically worthless.

**Action required:** run `scripts/00_preflight.py`, then `01`, `02`, `03` in an
environment with network access, and commit the resulting
`data/raw/**` JSON plus `.provenance.json` sidecars.

---

## D-002 — Target Python 3.11, not 3.13
**Status: ASSUMPTION**

The scaffolding session ran Python 3.13.18. RDKit, PyTorch and PennyLane wheel
availability is most consistent on 3.11, so `environment.yml` pins 3.11.

Revisit if all three install cleanly on a newer interpreter. The only cost of
being wrong is an unnecessarily old interpreter.

---

## D-003 — KPC-2 primary, NDM-1 as external transfer evaluation
**Status: CONFIRMED (target identity and selection)** — the data-sufficiency
question it depends on, D-005, remains OPEN.

KPC-2 (class A serine carbapenemase) is the primary target; NDM-1 (class B
metallo-beta-lactamase) is held out as an external generalization test and is
**not** mixed into KPC-2 training data.

Confirmed targets (recorded in `config/targets_confirmed.json`, verified
against ChEMBL_37 on 2026-12-13; see `reports/target_identity_review.md` and
the researcher-approved `reports/target_selection_proposal.md`):

| role | ChEMBL target | enzyme | UniProt | note |
|---|---|---|---|---|
| primary | `CHEMBL6132` | KPC-2 | `Q9F663` | single reviewed KPC-2 single-protein record; the modelling target |
| transfer_eval | `CHEMBL1667695` | NDM-1 | `C7C422` | separate reviewed NDM-1 record; external evaluation only, never pooled |

The two are distinct reviewed records and are **not** pooled: NDM-1 is used
only for the cross-mechanism transfer test. No class A pooling is adopted here
(that is D-004, a contingency, still UNVERIFIED).

Rationale: the two enzymes use different catalytic mechanisms (serine
nucleophile vs. a di-zinc centre), so a model trained on one has no mechanistic
reason to transfer to the other. Testing that is a result either way. NDM-1
additionally has no clinically approved inhibitor, which motivates the
secondary analysis.

**What is NOT established:** whether either target has enough usable data.
That is D-005, and it is OPEN — confirming the IDs does not close it.

---

## D-004 — Class A pooling is a contingency, not a plan
**Status: UNVERIFIED**

If KPC-2 yields fewer than 300 usable unique compounds, the contingency is to
pool class A serine beta-lactamases (TEM-1, SHV-1, CTX-M-15, KPC-2) with
**target identity as an explicit input feature**.

Constraints that apply if this path is taken:
- The pooled dataset must never be described as KPC-2-specific activity.
- Per-target assay metadata must be preserved.
- The primary research question must not be silently rewritten; a change of
  dataset is a change of claim and must be stated in the report and the
  abstract.
- Report per-target performance separately, not only the pooled metric.

Pooling to inflate sample size, without the feature and without the caveat,
is the failure mode this entry exists to prevent.

---

## D-005 — Is there enough KPC-2 data?
**Status: OPEN** — blocks Phases 3-12

The 300-compound threshold from the roadmap is a reasonable heuristic for
fitting a small neural model with 5-fold scaffold cross-validation, but it is
a heuristic, not a derived number. It should be treated as a decision
trigger, not as a guarantee that 300 compounds suffice.

Decision rule, to be applied once the retrieval runs:

| Unique usable KPC-2 compounds | Action |
|---|---|
| >= 300 | Proceed with single-target KPC-2 (D-003). |
| 150-299 | Proceed, but reduce model capacity, widen cross-validation repeats, and state the limitation prominently. Consider D-004. |
| < 150 | Single-target modelling is not defensible. Take D-004 or reframe the project around the Phase 8 diagnostics, which do not need the dataset. |

---

## D-006 — IC50 and Ki are kept separate
**Status: ASSUMPTION** (methodological, and firm)

`pIC50` and `pKi` go into separate files and separate models. IC50 depends on
assay conditions, including substrate concentration; Ki is a thermodynamic
binding constant. They are related but not interchangeable, and pooling them
would make the regression target a mixture of two quantities.

Primary model: pIC50. Secondary analysis: pKi, only if there is enough data.
Neither is relabelled as the other.

---

## D-007 — No filter is applied on an assumed field name
**Status: CONFIRMED** (code-level, `scripts/test_filters.py`, 83/83 checks)

The roadmap proposes filtering on `assay_confidence_score`. That field may not
exist on the ChEMBL `activity` endpoint. `scripts/02_fetch_activities.py`
probes the live schema first and writes the observed field names to
`reports/activity_schema_*.json`, including an explicit check for whether the
assumed field exists.

`src/preprocess/filters.py` **records a skipped filter as a log entry** when
the requested confidence field is absent, rather than silently proceeding as
if the data had been quality-filtered. This behaviour is covered by a test.

---

## D-008 — Stereochemistry is preserved during standardization
**Status: ASSUMPTION**

Duplicate grouping uses isomeric canonical SMILES, so stereoisomers remain
distinct compounds. A stereo-insensitive key is computed alongside
(`std_smiles_no_stereo`) but is only for a documented ablation.

Rationale: enantiomers can differ by orders of magnitude in potency. Merging
them by default destroys real signal and corrupts the regression target.

---

## D-009 — Large measurement disagreements are flagged, not auto-dropped
**Status: ASSUMPTION**

`aggregate_duplicates` returns a `flagged` frame for structures whose repeated
measurements span more than 1 log unit. These are **not** removed
automatically.

Rationale: a >1 log spread can mean a transcription error, or it can mean two
legitimately different assay conditions. The roadmap requires assay
comparability be considered first. The spread, contributing assay IDs and
document IDs are all preserved so the decision can be made with evidence.

---

## D-010 — Measuring ⟨Z₀⟩ after a full CNOT ring makes the observable global
**Status: CONFIRMED** (2026-12-01, `reports/gradient_diagnostics.md`)

This is the session's main scientific finding, and it **corrects** the
roadmap's reasoning about barren-plateau mitigation.

The proposed ansatz applies, in every layer, a full ring of CNOTs
`CNOT(q, (q+r) mod n)` for all q. Propagating `Z₀` back through one range-1
ring in the Heisenberg picture gives `Z₁Z₂…Z_{n-1}` — an (n−1)-body operator
with **no support on qubit 0**.

Two measured consequences:

1. **At depth 1, the layer-0 qubit-0 parameters have exactly zero gradient.**
   Measured variance ~1e-32 (floating-point noise) across 200 random
   initializations, for n = 4, 6, 8, 10 and both initialization schemes.
   Verified three independent ways: perturbing `weights[0,0,:]` leaves the cost
   unchanged to 2e-16; `⟨Z₀⟩` after the ring equals `⟨Z₁Z₂Z₃⟩` before it to
   7e-17; parameters on qubits 1-3 have normal nonzero gradients.
2. **The "use a local observable" mitigation does not apply to this ansatz.**
   At matched (n, depth ≥ 2), local and global observables show gradient
   variances within a factor of ~0.3-1.3 of each other, and identical
   exponential decay in qubit count. The entangling rings have already
   delocalized the observable.

Consequence for the architecture: the local-observable choice must be
justified by something other than barren-plateau mitigation, and the depth-1
configuration must not be used with a local readout.

Scope limits: measured at initialization only, for this ansatz, 4-10 qubits,
depth ≤ 16, noiseless, on `⟨Z₀⟩` as a proxy for the full readout. It says
nothing about behaviour at 50 qubits.

---

## D-011 — Omitting the final layer's CNOT ring fixes the dead parameter
**Status: CONFIRMED** (2026-12-01, `reports/gradient_diagnostics.md`)

Setting the last layer's range to a multiple of n (i.e. no CNOTs in the final
layer) restores the depth-1 gradient from ~1e-32 to ~3e-1 for n = 4, 6, 8.

It does **not** restore a local-vs-global separation at depth 4: both still
decay ~4x per two added qubits. Earlier rings delocalize the observable
regardless of the last one.

Recommended default: rotations in the final layer, no entangling gates after
them. This is cheap, removes a class of untrainable parameters, and costs
nothing in expressivity that the preceding layers do not already provide.

---

## D-012 — Gradient variance decays exponentially in qubit count already at 4-10 qubits
**Status: CONFIRMED** (2026-12-01, `reports/gradient_variance.csv`)

Measured decay is a factor of ~4.0 per two added qubits at depth 4, i.e.
Var ∝ 2^−n, consistent across both observables and both initializations.

This qualifies a common and comfortable claim — that barren plateaus are
"only a large-qubit problem". The *scaling* is already exponential at this
size. What makes 4-6 qubits workable is the *absolute* magnitude
(Var ~1e-2 at n = 4-6), not the absence of concentration.

Depth dependence saturates beyond ~2-4 layers; qubit count, not depth, drives
the decay in the tested range.

---

## D-013 — Small-angle initialization measurably helps
**Status: CONFIRMED** (2026-12-01, `reports/gradient_variance.csv`)

`0.01 * randn` initialization gives 2x-35x larger gradient variance than
`U(0, 2π)`, with the largest benefit at low depth and high qubit count
(35x at n = 10, depth 2).

This supports the roadmap's suggestion, which was listed there as something
to investigate rather than as an established fact. It is now measured for this
ansatz. It remains unverified whether the larger initial gradient translates
into better final predictive performance — that needs the dataset.

---

## D-014 — The numpy simulator is a validated reference, not the training backend
**Status: CONFIRMED** (`scripts/test_numpy_sim.py`, 10/10 checks)

`src/quantum/numpy_sim.py` is validated against closed-form values: RY
expectation `cos θ`, norm preservation, the CNOT truth table, Bell-state
correlations, product-state factorization, the `Rot` gate convention,
parameter-shift against finite differences, and a zero-weight circuit reducing
to pure angle encoding.

Its role is (a) to run dataset-independent diagnostics without PennyLane, and
(b) to cross-check the PennyLane circuit once installed. Two independent
implementations agreeing is the cheapest available defence against a silent
circuit bug. Training stays in PennyLane + PyTorch, which have autodiff.

---

## D-015 — No quantum advantage claim is in scope
**Status: ASSUMPTION** (positioning)

The defensible claim is about performance per trainable parameter and
behaviour in the low-data regime, tested against a parameter-matched classical
MLP on identical scaffold folds. "Quantum advantage" and "quantum supremacy"
are not claims this project can support and must not appear in the report.

A null result is a valid outcome and must be reported as one.

---

# Phase 8B additions (2026-12-01)

Entries D-001 to D-015 above are PRESERVED AS WRITTEN. Where Phase 8B changed
a conclusion, a new entry below states exactly what changed and supersedes the
old one; the old entry is not edited.

---

## D-016 — The Phase 8 "structurally untrainable parameter" was a proxy artifact
**Status: CONFIRMED** (2026-12-01, `reports/phase8b_architecture_audit.md` §4)
**Supersedes the architectural conclusion of D-010.**

D-010 reported that the layer-0 qubit-0 parameters have exactly zero gradient
at depth 1, and treated this as a defect of the proposed architecture. The
measurement was correct; its scope was not. It was taken on `⟨Z₀⟩` alone,
while the architecture measures every qubit and combines them with
`Linear(n_qubits, 1)`.

Under the full readout that parameter is alive: head-averaged gradient
variance 1.8e-2 to 1.4e-1 at depth 1 (n = 4–10), against ~1e-32 for the proxy.
Only `⟨Z₀⟩` loses dependence on it; `⟨Z₁⟩` carries a gradient of −0.42 at
n = 4.

**What stands from D-010:** the Heisenberg derivation, and the observation
that `⟨Z₀⟩` after a full range-1 ring equals `⟨Z₁…Z_{n−1}⟩`.
**What does not:** that the architecture contains an untrainable parameter
group. It does not, and never did.

**Lesson recorded deliberately:** a diagnostic measured on a proxy for the
real objective can produce a confident, mechanistically explained, entirely
real finding about something the model does not do.

---

## D-017 — The final layer's RZ(ω) is exactly unobservable, in every CNOT variant
**Status: CONFIRMED** (`scripts/test_reference_circuit.py`, 28/28;
`reports/phase8b_parameter_census.csv`)

Stronger than the Phase 8B brief hypothesized. The brief expected this only
when no entangling gates follow the final rotation layer. In fact it holds
with or without a final ring.

Reason: CNOT is Clifford and maps Z-type Paulis to Z-type Paulis
(`Z_t → Z_c Z_t`, `Z_c → Z_c`), so an all-Z measurement back-propagated
through any CNOT network stays diagonal; `RZ(ω)` is diagonal; diagonal
operators commute.

Evidence: full measurement vector invariant to 5.6e-16 under perturbation;
parameter-shift gradients 2.8e-16; strict (1e-13) and soft (1e-8) thresholds
give identical inactive counts, so the parameters are exactly zero rather than
small; `ω` in non-final layers remains observable (|g| ≈ 0.33).

Cost: `n` of `3nL` parameters — 8.3% at n=6/depth 4, 33% at depth 1.

---

## D-018 — Adopt the two-parameter final rotation layer
**Status: CONFIRMED** (expressivity), **ASSUMPTION** (that it is the right default)

Final layer applies `RZ(φ)` then `RY(θ)`, with no trailing `RZ(ω)`.

Expressivity cost is **exactly zero**, not merely small: since the measured
output does not depend on final `ω`, the two-parameter layer realizes the same
function class. Verified directly, `max |z_3param − z_2param| = 4.4e-16`.

Gradient behaviour is unchanged, as it must be: over 32 matched conditions
Var(2-param)/Var(3-param) had median 0.967, 1/32 outside the noise band.

The decisive argument is bookkeeping, not performance: **Phase 5's
parameter-matched classical control is only fair if the quantum parameter
count is honest.** Counting `n` inert parameters would have handed the hybrid
model a free capacity advantage in the central comparison of the project.

---

## D-019 — Keep removing the final entangling ring, on new grounds
**Status: CONFIRMED** (`reports/phase8b_architecture_audit.md` §6)
**Replaces the justification in D-011; keeps its recommendation.**

D-011 recommended omitting the final ring to fix the dead parameter. That
justification is void (D-016). The recommendation survives on different
evidence: removing the ring **raises** gradient variance — 14 of 32 matched
conditions beyond the noise band, all in the same direction, median 2.8× at
depth 1, 4.5× at depth 2, 2.8× at depth 4, nothing at depth 8. Largest effect
10.8× (n = 8, depth 2).

The project's intended depth is 2–4, the regime where the effect is largest.
Secondary, unmeasured here: `n` fewer two-qubit gates on hardware.

Also recorded: D-011's experiment disabled entanglement with `ranges=[n]`,
which **PennyLane rejects** (`r % n_wires == 0`). That configuration was not
expressible in PennyLane. `ReferenceCircuit` now enforces PennyLane's rule and
uses an explicit `entangle_final_layer` flag.

---

## D-020 — Small-angle initialization: direction confirmed, magnitude corrected
**Status: CONFIRMED** (`reports/phase8b_architecture_audit.md` §9)
**Qualifies D-013.**

Under the full readout, small-angle initialization gives a median 2.7–3.3×
larger gradient variance across architectures (max ≈ 8×). D-013's proxy
measurement reported 2–35×; the 35× figure was a proxy artifact.

Direction stands, recommendation stands, the headline range does not.
Still untested: whether larger initial gradients improve final accuracy.

---

## D-021 — Diagnostics must not rest on a single readout head
**Status: CONFIRMED** (`reports/phase8b_architecture_audit.md` §8)

Across 8 independently drawn readout heads at the same condition, the
coefficient of variation of the gradient variance had median 0.52 and the
worst case spanned **43×** between heads.

Any future readout-level diagnostic must average over several heads and
report the spread, or use the readout-independent `‖dz/dθ‖₂`. Both are
implemented in `scripts/08b_full_readout_diagnostics.py`.

---

## D-022 — Recommended Phase 9 ansatz
**Status: ASSUMPTION** (every component is evidence-based; the combination is untested as a whole)

Architecture **F** (`F_corr_range1_2p`): 6 qubits (4 as comparison), depth
2–4, RY angle encoding re-uploaded every layer, fixed range-1 CNOT ring
omitted after the final rotation layer, full `Rot` in earlier layers,
`RZ(φ)·RY(θ)` in the final layer, `⟨Z_q⟩` on every qubit into
`Linear(n_qubits, 1)`, `0.01·randn` initialization.

At n = 6, depth 4: **66** trainable quantum parameters, none structurally
inert. This is the number to match in Phase 5.

The fixed range-1 choice is an ASSUMPTION on hardware-connectivity grounds:
it is not separable from the default schedule at n = 6 within the noise band.
Architectures D and F showed slower concentration at n = 8–10 (2.8–3.2× vs
4.6–5.3× per two qubits), but four qubit counts cannot distinguish a real
property of the schedule from sampling noise.

---

## D-023 — PennyLane cross-validation remains BLOCKED
**Status: OPEN** — blocks the claim that the reference circuit is verified

`src/quantum/pennylane_circuit.py` implements the corrected circuit from
elementary operations with identical gate and parameter ordering. It has
**never been executed**: PennyLane is not installed and PyPI is unreachable.

`scripts/test_pennylane_parity.py` compares measurement vectors, per-parameter
gradients and full-readout gradients at tolerance 1e-10, and currently exits
with code 77 (BLOCKED).

Until it reports PASS, **no document in this repository may state that the
NumPy reference has been cross-validated against PennyLane.** Phase 8's
D-014 described that cross-check as the intended role of the simulator; it
remains intended, not done.

---

# Phase 9A additions (2026-12-01)

D-001 to D-023 above are PRESERVED AS WRITTEN. Phase 9A was a verification and
feasibility phase: no training, no retrieval, no generation. Where it changed
a conclusion, a new entry states exactly what changed.

---

## D-024 — The Phase 8B experiment is not reproducible
**Status: CONFIRMED** (`reports/phase9a_audit_note.md` C-1)

`scripts/08b_full_readout_diagnostics.py` seeds its generators from Python's
`hash()` of strings, which is salted per process. Measured across four fresh
interpreters, `abs(hash('A_hist_default_ring')) % 100003` gave 44447, 88118,
96325, 72299.

The committed `phase8b_full_readout_diagnostics.csv` therefore **cannot be
regenerated**, even though its provenance records a seed. The readout heads
(seeded without strings) were unaffected.

The script and artifacts are deliberately left untouched so the record stays
honest. Phase 9A scripts use `zlib.crc32`, which is process-stable. Anyone
re-running the original must set `PYTHONHASHSEED=0`, and will still not
recover the committed numbers.

**All seven Phase 8B headline claims were independently recomputed from the
committed artifacts and are arithmetically correct** (`scripts/11_audit_phase8b.py`).
The defect is reproducibility, not accuracy.

---

## D-025 — The final-ring benefit is depth-dependent and NOT universal
**Status: CONFIRMED** (`reports/phase9a/phase9a_paired_final_ring.csv`)
**Amends D-019, which claimed all 14 significant contrasts went one way.**

Phase 9A re-ran the contrast with a different seed, a paired design (both
architectures on identical draws), 4000-resample bootstrap CIs, and
Benjamini–Hochberg FDR at α=0.05:

| | Phase 8B | Phase 9A |
|---|---|---|
| significant | 14/32 | 18/32 |
| corrected higher | 14 | 15 |
| **corrected lower** | **0** | **3** |

The three reversals all have CIs excluding 1: fixed range-1 n=6 depth 1
(0.69, [0.56, 0.87]); default n=6 depth 1 (0.72, [0.57, 0.91]); default n=6
depth 4 (0.74, [0.59, 0.92]).

**Survives:** the depth tendency — median 2.46× at depth 1–2 versus 1.07× at
depth 4–8, nothing significant at depth 8.
**Does not survive:** that removing the final ring always helps.

Incidental: pairing gained almost nothing (median correlation 0.014 between
the two architectures on identical draws), so Phase 8B's unpaired design was
not the main weakness — D-024 was.

---

## D-026 — The "hardware-friendly / nearest-neighbour" claim is withdrawn
**Status: UNVERIFIED** (was stated as a rationale in D-022)

Inspecting the emitted gate list rather than the prose: the candidate at
n=6, depth 4 emits 18 CNOTs over 6 distinct undirected pairs, of which
**only 5 of 6 are nearest-neighbour on a linear chain**. The wraparound
`(0,5)` spans distance n−1 and needs SWAPs on a linear device, routing on
heavy-hex.

The circuit is nearest-neighbour on a **ring** topology only. Hardware
compatibility stays UNVERIFIED until a real backend coupling map is selected
and the circuit transpiled. No backend was selected in this phase, by design.

D-022's choice of the fixed range-1 schedule rested partly on this argument.
With the argument withdrawn and the schedules statistically inseparable at
n=6, that choice is now weakly supported and remains an ASSUMPTION.

---

## D-027 — "66 parameters" is the quantum block, not the hybrid model
**Status: CONFIRMED** (`reports/phase9a/parameter_accounting.json`)

| component | parameters (n=6, depth 4, D=200 descriptors) |
|---|---|
| A — quantum circuit | 66 |
| B — readout `Linear(6,1)` with bias | 7 |
| C — classical encoder | 592,582 |
| **D — total** | **592,655** |

The quantum block is **0.011%** of the trainable parameters. The descriptor
count D is not yet measured (Phase 3 requires measuring it); the share is
0.0111–0.0122% across plausible D.

**66 must never be presented as the hybrid model's parameter count.**
Swapping the quantum block for a classical block of equal size changes the
end-to-end total by about one part in nine thousand.

---

## D-028 — Matched-block is the primary comparison protocol
**Status: ASSUMPTION** (methodological choice, to be revisited if the encoder shrinks)
**Refines D-018 and the Phase 5 plan.**

**Primary — matched-block.** Freeze an identical encoder and readout in both
arms; replace only the quantum block with a classical block of matched
parameter count. The quantum block maps ℝ⁶→ℝ⁶, so the replacement must too.
An exact 66-parameter match exists:
`Linear(6,5,bias=False) + Linear(5,6,bias=True)` = 30 + 36 = 66.

**Supplementary — end-to-end.** Report total-parameter comparison against
Random Forest / LightGBM on the same features and scaffold folds, framed as
"is the pipeline competitive?", never as evidence about the quantum block.

Rationale: at ~0.011% of the budget (D-027), end-to-end matching has almost
no power to detect a quantum-block effect and permits a confound, since a
classical arm can reallocate budget into a larger encoder. Both protocols use
the identical Phase 4 folds.

---

## D-029 — D-022 amended: depth 2 supported, depth 4 not
**Status: ASSUMPTION** (D-022 stays ASSUMPTION until trained end-to-end)

At the proposed operating point n=6, the paired re-analysis gives:

| schedule | depth 1 | depth 2 | depth 4 | depth 8 |
|---|---|---|---|---|
| fixed range 1 | 0.69 **worse** | 1.95 better | 1.07 ns | 1.04 ns |
| default | 0.72 **worse** | 4.71 better | 0.74 **worse** | 0.92 ns |

Removing the final ring is clearly beneficial at **depth 2** and null or
adverse at depth 4. D-022's "depth 2–4" is therefore supported at depth 2 and
**not supported at depth 4**.

**Amended recommendation:** depth 2 as the default, depth 3–4 only as an
explicitly labelled ablation. Everything else in D-022 is unchanged.

Per the Phase 9A brief, D-022 remains **ASSUMPTION** until the complete
architecture has been tested as a trainable hybrid model.

---

## D-030 — PennyLane gate-sequence parity verified; numerical parity still not
**Status: CONFIRMED** (gate sequence) / **D-023 remains OPEN** (numerics)

`scripts/14_pennylane_source_parity.py` substitutes a recording shim for
`qml`, captures the gate list `pennylane_circuit.apply_circuit` emits, and
replays it through the validated NumPy primitives. The replayed statevector
matches `ReferenceCircuit.state()` with **maximum error 0.00e+00** across all
six architectures and four (n, depth) settings. 6/6 checks pass, covering the
final-layer rotation convention, the `entangle_final_layer` flag, the emitted
CNOT ranges, re-uploading, and `(φ, θ, ω)` parameter ordering.

**Establishes:** the PennyLane module builds the intended circuit — control
flow, gate order, wire assignment and parameter ordering are correct.
**Does not establish:** that PennyLane's own RY/RZ/Rot/CNOT and `qml.jacobian`
agree numerically with ours.

D-023 stays OPEN. `scripts/test_pennylane_parity.py` exits 77. No document
may claim the reference has been cross-validated against PennyLane.

---

## D-031 — D-005 remains OPEN; no data exists
**Status: OPEN** (unchanged, restated after re-verification)

Preflight re-run once in Phase 9A: `www.ebi.ac.uk` refused by egress policy,
`pypi.org` DNS failure, `rdkit`/`torch`/`pennylane` absent. Not retried.

`data/raw`, `data/interim`, `data/processed` contain only `.gitkeep`.
`config/targets_confirmed.json` does not exist, so `02_fetch_activities.py`
would refuse to run — the intended behaviour.

No target ID, record count, compound count or activity value exists anywhere
in this repository. D-005 cannot be applied until real cleaned counts exist.
`docs/LOCAL_EXECUTION_GUIDE.md` gives the exact commands.

---

# Phase 9A.1 additions (2026-12-02)

D-001 to D-031 are PRESERVED AS WRITTEN. Phase 9A.1 was an audit and
research-design phase: no training, no retrieval, no generation.

---

## D-032 — The primary test family is small-angle, not uniform
**Status: CONFIRMED** (`reports/phase9a/phase9a_multiple_testing_scope_audit.csv`)
**Corrects the scope of D-025.**

`scripts/12_paired_reanalysis.py` applied BH to `init == "uniform_0_2pi"` only,
because Phase 8B's "14/32" headline was made there. But D-022/D-029 recommend
`0.01·randn` initialization, so the **small-angle** family is the evidence base
for the recommended architecture. Reporting the uniform result as the evidence
for it was a scope error.

Recomputed (α = 0.05), with every `p_boot` first re-derived from the raw NPZ
(max difference 0.000e+00):

| family | m | BH sig | >1 | <1 | BY sig | >1 | <1 |
|---|---|---|---|---|---|---|---|
| **primary — small-angle** | 32 | **21** | 17 | 4 | 21 | 17 | 4 |
| secondary — uniform | 32 | 18 | 15 | 3 | 16 | 14 | 2 |
| sensitivity — combined | 64 | 39 | 32 | 7 | 37 | 31 | 6 |

Benjamini–Yekutieli is reported because the 8 readout heads are shared across
all conditions at a given qubit count, inducing dependence. BY leaves the
primary family unchanged (21) and trims the others slightly. **The primary
conclusion is robust to the dependence correction.**

Original CSV values are preserved; adjustments are in a new file.

---

## D-033 — Phase 9A bootstrap evidence independently verified
**Status: CONFIRMED** (`reports/phase9a/phase9a_readiness_audit.md` §2)

Audited from `phase9a_raw_gradients.npz`, not from the aggregate CSV:
128 arrays of shape (200, 8) → 200 initializations × 8 readout heads, both arms
present for all 64 conditions. `var_hist`, `var_corr`, `ratio`, both CI
endpoints and `p_boot` all re-derived with **max difference 0.000e+00**;
4000 bootstrap replicates confirmed; 0/64 inconsistencies between the CIs and
the reported flags or p-values.

**Pairing verified end-to-end** by regenerating two conditions from scratch
through the declared `zlib.crc32` seed recipe — re-deriving weights, features
and both arms — reproducing the stored arrays exactly. Both arms consume the
identical `W[i], X[i]`.

Resampling unit: the initialization. Readout heads are a fixed effect, not
resampled, because they are shared across conditions.

Nothing in the bootstrap evidence was unverifiable.

---

## D-034 — `paired_corr_head0` reconciled: same statistic, different subsets
**Status: CONFIRMED**

| subset | median | range |
|---|---|---|
| uniform only (what Phase 9A quoted) | +0.014 | [−0.318, +0.138] |
| all 64 rows (independent review) | +0.041 | [−0.799, +0.894] |
| small-angle only | +0.119 | [−0.799, +0.894] |

Neither value is wrong and neither is changed. The Phase 9A report filtered to
uniform before summarizing and did not say so.

**Definition:** Pearson correlation across the 200 paired initializations of
the scalar readout gradient `d(w₀·z)/dθ₍₀,₀,₁₎`, using **readout head 0 only**,
between the two arms, within one `(schedule, n, depth, init)` condition.

A less noisy supplementary statistic (mean correlation over all 8 heads) is
added as `paired_corr_mean_all_heads`: median +0.028 overall, range
[−0.089, +0.404]. The conclusion is unchanged under either — pairing bought
little.

---

## D-035 — Terminology: existing worktree artifacts, not committed artifacts
**Status: CONFIRMED** (verified: 0 commits, 0 tracked files, 0 remotes)

Phase 8/8B/9A documents repeatedly say "the committed CSV". No commit exists.
The correct term is **existing worktree artifact**.

Historical documents are **not edited**. The full erratum list is in
`reports/phase9a/phase9a_readiness_audit.md` §4.4.

Where `docs/PROJECT_PLAN.md` and this file use "a committed artifact" as an
*evidential standard*, the standard itself is unaffected: it means a real
artifact on disk produced by a real run, not a git object.

---

## D-036 — `python -I` ignores `PYTHONHASHSEED`; the Phase 9A guide was wrong
**Status: CONFIRMED** (demonstrated empirically)

`docs/LOCAL_EXECUTION_GUIDE.md` instructed
`PYTHONHASHSEED=0 python -I scripts/test_pennylane_parity.py`. Isolated mode
implies `-E`, which discards all `PYTHON*` variables. Measured: under `-I` the
hash varied across three runs; without `-I` it was stable.

Doubly wrong — the parity test needs no pinned seed, and `-I` would have
discarded it anyway. Corrected in the rewritten guide, which also states that
pinning the seed on a non-isolated run yields a **deterministic new run, not a
recovery of the historical Phase 8B numbers** (D-024).

The superseded guide is kept at
`reports/phase9a/LOCAL_EXECUTION_GUIDE.phase9a_superseded.md`.

---

## D-037 — Encoder size is an unresolved risk for a 150–300 compound dataset
**Status: ~~OPEN~~ → RESOLVED by D-067 (2026-12-16).** The original entry below
is kept verbatim (D-035). Resolution: the risk was that a *trainable* encoder
(2265→4 ≈ 9000 parameters) would dominate architecture F's 25 trainable head
parameters and make the comparison measure encoder noise while collapsing the
low-data regime. **D-067 removes the trainable encoder entirely**: the 2265-dim
features are reduced to d=4 (= the n=4 qubits of architecture F) by a **fixed,
data-independent random projection** (0 trainable parameters, fit to no data),
and the quantum head is compared against a parameter-matched classical head on
that same fixed representation. Option D's fold-local PCA was data-dependent and
"changes the research question"; the fixed projection does not look at data at
all. The project tests **H2** (all data-learned parameters come only from the n
training compounds); **H1** (pool-learned representation) is declared out of
scope. See `reports/d067_representation_protocol.json` and D-067 below.

**Status: OPEN** — blocks Phase 5/6 design, not Phase 9B auditing

At n=6, depth 2 (quantum block 30, readout 7), with `d = 2048 + D`:

| encoder | total (D=200) | params/compound @150 | quantum share |
|---|---|---|---|
| **A** `d→256→64→6` (current spec) | 592,619 | ~3,951 | 0.0051% |
| **B** `d→16→6` | 36,123 | ~241 | 0.083% |
| **C** `d→6` | 13,531 | ~90 | 0.222% |
| **D** fold-local PCA→6 | 37 | ~0.25 | **81.1%** |

Option A is a textbook over-parameterized regime if D-005 returns 150–300
compounds. Options C and D keep the block under test a meaningful fraction of
what is trained; A does not. Option D adds no trainable parameters and no
leakage **provided PCA is refitted inside every training fold**, but is
unsupervised and changes the research question.

**No encoder is selected.** D-005 is OPEN and the descriptor count D is
unmeasured (Phase 3). This entry exists so the choice is made deliberately
rather than inherited.

---

## D-038 — Matched-block control specified; the 66-parameter figure is depth-4
**Status: ASSUMPTION; SUPERSEDED for the frozen n=4 architecture by D-071
(2026-12-16).** The 66-parameter figures below are for the OLD n=6 plan with a
trainable encoder and depth 2/3/4. The frozen architecture is F, **n=4, L=2**,
with the fixed D-069 representation (no trainable encoder), so the matched
counts are different and are re-derived and **independently verified** in D-071:
quantum block `3nL−n = 20`, classical block
`Linear(4,2,bias=False)+Linear(2,4,bias=True) = 20`, shared readout 5 → **25 per
arm**. The matched-block *principle* (D-028) and the tanh/tanh control
requirement carry over unchanged; only the sizes change. The text below is
preserved verbatim (D-035).

The proposed `Linear(6,5,bias=False)+Linear(5,6,bias=True)` = 66 is confirmed
exact — **but 66 is the depth-4 block size.** At the D-029 default of depth 2
the quantum block has **30** parameters, so that control would over-size the
classical arm by 2.2×.

| depth | quantum | exact classical match |
|---|---|---|
| **2 (default)** | **30** | `Linear(6,2,bias=False)+Linear(2,6,bias=True)` |
| 3 | 48 | `Linear(6,4,bias=False)+Linear(4,6,bias=False)` |
| 4 | 66 | `Linear(6,5,bias=False)+Linear(5,6,bias=True)` |

Required, and previously unspecified:
- **Hidden activation `tanh`** — without a nonlinearity the block is a rank-h
  *linear* map, an unfair control for a block that is strongly nonlinear in its
  parameters.
- **Output activation `tanh`** — the quantum arm emits ⟨Z_q⟩ ∈ [−1,1]; the
  control must match that range or the shared readout sees different scales.
- Shared readout and encoder, identical init seeds per fold; block learning
  rate 5e-3 (what the quantum block gets); identical optimizer, schedule, batch
  order, early stopping and loss; identical scaffold folds with paired seeds.
- **Known asymmetry:** the quantum arm initializes `0.01·randn` (specific to
  rotation angles); the control uses Glorot. Report it and run an
  initialization-scale sensitivity check.

---

## D-039 — The final-ring claim is depth-dependent in both initializations
**Status: CONFIRMED** — **narrows D-025 and D-029**

At n = 6, each contrast judged within its own BH family:

| depth | effect of omitting the final ring | cells |
|---|---|---|
| **1** | **REDUCES** variance | all 4 significant: small-angle 0.47 / 0.42, uniform 0.69 / 0.72 |
| **2** | **INCREASES** variance | all 4 significant: small-angle 4.16 / 4.12, uniform 1.95 / 4.71 |
| 4 | schedule- and init-dependent | 1.45 (higher), 0.95 (ns), 1.07 (ns), 0.74 (lower) |
| 8 | no consistent effect | all ns, 0.92–1.15 |

Depth 2 remains the provisional default, now supported by **both**
initializations rather than uniform alone.

**The final ring must not be described as something to omit unconditionally.**
At depth 1 omission is actively harmful; at depth 4 the sign flips with
schedule and initialization.

---

## D-040 — Phase 9B readiness
**Status: CONFIRMED** (for the audit preconditions) / **two gates remain OPEN**

Met: statistical scope unambiguous (D-032); bootstrap evidence verified
(D-033); correlation discrepancy resolved (D-034); model-size risk documented
(D-037); matched-block control specified (D-038); execution instructions
usable on the user's Windows machine (D-036).

Still OPEN and blocking substantive work:
- **D-023** — PennyLane numerical parity. Not installed; test exits 77.
- **D-005** — ChEMBL sufficiency. No data exists.

Both are user-side environment tasks, not research tasks. A further audit
phase would add documentation without adding evidence.

---

# D-023 verification additions (2026-12-02)

D-001 to D-040 are PRESERVED AS WRITTEN. This section records the D-023
verification work (sub-steps D-023A to D-023D). No training, no retrieval, no
feature extraction, no generation took place, and no other gate was evaluated.

---

## D-041 — D-023 numerical parity: technically verified, formally still OPEN
**Status: OPEN** (formal) — **technical test classification: PASS WITH CAVEATS**

The two labels are deliberately separate. The technical result comes from
real executions. The formal status stays OPEN because the evidence is not yet
in a location that meets this file's standard for CONFIRMED (an artifact on
disk in this repository, D-035): every log, diff and report below lives in
the session scratchpad, outside the project tree.

**Environment** (isolated pip venv, not conda; versions from
`scratchpad/kpc2_py311_freeze.txt` and `scratchpad/testlogs/env_verify_py311.log`):
Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1, PennyLane 0.45.1,
PennyLane-Lightning 0.45.0. Torch and RDKit not installed. The parity test
needs neither, nor ChEMBL or network access to www.ebi.ac.uk.

### What was done

- **D-023A — harness defect found.** The first run of the original
  `scripts/test_pennylane_parity.py` exited **1**, not 0 and not 77: one
  measurement-vector check passed (max err 1.11e-16), then `IndexError` at
  the Jacobian indexing. Cause, established by controlled experiments: the
  weights `w` were a plain NumPy array with no `requires_grad`, so PennyLane's
  autograd layer found no trainable argument and returned an empty `(0,)`
  Jacobian; and the plain `np.array(...)` wrapper around the QNode output
  breaks autograd tracing even when `w` is trainable, giving a correctly
  shaped but **silently all-zero** Jacobian. Same behaviour on
  `lightning.qubit` and `default.qubit`. A defect of the test harness, not
  evidence about the circuit.
- **D-023B — minimal correction in a separate copy.** A trainable
  `pennylane.numpy` copy of the same weights and `pnp.stack` over the QNode
  output. Guards added: Jacobian shape `(n, L, n, 3)`, finiteness, non-zero,
  full-array match against the reference over every weight slot, and a
  per-(layer, qubit, parameter) zero pattern that must equal D-017's
  prediction `{(L−1, q, 2)}` in both implementations. Full matrix of 6
  architectures × 4 `(n, L)` settings = 24 configurations, 208 checks:
  **208/208, exit 0**, twice, on `lightning.qubit`.
- **D-023C — correction transferred to the canonical test** in the session
  working copy `run_copy/scripts/test_pennylane_parity.py` (+58/−1 lines;
  the single removed line is the defective Jacobian expression). Circuits,
  inputs, RNG seed and draw order, reference mathematics and `TOL = 1e-10`
  unchanged. `lightning.qubit`: **208/208, exit 0** in three runs. A negative
  control re-inserting each D-023A defect into a scratch copy made the test
  fail (24/208 and 72/208, exit 1), with every Jacobian-dependent check
  reported FAIL / NOT EVALUABLE and none silently skipped.
- **D-023D — independent device.** A copy of the canonical test differing
  only in device selection (`device_name="default.qubit"`) ran the same 24
  configurations twice: **208/208, exit 0** both times.

### Results

- Each device agrees with **its own** NumPy reference to at most
  **1.33e-15** (readout gradient), against a tolerance of **1e-10**.
  Measurement vectors, full Jacobians and per-parameter gradients: at most
  7.77e-16 on both devices.
- D-017 zero pattern: 24/24 on both devices, with identical zero-group sets.
  `rz_ry` dropped final ω: `max|grad| = 0` in 8/8 on both devices. Every
  trainable parameter has non-zero gradient: minimum 6.796e-04 on both.
- Check names and PASS/FAIL verdicts identical across devices. The two
  devices are not bitwise identical to each other (ULP-level differences in
  74 of 208 detail lines); bitwise agreement between devices was not
  required.

### Reproducibility note

`default.qubit` reproduced bitwise across runs with no setting. Under its
default multithreading, `lightning.qubit` varies at ULP level (~1e-16)
between runs and between calls, because of OpenMP reduction order; verdicts
are unaffected. **With `OMP_NUM_THREADS=1`, `lightning.qubit` is bitwise
reproducible** (two canonical runs byte-identical). Record and use that
setting whenever bitwise reproduction is needed.

### Effect on earlier entries (which are not edited)

- **D-023**: its precondition — "until `scripts/test_pennylane_parity.py`
  reports PASS" — is met technically in `run_copy`, but only after correcting
  that script. As written, the test in the archive and in the user's local
  project still contains the defective expression and **exits 1** whenever
  PennyLane is installed. D-023's rule against claiming cross-validation
  therefore still governs repository documents until formal closure.
- **D-030**: "numerical parity still not" is superseded technically: the
  numerics now agree, on two devices. D-030's own gate-sequence finding is
  unchanged.
- **D-040**: the description "Not installed; test exits 77" no longer
  describes this environment. The D-023 gate remains OPEN, for the reason
  stated above, not for a missing dependency. D-040's D-005 line is
  unaffected.

### Open caveats

1. One random `(x, w, ro)` point per configuration (24 points in all). This
   is parity at the sampled points, not a proof of general equivalence.
2. Both devices were compared using the same `parameter-shift`
   differentiation rule. The rule itself is checked against finite
   differences separately, in `scripts/test_numpy_sim.py`.
3. The test environment is an isolated pip venv, not conda. **The full
   project environment of `environment.yml` has not been built or verified
   through conda; no such claim is made.**
4. The results hold for the tested version set: Python 3.11.18,
   NumPy 2.4.6, SciPy 1.17.1, PennyLane 0.45.1, PennyLane-Lightning 0.45.0.
   PennyLane 0.45.1 is far above `environment.yml`'s `>=0.35` lower bound.
5. The corrected test exists only in the session working copy `run_copy`. It
   has not been transferred to the user's local project or the archive.
6. The evidence does not yet meet the repository artifact standard: it is in
   the session scratchpad, not in the project tree.
7. Other project documents still carry the old BLOCKED / exit-77 wording:
   `README.md`, `docs/PROJECT_PLAN.md`, `docs/LOCAL_EXECUTION_GUIDE.md`, and
   the docstring of `src/quantum/pennylane_circuit.py` ("never executed").
   They were deliberately not changed in this step.

### Evidence (session scratchpad)

| Step | Location |
|---|---|
| D-023A | `diag/d023a.py`, `diag/d023a2.py`, `testlogs/d023a_diag_*.log`, `testlogs/pl_parity_py311.{log,exitcode}`, `testlogs/env_verify_py311.log` |
| D-023B | `d023b/` — `D023B_REPORT.md`, corrected copy, `D023B_changes.diff`, `run{1,2}.log`, `results_run{1,2}.json`, `supp_omp1_run{1,2}.*`, `determinism_diag.log` |
| D-023C | `d023c/` — `D023C_REPORT.md`, `D023C_canonical_changes.diff`, `canonical_default.log`, `canonical_omp1_run{1,2}.log`, `negative_control/` |
| D-023D | `d023d/` — `D023D_REPORT.md`, `D023D_vs_canonical.diff`, `default_qubit_run{1,2}.log`, `comparison_summary.txt` |
| environment | `kpc2_py311_freeze.txt` |

### To move to CONFIRMED (a separate task)

Copy the evidence into the project tree, transfer the corrected test to the
user's local project, re-run there and record the result. Until then: OPEN.

---

# D-023 closure additions (2026-12-03)

D-001 to D-041 are PRESERVED AS WRITTEN. This section records how D-041's
conditions for D-023 were met.

No training, retrieval, feature extraction, generation or hardware job took
place, and no other gate was evaluated.

---

## D-042 — D-023 numerical parity: CONFIRMED, narrow scope
**Status: CONFIRMED** (narrow scope: numerical parity between the NumPy reference circuit and the PennyLane implementation on statevector simulators, under the recorded configurations) — **technical classification: PASS WITH CAVEATS**

**Supersedes D-041.** D-041 is preserved as written; it recorded D-023 as
OPEN.

**Closes D-023 within the scope above, and only within it.** D-005 is
unaffected and remains **OPEN**.

### D-041's conditions, and how each was met

D-041: *"Copy the evidence into the project tree, transfer the corrected test
to the user's local project, re-run there and record the result."*

| D-041 condition | How it was met | Evidence |
|---|---|---|
| Evidence copied into the project tree | 55 D-023A–D files copied verbatim, each checked byte-for-byte against its source | `reports/phase9b_d023/` (`MANIFEST_SHA256.txt`), commit `e4e4df5` |
| Corrected test in the project | The canonical `scripts/test_pennylane_parity.py` is the corrected test (Git object `f3aa68d2…`). It equals the original test plus the reviewed D-023C diff. | `evidence/d023b/test_pennylane_parity_original_copy.py` + `evidence/d023c/D023C_canonical_changes.diff` |
| Re-run in the repository | Linux, in-repository, twice: 208/208, exit 0. The run with `OMP_NUM_THREADS=1` is byte-identical to the D-023C runs. | `reports/phase9b_d023/runs/` (`RUNS_MANIFEST_SHA256.txt`) |
| Transferred to **the user's local project** and **re-run there** | The owner's native-Windows clone at `e4e4df5`. Test Git object identical (`f3aa68d2…`). 208/208, exit 0, empty stderr. The operator's script ran `git status --short` after the test and recorded the result as `STATUS: CLEAN` in `git_state.txt`. The raw output was not kept, so this is a summary the script generated, not a verbatim Git-status capture. The clean tree before the run is from the operator's report. | `reports/phase9b_d023/windows_local/` (`WINDOWS_LOCAL_SHA256.txt`, `WINDOWS_LOCAL_MANIFEST.md`) |
| Result recorded | The captured stdout, stderr, exit code and Git state are stored byte-for-byte, with their provenance. | as above |

D-041 also gave its own reason for staying OPEN: the evidence was outside the
repository's CONFIRMED standard (D-035). On adoption that reason no longer
applies:
- the Linux run artifacts (`runs/`) are already committed in `e4e4df5`;
- the Windows artifacts (`windows_local/`) are committed in the same commit
  that adopts this entry.

### Tested configurations

These are separate configurations, not one environment.

| | Linux (Stage 3, in-repository) | Windows (owner's local clone) |
|---|---|---|
| OS | Ubuntu 24.04 container, Linux 6.18 | native Windows, PowerShell |
| Python | 3.11.18 (pip venv) | 3.12.10, 64-bit, MSC v.1943 |
| NumPy / SciPy | 2.4.6 / 1.17.1 | 2.4.6 / 1.17.1 |
| PennyLane / Lightning | 0.45.1 / 0.45.0 | 0.45.1 / 0.45.0 |
| Device | `lightning.qubit` | `lightning.qubit` |
| Threading | default, and `OMP_NUM_THREADS=1` | default (not recorded otherwise) |
| Result | 208/208, exit 0, both runs | 208/208, exit 0 |
| Largest error (tolerance 1e-10) | 1.33e-15 | 1.97e-15 |
| Source of the environment record | captured `run_metadata.json` | operator terminal transcript (not in the evidence files; see `WINDOWS_LOCAL_MANIFEST.md` §4) |

**Earlier runs (D-023B–D, session environment):**
- 208/208 on `lightning.qubit`;
- 208/208 on `default.qubit`;
- largest error 1.33e-15.

**Consistency across all runs:**
- every run reports the same 208 check names and verdicts;
- the values that depend on the random seed are identical everywhere: the
  smallest trainable gradient is 6.796e-04, and the smallest per-configuration
  max|Jacobian| is 2.561e-01.

**Line endings.** On Windows the test file is checked out with CRLF line
endings, so its SHA-256 there is `93dd4360…`. The repository stores it with LF,
giving `09f2436f…`. Both are the same Git object, `f3aa68d2…`. This was
verified independently by converting the LF file to CRLF. The two files differ
only in line endings, not in content.

### What this establishes

The NumPy reference (`src/quantum/reference_circuit.py`) and the PennyLane
implementation (`src/quantum/pennylane_circuit.py`) agree to at most
**1.97e-15** (tolerance **1e-10**) on:
- the full measurement vector ⟨Z_q⟩;
- the full Jacobian over every weight slot;
- the gradient for each trainable parameter;
- the full-readout gradient.

The coverage is:
- **Architectures:** all six (A–F, `ARCHITECTURES`).
- **Settings:** (n, L) = (4,1), (4,2), (5,3), (6,2), giving 24 configurations
  and 208 checks.
- **Structural checks, which hold in both implementations:**
  - the D-017 zero pattern;
  - E/F's dropped final ω is exactly inert (`max|grad| = 0`);
  - every trainable parameter has a non-zero gradient.

**Rule now in force.** Repository documents may state that the NumPy
reference agrees numerically with the PennyLane implementation, **within this
scope and with these caveats**. Under D-023, no document could state that.

### What this does NOT establish

- no quantum advantage (D-015 stands);
- no superior predictive performance and no model-performance result of any
  kind;
- no validated KPC-2 inhibitor, hit or drug-discovery result;
- no execution on quantum hardware and no hardware advantage;
- no validation of the full pipeline (data, encoder, hybrid model,
  evaluation);
- **not** a resolution of D-005, which remains OPEN and still blocks
  Phases 3–12 (as stated in D-005).

### Caveats

1. **One random point per configuration** (24 points; seed 31337). Weights are
   uniform on [0, 2π) and inputs uniform on [−π/2, π/2]. The test shows parity
   at these sampled points; it does not prove equivalence in general.
   The small-angle initialization region, which is the primary test family
   (D-032), was not sampled specifically.
2. **Differentiation methods** (updated 2026-12-04; as first recorded, this
   caveat said `backprop` and `adjoint` remained untested).
   - The D-023 parity test used the `parameter-shift` rule only. The rule
     itself is checked against finite differences in
     `scripts/test_numpy_sim.py`.
   - A further committed test, `scripts/test_pennylane_training_diff.py`
     (commit `478b21336a34fd32861b42e4cf5faf13a7985d09`), checks exactly
     two pairs against the reference: `backprop` on `default.qubit` and
     `adjoint` on `lightning.qubit`.
   - Coverage: six architectures × four (n, L) settings = 24
     configurations; one abstract input and two weight points per
     configuration; 96 method evaluations; 720 checks.
   - Result: both methods passed all 48 of their evaluations (720/720).
     Largest output error 1.221e-15 (backprop) and 9.992e-16 (adjoint);
     largest Jacobian error 1.443e-15 for both.
   - Tracker: backprop used one execution and no derivative calls per
     Jacobian; adjoint used two executions and two derivative passes. No
     parameter-shift fan-out occurred.
   - Run and provenance: `reports/d042_training_diff/` (evidence commit
     `e671a3cea32addd19fa61a9ecc292542f43fd7b3`).
   - **This resolves the former untested status only for these two
     device/method pairs and the tested configurations.** It does not
     validate full hybrid-model training, the Torch interface or
     `TorchLayer`, any other PennyLane differentiation method or device, or
     hardware behaviour.
   - Full-MSE gradient chain (added 2026-12-06):
     `scripts/test_pennylane_full_mse_gradient.py` differentiates the
     complete synthetic objective (circuit outputs, linear readout,
     full-batch MSE) with `qml.grad` for the same two pairs.
     - Configuration: architecture F only, n = 4, L = 2; one fixed
       six-sample synthetic batch; five fixed parameter points; 25 optimized
       coordinates (20 circuit, 4 readout, 1 bias).
     - Each point is compared with a NumPy analytic chain rule and with
       central finite differences.
     - Result: 144/144 checks in each of two runs. Largest error against
       NumPy: 9.992e-16 (outputs) and 4.718e-16 (gradient). NumPy vs finite
       differences: at most 2.073e-10.
     - adjoint/lightning agreed numerically within tolerance; it was not
       byte-identical between the runs.
     - Evidence: `reports/d042_full_mse_gradient/`.
     - These are gradient evaluations at fixed points. **No optimizer step,
       training or optimizer trajectory was tested.** Its D-017 checks are
       structural consistency checks for F only.
3. **Environments.** Two pip-style environments, not conda. The project's
   `environment.yml` has still not been built or verified.
4. **Versions.** Results hold for the tested versions: NumPy 2.4.6,
   SciPy 1.17.1, PennyLane 0.45.1, PennyLane-Lightning 0.45.0, and Python
   3.11.18 (Linux) or 3.12.10 (Windows).
5. **Threading.**
   - Linux, `OMP_NUM_THREADS=1`: output byte-identical across repeated runs.
   - Linux, default multithreading: last-digit differences between runs, far
     inside the unchanged 1e-10 tolerance.
   - Windows: one run, at default threading; it was not compared byte-for-byte
     with another run.
6. **What was not tested:**
   - re-uploading switched off;
   - depth 4, e.g. the n = 6, L = 4 block with 66 trainable parameters (D-038);
   - n > 6;
   - shots;
   - noise;
   - `qml.qnn.TorchLayer` and the Torch interface;
   - batched inputs;
   - the encoder, readout training and the full hybrid model.
7. **Unused final-ω slots in E/F (Phase 6 implementation risk).**
   - **Current code:** the weight array keeps shape (L, n, 3), and for
     `final_rot="rz_ry"` the slots `w[L-1, :, 2]` are not applied. They are
     left out of `trainable_indices()` and out of every parameter count. The
     test confirms their gradient is exactly 0.
   - **Counts depend on n and L.** The general E/F trainable count is
     **`3nL − n`**, out of `3nL` tensor entries. The figures used in
     D-018/D-027/D-038 are for **n = 6 qubits only**:

     | n | L | full (L, n, 3) tensor entries | trainable (`3nL − n`) | unused final-ω slots |
     |---|---|---|---|---|
     | 6 | 2 | 36 | **30** | 6 |
     | 6 | 4 | 72 | **66** | 6 |

     30 and 66 are **not** architecture-independent constants. Any other n or L
     gives other counts, so always derive the count from `n_trainable`.
   - **No training or optimizer code exists yet.** If Phase 6 passes the whole
     (L, n, 3) array as one trainable tensor (for example through
     `TorchLayer` `weight_shapes`):
     - the n unused slots would be counted by `numel()`: `3nL` instead of
       `3nL − n`. For n = 6 that is 36 instead of 30 at L = 2, and 72 instead
       of 66 at L = 4. That would break the matched-block comparison (D-018,
       D-038).
     - they would receive zero gradient. Weight decay would still change them:
       invisible in the output, but an undocumented difference between the two
       arms of the comparison.
   - **Phase 6 must** either pass only the trainable parameters, or mask the
     slots and report the count from `n_trainable`.
   - The full-rotation families A–D carry their own inert final ω (D-017),
     and there it *is* counted as trainable. That is why D-018 adopted the
     two-parameter final layer; it is not a defect of architecture F.

### Effect on earlier entries (which are not edited)

| Entry | Effect |
|---|---|
| **D-023** | Its condition is met within the scope above. |
| **D-014** | The intended cross-check of the simulator against PennyLane is now done, for this scope. |
| **D-030** | Its "numerical parity still not" is superseded. Its gate-sequence finding stands. |
| **D-040** | Its D-023 line is superseded. Its D-005 line is unaffected. |
| **D-041** | Superseded as to formal status. Its caveats 1–4 carry forward as caveats 1–5 above. Caveats 5–6 are resolved (corrected test transferred; evidence in the tree). Caveat 7 (stale BLOCKED / exit-77 wording) still applies until the documents listed there are updated. |

`scripts/14_pennylane_source_parity.py` and its existing artifact
`reports/phase9a/pennylane_source_parity.json` still print "D-023 remains
OPEN". They are historical outputs and are left unchanged, to keep their
provenance intact.

### Evidence

| What | Where |
|---|---|
| D-023A–D | `reports/phase9b_d023/evidence/`, `reports/phase9b_d023/reports/{original,presentation}/` |
| Linux in-repository runs | `reports/phase9b_d023/runs/` |
| Windows local run | `reports/phase9b_d023/windows_local/` |
| Integration and provenance notes | `reports/phase9b_d023/INTEGRATION_NOTES.md` |
| backprop / adjoint check (caveat 2) | `scripts/test_pennylane_training_diff.py`; run archived in `reports/d042_training_diff/` |
| Full-MSE gradient chain, five fixed points (caveat 2) | `scripts/test_pennylane_full_mse_gradient.py`; two runs archived in `reports/d042_full_mse_gradient/` |

**Next project gate:** Phase 1 / **D-005** (ChEMBL data feasibility,
`docs/LOCAL_EXECUTION_GUIDE.md` §4). D-005 remains **OPEN**. This decision
does not start or complete any later phase.

## D-043 — Synthetic optimizer-update and trajectory validation, narrow scope
**Status: CONFIRMED** (narrow synthetic optimizer-update and trajectory mechanics; architecture F, n = 4, L = 2, one fixed synthetic batch, two parameter points, two device/method pairs) — **technical classification: PASS WITH CAVEATS**

**Supersedes only** the statement in D-042 caveat 2 that "No optimizer step,
training or optimizer trajectory was tested", and only for the configuration
below. D-042 is preserved as written. Its statevector numerical-parity scope
is unchanged. D-005 is unaffected and remains **OPEN**.

### Test and configuration

`scripts/test_pennylane_optimizer_trajectory.py` (Git blob `b24446e1…`,
SHA-256 `003a6ce6…`, introduced in commit `e982afb`).

| Item | Value |
|---|---|
| Architecture | F (`F_corr_range1_2p`), n = 4 qubits, L = 2 layers, `final_rot="rz_ry"` |
| Data | one fixed synthetic batch of 6 samples (seeded abstract numbers) |
| Parameter points | two: P0 (seeds 81003/81004) and P2 (seeds 81023/81024) |
| Optimization vector | 25 coordinates: 20 trainable circuit parameters, 4 readout weights, 1 bias |
| Optimizer | the actual PennyLane API, `qml.GradientDescentOptimizer`, via `step_and_cost()` |
| Steps / step size | 8 steps, 1e-3 |
| Objective | full-batch MSE of a linear readout of ⟨Z_q⟩, float64 |
| Device/method pairs | `default.qubit` + `backprop`; `lightning.qubit` + `adjoint` |
| Reference | an independent, device-free NumPy gradient-descent trajectory from the same start |

At every step the test checks:
- the objective value against NumPy;
- the PennyLane gradient against the NumPy analytic gradient;
- the update returned by `step_and_cost()` against the NumPy update
  `p − 1e-3 · grad_NumPy(p)`, computed from the same current point.

For each point and pair, it then checks the whole nine-state trajectory against
the NumPy trajectory, and the two pairs against each other.

Tolerances were frozen before the first run:

| Check | backprop | adjoint |
|---|---|---|
| Objective value | 1e-10 | 1e-10 |
| Gradient | 1e-10 | 1e-8 |
| Update | 1e-12 | 1e-10 |
| Trajectory vs NumPy | 1e-9 | 1e-7 |
| backprop vs adjoint (trajectory) | 1e-7 | 1e-7 |

**D-017 masking rule.** The four unused final-layer ω slots
(`w[1, q, 2]`, q = 0..3) are excluded from the optimizer vector. They are held
fixed while the full (2, 4, 3) tensor is rebuilt inside the objective. The test
checks that the vector has exactly 25 coordinates, and that the four slots are
exactly equal (`np.array_equal`) before and after the 8 steps. This is how
Phase 6 must treat these slots (D-042 caveat 7), shown here for this
configuration only.

### Result

**154/154 checks**: exit 0, empty stderr, no warnings (run with
`-W error::Warning`), on 2026-12-11.
- Environment: Linux, Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1,
  PennyLane 0.45.1, PennyLane-Lightning 0.45.0, Autograd 1.8.0.
- Largest observed errors, over both points and both pairs:
  - gradient 5.551e-16;
  - update 2.776e-17;
  - objective 2.220e-16;
  - trajectory vs NumPy 2.776e-17;
  - backprop vs adjoint 2.776e-17.
- Loss values are printed as observations only. No check asserts that the
  loss decreases.
- **Evidence:** `reports/d043_optimizer_trajectory/` holds the verbatim
  stdout and stderr, `run_metadata.txt` and `MANIFEST_SHA256.txt`.
- Two earlier runs of the same test blob are in
  `reports/d042_optimizer_trajectory/` (commit `e4e9236`). Both were 154/154,
  but were archived without metadata or hashes and were not adopted by any
  entry.
  - Against them, the only differing stdout lines (apart from runtime) are
    adjoint/`lightning.qubit` float64 last-digit differences, at most a few
    1e-16 (D-042 caveat 5).
  - The NumPy-reference and backprop output is identical.
  - They corroborate this result; the adopted evidence is the D-043 archive.

### What this does NOT establish

- convergence or successful optimization. The 8 steps at 1e-3 make this an
  update-correctness check, not an optimization run;
- predictive performance or model quality;
- a complete Phase 6 hybrid model (**Phase 6 remains not started**);
- the classical encoder, the Torch interface or `qml.qnn.TorchLayer`;
- native batch execution;
- the 6-qubit default configuration or the depth-4 configuration (D-038),
  any other architecture, size, optimizer, step size, device or
  differentiation method;
- real biological data or chemistry;
- quantum hardware, shots or noisy simulation;
- quantum advantage (D-015 stands);
- anything about D-005, which remains **OPEN**.

### Caveats

1. Two parameter points and one batch. This is agreement at sampled points
   over 8 steps, not a proof for all inputs or horizons.
2. Default threading. The adjoint/`lightning.qubit` output is not
   byte-identical between runs; it agrees well within tolerance.
3. The interpreter was a session-local pip venv with the versions above. The
   project's `environment.yml` is still not built or verified (D-042
   caveat 3).

---

# Phase 1.4–1.5 additions (2026-12-13 to 2026-12-15)

D-001 to D-043 are PRESERVED AS WRITTEN. Phase 1.4 performed the first real
ChEMBL retrieval in this environment; Phase 1.5 adds the mass-unit sensitivity,
the Ki endpoint, and closes D-005. Where these change an earlier conclusion, a
new entry below supersedes the old one; the old entry is not edited (D-035).

---

## D-044 — Mass-unit → nM conversion is a separate assumption, used only as an UPPER BOUND
**Status: CONFIRMED (method + scope)** — the conversion is defined and
implemented, but it is **not** part of the primary D-005 count. D-005 itself is
closed separately (D-045).

### The problem

The primary KPC-2 IC50 retrieval (ChEMBL_37, 17 records) loses 11 of 17 records
at the unit stage because they are reported in `ug.mL-1`, a **mass**
concentration. The frozen `to_nM` contract (`src/preprocess/filters.py`, D-007)
deliberately refuses mass units: converting one to a molar concentration needs
the compound's molecular weight, which is an added assumption, so those records
are dropped and counted, never silently converted.

### What is assumed

A `ug.mL-1` value is converted with

```
nM = value[ug/mL] * (1e-3 g/L per ug/mL) / MW[g/mol] * 1e9
   = value[ug/mL] * 1e6 / MW[g/mol].
```

- **MW is RDKit `Descriptors.MolWt`, the AVERAGE molar mass.** This is the
  correct quantity for a bulk mass concentration weighed on a balance.
  `ExactMolWt` (the monoisotopic mass) is a mass-spectrometry quantity and is
  **wrong** here; it is not used.
- MW is taken from the **raw ChEMBL `canonical_smiles`** (the parent
  structure), before standardization.

### Error sources this introduces (why it is only an upper bound)

1. **Salt / free-base form.** The material actually weighed in the assay may be
   a salt (higher MW) while ChEMBL stores the parent structure. The true molar
   concentration is then lower than computed, so the converted potency is
   optimistic.
2. **Purity.** A mass concentration assumes 100% pure compound; it rarely is.
3. **Assay format.** `ug.mL-1` is common in whole-cell / MIC-style readouts,
   whose relationship to a purified-enzyme IC50 is not one-to-one. Mixing them
   with enzyme-assay nM values is itself questionable (this is a *format*
   difference, not evidence of inactivity).

Because of these, the conversion can only ever say *how many compounds there
could be if every mass measurement were a usable molar potency* — an **upper
bound** on the count, not a corrected count.

### Implementation

`scripts/03_feasibility_d005.py` gains an opt-in `--mw-sensitivity` flag.

- **Without the flag the behaviour and the primary
  `reports/d005_feasibility_<endpoint>.*` outputs are byte-for-byte unchanged**
  (`run()` and `write_reports()` are untouched; proven by
  `scripts/test_feasibility_d005.py`, which asserts the primary files are
  byte-identical after a sensitivity run).
- With the flag, `ug.mL-1` rows are pre-converted to nM (originals kept in
  `_mw_orig_value` / `_mw_orig_units`, the MW used in `mw_g_per_mol`) and the
  **same tested chain** runs. Output goes ONLY to
  `reports/d005_sensitivity_mw_<endpoint>.{md,json}`.

### Result for KPC-2 IC50 (ChEMBL_37)

All 11 `ug.mL-1` rows convert (MW 348.4–466.4 g/mol). Upper-bound count:
**15 unique compounds** (vs the primary **5**). Band still **`<150`**. The
upper bound does not approach the threshold.

### What this does NOT establish

- that the 11 mass-unit measurements are usable potencies (the error sources
  above are unquantified);
- any change to the primary count of 5 (D-045);
- that `ug.mL-1` enzyme-inhibition and whole-cell readouts are comparable.

---

## D-045 — D-005 is CLOSED — NEGATIVE: KPC-2 has too little usable data for single-target modelling
**Status: CLOSED — NEGATIVE** (2026-12-15).
**Supersedes D-005 and D-031.** Both are preserved as written (D-035): D-005
set the decision rule; D-031 recorded that no data existed yet. Neither is
edited. D-005 was OPEN; applying its own documented rule to real, audited
counts now closes it, and the outcome is negative.

### The audited counts (real ChEMBL_37 data, reproducible)

All counts come from `scripts/03_feasibility_d005.py` over the committed raw
retrievals; every stage reports before/removed/after. No count is asserted by
hand.

| endpoint | raw records | unique usable compounds | report |
|---|---:|---:|---|
| IC50 (primary) | 17 | **5** | `reports/d005_feasibility_IC50.md` |
| IC50, D-044 mass-unit UPPER BOUND | 17 | **15** | `reports/d005_sensitivity_mw_IC50.md` |
| Ki | 3 | **2** | `reports/d005_feasibility_Ki.md` |
| distinct compounds across IC50 ∪ Ki (NOT pooled) | — | **5** | `reports/d005_endpoint_summary.md` |

The two Ki compounds (`CHEMBL404`, `CHEMBL777`) are both already in the IC50
set, so Ki adds **zero** new distinct compounds. IC50 and Ki are not pooled for
modelling (D-006); the union is an accounting figure only.

### Applying the D-005 rule

The decision rule (D-005) bands on unique usable KPC-2 compounds:
`>= 300` proceed; `150-299` proceed with caveats; `< 150` single-target
modelling is not defensible.

- Primary IC50 count: **5** → band **`< 150`**.
- Even the optimistic D-044 upper bound (15) and the distinct-compound union
  (5) are in the same band. Distance to the nearest threshold (150) is ~135–145
  compounds — not a marginal miss.

**Decision: single-target KPC-2 activity modelling is not defensible.** D-005
is closed negative.

### What this means, and what it does NOT mean

- It does **not** mean the compounds are inactive. The dominant loss is
  measurement *format*, not biology: 11 of 17 IC50 records are `ug.mL-1`
  mass-concentration readouts that are not molar potencies without an added
  assumption (D-044), and one Ki record is ChEMBL-flagged "Outside typical
  range". These are reported, not treated as evidence of inactivity.
- It does **not** activate D-004 (class A pooling), which stays UNVERIFIED and
  forbidden here by D-003/D-006. Pooling is not used to manufacture a dataset.
- It does **not** change the research question by fiat. The consequence for
  scope is recorded separately as a reframing decision (D-046) and an open
  question for the owner (D-047).
- It is release-specific: the counts are ChEMBL_37 (2026-12-15 retrieval,
  provenance sidecars committed). A later release could change them; re-running
  the committed scripts reapplies the same rule.

---

## D-046 — Primary deliverable reframed to the data-independent methods contribution
**Status: CONFIRMED (scope/positioning)** — follows from D-045.

With single-target KPC-2 modelling off the table (D-045), the project's
defensible primary output is the body of **data-independent** quantum-circuit
work that does not depend on the ChEMBL dataset:

- the CNOT-ring / qubit-0 zero-gradient finding and its correction under the
  full readout (D-010, D-016);
- the exactly-unobservable final-layer `RZ(ω)` result (D-017);
- gradient-variance decay ∝ 2⁻ⁿ at 4–10 qubits (D-012);
- the small-angle initialization finding (D-013, D-020, D-032);
- PennyLane↔NumPy numerical parity, narrow scope (D-030, D-042);
- synthetic optimizer-update / trajectory validation, narrow scope (D-043).

The KPC-2 data-insufficiency result is **not deleted or hidden**: it remains a
documented, reproducible **negative** feasibility finding (D-045), which is a
legitimate result and must be reported as one (consistent with D-015, which
requires null results to be reported).

This entry changes *which result is presented as primary*. It does **not**
assert any model-performance or quantum-advantage claim (D-015 stands), and it
does not start Phase 6 (still not started).

### Component portability (for whatever direction is chosen in D-047)

| Component | Depends on the KPC-2 dataset? | Reusable as-is |
|---|---|---|
| Quantum ansatz family (arch. E/F), readout, parameter census | no | yes |
| Gradient-variance / barren-plateau diagnostics | no | yes |
| PennyLane↔NumPy parity + optimizer-trajectory harness | no | yes |
| ChEMBL retrieval + provenance pipeline (`src/chembl`, `02_fetch`) | target-specific, not dataset-size-specific | yes, for any target |
| Audited feasibility counting (`03_feasibility_d005`, `04_endpoint_summary`) | no (generic over endpoints) | yes |
| SMILES standardization + scaffold split (`src/preprocess`) | no (generic small-molecule) | yes, for small molecules |
| Any trained KPC-2 model | — | does not exist (blocked by D-045) |

---

## D-047 — OPEN QUESTION: project-scope conflict (small-molecule QSAR vs. QML protein design)
**Status: CLOSED — Formulation A confirmed by owner (2026-12-15).** The
original question text below is preserved verbatim (D-035); the resolution is
appended as a CLOSURE subsection at the end of this entry.

There is a genuine conflict between two framings of this project, and it is the
owner's to resolve, not mine. Recording it, not settling it.

### The two formulations, side by side

| | Formulation A — as the repository is written | Formulation B — as the owner states the real goal |
|---|---|---|
| Task | **Predict** KPC-2 inhibitor activity (small-molecule QSAR regression) | **Design** proteins with a QML approach |
| ML type | discriminative / predictive | generative |
| Object modelled | small-molecule ligands (SMILES → activity) | protein sequence and/or structure |
| Data needed | labelled ligand–activity pairs (ChEMBL) | protein sequences/structures + a design objective |
| Current repo support | fully scaffolded (all docs, `src/`, Phases 0–12 plan) but **blocked by D-045** on the KPC-2 data | **not present**: no sequence/structure data path, no generative model, no protein featurization |

These are different problems (prediction vs. generation; ligand vs.
sequence/structure). Every decision record so far (D-001…D-046, PROJECT_PLAN,
README) describes Formulation A.

### What the current codebase supports / does not support

- **Supports (Formulation A, and reusable):** the quantum ansatz and its
  diagnostics, the gradient-variance and parity/optimizer harnesses, the
  provenance-carrying ChEMBL retrieval, the audited feasibility counting, and
  SMILES standardization + scaffold splitting. See the D-046 portability table.
- **Does NOT support (Formulation B):** there is no protein-sequence or
  -structure ingestion, no generative/decoder model, no sequence/structure
  featurization, no design objective or oracle, and no evaluation for generated
  proteins. The ChEMBL/SMILES pipeline and scaffold split are **ligand**
  machinery and do not transfer to protein design.

### Why this is not resolved here

Changing the research question is explicitly out of scope for an engineering
session (D-003/D-005 discipline: "do not silently change the research
question"). Reframing to protein design would be a new project charter, new
data, and new models — an owner decision.

### What is needed from the owner (sign-off options)

1. **Stay with Formulation A**, accept D-045 (KPC-2 data insufficient), and
   present the data-independent methods contribution (D-046) as the result;
   optionally re-run feasibility for a *different*, data-rich target using the
   same pipeline.
2. **Pivot to Formulation B** (QML protein design): open a new charter; specify
   data sources, the generative model, and evaluation; keep only the portable
   quantum-circuit components (D-046 table).
3. **Something else** the owner defines.

Until the owner chooses, the repository continues to describe Formulation A,
with D-045 and D-046 as the current honest state.

### CLOSURE (2026-12-15)

**The owner chose Formulation A (option 1).** The project stays
small-molecule KPC-2 inhibitor activity **prediction** (QSAR). It is **not**
pivoted to protein design, and the research question is unchanged.

**Clarification recorded so this does not reopen:** the owner's earlier phrase
"QML for protein design" referred to **visualization** — protein-structure and
simulation *figures* for illustration and communication — not to the ML task.
It was never a request to change the modelling target from small-molecule
ligands to protein sequences/structures. The figure policy that follows from
this is D-048.

Consequences:
- Formulation B is out of scope. No protein-sequence/structure ingestion,
  generative model, or design objective is added.
- The KPC-2 data-insufficiency finding (D-045) stands and is **not** deleted.
- Because single-target KPC-2 modelling is not defensible on its own data,
  the method is exercised on a separate, pre-registered **benchmark** target
  (D-049) — explicitly a methods benchmark, not a KPC-2 result.

---

## D-048 — Figure policy: protein/structure images are illustration only
**Status: CONFIRMED (policy)** — follows from D-047 closure.

The owner wants protein-structure and simulation figures for communication.
This entry fixes what such figures may and may not imply, so they never leak a
claim the project does not support (D-015).

1. **Protein-structure images** (e.g. a KPC-2 PDB rendering) may be used
   **only as contextual illustration**. Every such figure's caption must state
   explicitly that it is **not a model input and not a model output**, and that
   the project is **not structure-based**.
2. **No figure may imply** docking, structure-based design, molecular dynamics
   as evidence, or any wet-lab validation (D-015). The project is
   ligand-based QSAR on public activity data; figures must not suggest
   otherwise.
3. **"Simulation figures" = real results**, and are labelled as such and kept
   separate from illustrations: quantum-circuit diagrams, gradient-variance
   heatmaps, parameter-count tables, and learning curves. These depict actual
   computations in this project.
4. **Provenance.** Every figure-producing script and its output carries
   provenance and lands under `reports/figures/` (existing practice): the
   generating script, inputs, and a UTC timestamp. Illustrations that are not
   generated from project data (e.g. an external PDB image) must name their
   external source in the caption and must not be presented as a project
   result.

No figures are produced by this entry; it is the policy Phase 8/9 reporting
must follow.

---

## D-049 — PRE-REGISTERED benchmark target-selection rule (written before any count)
**Status: CONFIRMED (rule pre-registered).** The rule in this entry is fixed
**before** any candidate's compound count is queried. It is applied verbatim in
a later, separate step; the outcome is accepted whatever it is. The applied
result is recorded separately (see the application note at the end, added only
after this rule was committed).

### Why a benchmark target at all

KPC-2 has too little usable data for single-target modelling (D-045). To
exercise and evaluate the method honestly, the low-data hypothesis (D-050) is
tested on a **different, data-rich** target. This is a **methods benchmark**,
**not** a KPC-2 result, and it does **not** erase or weaken D-045. The KPC-2
negative finding stands on its own.

### Candidate pool (fixed, mechanism-justified)

Candidates are **serine β-lactamases** (Ambler class A, C, or D), chosen for
mechanistic relatedness to KPC-2 (a class A **serine** carbapenemase: all
share the serine-hydrolase catalytic mechanism). Class B **metallo**-β-
lactamases (di-zinc; NDM-1 and relatives) are excluded — different mechanism.

The candidate enzymes, fixed here before counting, are:

| # | enzyme | Ambler class | rationale |
|---|---|---|---|
| 1 | AmpC β-lactamase, *E. coli* | C | serine; large inhibitor literature |
| 2 | AmpC / PDC, *P. aeruginosa* | C | serine; clinically important |
| 3 | TEM-1 | A | serine; archetypal class A, same class as KPC-2 |
| 4 | SHV-1 | A | serine; same class as KPC-2 |
| 5 | CTX-M-15 | A | serine; same class as KPC-2 |
| 6 | OXA-48 | D | serine carbapenemase; mechanism-relevant |
| 7 | OXA-23 | D | serine carbapenemase; mechanism-relevant |

Exclusions, fixed here:
- **KPC-2 (CHEMBL6132)** — the primary target, not a benchmark of itself.
- **NDM-1 (CHEMBL1667695)** and all class B metallo-enzymes — transfer-eval
  only (D-003) and wrong mechanism (D-006 keeps them separate); **may not** be
  the benchmark target.

### Identity resolution (same discipline as Phase 1.2)

Each candidate is resolved to its **reviewed (Swiss-Prot) single-protein
ChEMBL target** (one UniProt accession, `target_type = SINGLE PROTEIN`, correct
organism and β-lactamase class), with the ChEMBL target ID, UniProt accession
and evidence recorded in the application report. An enzyme that cannot be
resolved to exactly one reviewed single-protein target is dropped from the pool
and the drop is logged (no substitution).

### Counting (reuse, do not copy)

Each resolved candidate is retrieved (**IC50**, the primary endpoint, D-006; no
pooling) and run through the **same** 12-stage audited count,
`scripts/03_feasibility_d005.py` (reused, not copied), with the confidence
filter applied via the assay join. The qualifying metric is the **unique usable
IC50 compound count**.

### Threshold and deterministic selection

- **Qualify:** unique usable IC50 compounds **≥ 300** (the `>= 300` band of the
  D-005 rule).
- **Select among qualifiers:** the **highest** unique usable IC50 count.
- **Tie-break:** the **lowest ChEMBL target ID**, compared by the integer after
  the `CHEMBL` prefix (e.g. `CHEMBL233` < `CHEMBL1234`).
- If **no** candidate qualifies (≥ 300), **none** is selected; the method
  benchmark is reported as not currently feasible on this pool, and the choice
  is escalated to the owner (no target below threshold is used, and the rule is
  not loosened without the owner).

The rule is implemented as code in `scripts/05_benchmark_select.py` and tested
offline (`scripts/test_benchmark_select.py`) on synthetic inputs, so the
selection is mechanical and leaves no post-hoc discretion ("I'll look and
decide" is not permitted).

### Scope guards

- D-015 stands: no quantum-advantage claim arises from the benchmark.
- D-003/D-006 stand: no pooling; NDM-1 stays separate; endpoints separate.
- The benchmark target's results are labelled a methods benchmark and never
  presented as KPC-2 activity.

---

## D-050 — PRE-REGISTERED low-data-regime protocol (subsampling the benchmark)
**Status: CONFIRMED (protocol pre-registered); item 2 ("10 repeats") SUPERSEDED
by D-055 (2026-12-15) — inconsistent with the corrected power analysis (D-054).
Body preserved unchanged (D-035); every other item stands.**
**Status (original): CONFIRMED (protocol pre-registered).** Fixed before any benchmark
model is trained. Phase 2+ implements it as written; deviations require a new
entry and owner notice.

The "limited training data" half of the hypothesis is tested **not** by using a
small dataset, but by **subsampling** the data-rich benchmark set (D-049) down
to controlled training sizes, so the data-scarcity axis is isolated from target
identity.

1. **Training sizes:** n = 25, 50, 100, 200, 400, and the largest size the
   benchmark's usable training pool allows (reported explicitly). Sizes above
   the available pool are skipped and logged, not faked.
2. **Repeats:** for each n, **10** independent training subsamples, drawn with
   **fixed, recorded seeds** (deterministic and reproducible).
3. **No leakage:** subsampling **respects the scaffold split** — training
   subsamples are drawn only from training-fold scaffolds, reusing the Phase 4
   splitter (`src/preprocess` `scaffold_split_indices`). No scaffold appears in
   both train and test.
4. **Fixed test set:** the test set is **held constant across all n and all
   repeats**; only the training size varies. The test set is defined once from
   the scaffold split and never resampled.
5. **Comparison:** against a **parameter-matched classical** network
   (D-038 matched-block control), counting **trainable parameters only**
   (D-042 caveat 7; the unused final-layer ω slots are masked per D-017). The
   hybrid and classical models are matched on trainable-parameter count at each
   configuration.
6. **Success criterion + statistic (pre-specified):** the primary comparison is
   per-parameter predictive performance in the low-data regime; the primary
   metric is the test-set score (regression: e.g. RMSE / R² on the fixed test
   set) as a function of n, hybrid vs. matched classical, paired by subsample
   seed. The primary statistic is the paired difference across the 10 seeds at
   each n, tested with a paired test; **multiple comparisons across the n grid
   are corrected** with Benjamini–Hochberg (α = 0.05), reporting BY as the
   dependence-robust sensitivity analysis, consistent with D-039 / the Phase 9A
   multiple-testing scope. The exact metric and test are frozen in the Phase
   5/6 implementation entry before the first training run.
7. **D-015 stands:** this is a performance-per-parameter / low-data behaviour
   comparison, **not** a quantum-advantage test, and a null result is a valid,
   reportable outcome.

No model is trained by this entry; it is the protocol Phase 5/6 must follow.

---

## D-049 APPLICATION (2026-12-15) — result: NO qualifier, escalated to owner

Added **after** the D-049 rule was committed (commit `fb05181`), so the rule
provably preceded the data. The rule was applied verbatim; the outcome is
recorded as-is and **not** engineered.

**Candidate resolution.** Six of the seven pre-registered enzymes resolved to a
reviewed (Swiss-Prot) single-protein ChEMBL target in the correct organism;
**CTX-M-15 was dropped** because its only native-organism ChEMBL target
(`CHEMBL1667694`, Q2PUH3) is TrEMBL (unreviewed) — no reviewed single-protein
CTX-M-15 target was found, and the rule forbids substitution. Full evidence
(ChEMBL target search + EBI Proteins API, ChEMBL_37) is in
`reports/d005_benchmark_targets_resolution.md`; raw retrievals and provenance
are under `data/raw/BENCH_*`.

**Audited IC50 counts** (`scripts/03_feasibility_d005.py`, reused):

| target | enzyme | unique usable IC50 | ≥ 300 |
|---|---|---:|:---:|
| `CHEMBL2026` | AmpC *E. coli* | 199 | no |
| `CHEMBL2065` | TEM-1 *E. coli* | 89 | no |
| `CHEMBL5031` | AmpC/PDC *P. aeruginosa* | 68 | no |
| `CHEMBL5094` | SHV-1 *K. pneumoniae* | 2 | no |
| `CHEMBL3885669` | OXA-23 *A. baumannii* | 2 | no |
| `CHEMBL1287604` | OXA-48 *K. pneumoniae* | 1 | no |

**Decision (`scripts/05_benchmark_select.py`, the tested rule):** 0 of 6
candidates reach the pre-registered `>= 300` threshold (highest: AmpC
*E. coli*, 199). Therefore **no benchmark target is selected**; per D-049 the
threshold is **not** loosened here and the choice is **escalated to the
owner** (`reports/d005_benchmark_selection.md`). Phase 2+ stays gated until the
owner rules.

**Context for the owner (not a decision taken here):** AmpC *E. coli* (199)
sits in the D-005 `150–299` reduced-capacity band. Options that would require
an owner decision (each a change to the pre-registered rule): proceed on AmpC
at reduced capacity with prominent caveats; lower the benchmark threshold to
the `150–299` band; broaden the candidate pool; or count a different endpoint.
None is taken unilaterally.

**Scope guards hold:** IC50 only, not pooled (D-006); KPC-2 and NDM-1 excluded;
this is a methods-benchmark feasibility result, not a KPC-2 result, and D-045
stands. No quantum-advantage claim (D-015).

---

## D-051 — PRE-REGISTERED expanded benchmark candidate pool (written before any count)
**Status: CONFIRMED (pool pre-registered).** The candidate pool in this entry is
fixed **before** any candidate's compound count is queried. It is applied
verbatim in a later, separate step (commit B); the outcome is accepted whatever
it is. This entry does **not** rewrite D-049; it **extends** the candidate pool
under the owner's escalation decision (D-035: supersede, do not edit history).
The D-049 rule, its application note, and D-045 all stand.

### Why (owner escalation decision)

D-049 applied to the original 7-enzyme pool yielded **0 qualifiers** (highest:
AmpC *E. coli*, 199 < 300). D-049 listed four owner-only options; the owner
chose a **two-step, pre-registered** path and **rejected endpoint pooling**:

1. **First, expand the candidate pool** with the threshold held fixed (this
   entry, D-051). Endpoint pooling (adding Ki / combined counting) is
   **rejected** — D-006 stands, **IC50 remains the only, primary endpoint**.
2. **Only if the expanded pool still yields 0 qualifiers**, re-derive the
   threshold from the D-050 protocol parameters (D-052), never from any
   observed candidate count.

This is a **methods benchmark** selection, **not** a KPC-2 result; D-045 (KPC-2
CLOSED — NEGATIVE) is untouched.

### What is unchanged from D-049

- **Threshold:** unique usable **IC50** compounds **≥ 300** (the `>= 300` D-005
  band). Not loosened here.
- **Endpoint:** **IC50** only, **not pooled** (D-006).
- **Selection:** highest unique usable IC50 count; **tie-break** the lowest
  ChEMBL target id (integer after `CHEMBL`).
- **No qualifier ⇒ none selected**, escalate (here: proceed to D-052 per the
  owner's step 2).
- **Identity discipline:** reviewed (Swiss-Prot) single-protein ChEMBL target,
  correct organism; unresolvable candidates dropped with no substitution.
- **Exclusions:** class B metallo-β-lactamases; KPC-2 (`CHEMBL6132`); NDM-1
  (`CHEMBL1667695`). Applied by the same tested rule, `scripts/05_benchmark_select.py`.

### What is expanded — the fixed pool definition

The pool is defined **mechanically** (not by hand-picking) and enumerated
before counting. Candidates are all ChEMBL **SINGLE PROTEIN** targets whose
`pref_name` matches the fixed filters {`lactamase`, `cephalosporinase`} on the
ChEMBL `/target` metadata endpoint (ChEMBL_37), kept iff **all** hold:

1. `target_type = SINGLE PROTEIN`;
2. exactly one UniProt accession (single-protein identity);
3. accession resolves in the EBI Proteins API;
4. reviewed = **Swiss-Prot**;
5. UniProt organism in domain **Bacteria** (a bacterial enzyme — excludes e.g.
   the mouse LACTB "β-lactamase-like" protein);
6. **serine** mechanism (class A/C/D); class B metallo excluded (D-006);
7. **not** a KPC-family carbapenemase (name contains "KPC") — the benchmark
   must be a **distinct** enzyme from the research target; this extends D-049's
   `CHEMBL6132`-only exclusion to the KPC family in any organism (circularity
   guard; e.g. drops the *K. oxytoca* KPC target `CHEMBL3562180`);
8. id ∉ {`CHEMBL6132`, `CHEMBL1667695`};
9. id ∉ the Phase 1.6 six (carried over with their existing counts);
10. accession not already used by a carried-over or kept candidate (dedup;
    lowest ChEMBL id kept — e.g. drops `CHEMBL2364670`, which reuses TEM-1's
    accession P62593 and carries the generic ChEMBL organism "Bacteria").

**Resolution outcome (ChEMBL_37; identity only, no counts):** 122 SINGLE
PROTEIN β-lactamase targets enumerated → **22 new candidates KEPT**, **6
carried over** (Phase 1.6), **94 dropped** (73 unreviewed/TrEMBL — the bulk are
CTX-M variants without a reviewed single-protein entry; 11 class B metallo; 5
stale/unresolvable accessions; 2 excluded ids KPC-2/NDM-1; 1 accession-dedup
duplicate; 1 non-bacterial LACTB; 1 KPC-family). Full evidence with provenance
(URLs, UTC timestamps, HTTP statuses, totals) is in
`reports/d051_pool_resolution.md` / `.json`.

The **22 new candidates** fixed here (to be counted in commit B):

| # | enzyme / name | ChEMBL target | UniProt | organism |
|---:|---|---|---|---|
| 1 | Beta-lactamase | `CHEMBL2725` | P05364 | *Enterobacter cloacae* |
| 2 | Beta-lactamase | `CHEMBL4114` | P00807 | *Staphylococcus aureus* |
| 3 | Imipenem-hydrolyzing beta-lactamase | `CHEMBL4314` | P52663 | *Enterobacter cloacae* |
| 4 | Beta-lactamase | `CHEMBL4782` | P80298 | *Proteus vulgaris* |
| 5 | Beta-lactamase OXA-1 | `CHEMBL4951` | P13661 | *Escherichia coli* |
| 6 | Beta-lactamase OXA-58 | `CHEMBL5153` | Q2TR58 | *Acinetobacter baumannii* |
| 7 | Beta-lactamase OXA-10 | `CHEMBL5482` | P14489 | *Pseudomonas aeruginosa* |
| 8 | Beta-lactamase | `CHEMBL5633` | P00808 | *Bacillus licheniformis* |
| 9 | Beta-lactamase | `CHEMBL5693` | P18539 | *Serratia marcescens* |
| 10 | Beta-lactamase 1 | `CHEMBL5732` | P00809 | *Bacillus cereus* |
| 11 | Beta-lactamase | `CHEMBL5744` | P30897 | *Proteus mirabilis* |
| 12 | Beta-lactamase | `CHEMBL5764` | P94958 | *Morganella morganii* |
| 13 | Beta-lactamase | `CHEMBL5895` | O69773 | *Providencia stuartii* |
| 14 | Beta-lactamase SHV-1 | `CHEMBL5956` | P0AD63 | *Escherichia coli* |
| 15 | Beta-lactamase SHV-5 | `CHEMBL1075174` | P0A3M1 | *Klebsiella pneumoniae* |
| 16 | Beta-lactamase | `CHEMBL1255130` | P05193 | *Citrobacter freundii* |
| 17 | Beta-lactamase OXA-7 | `CHEMBL1255135` | P35695 | *Escherichia coli* |
| 18 | Beta-lactamase Toho-1 | `CHEMBL1697675` | Q47066 | *Escherichia coli* |
| 19 | Beta-lactamase OXA-2 | `CHEMBL1744485` | P0A1V9 | *Escherichia coli* |
| 20 | Beta-lactamase OXA-9 | `CHEMBL1744486` | P0A3M4 | *Klebsiella aerogenes* |
| 21 | Beta-lactamase PSE-4 | `CHEMBL1744489` | P16897 | *Pseudomonas aeruginosa* |
| 22 | Beta-lactamase BRO-1 | `CHEMBL1744491` | Q59514 | *Moraxella catarrhalis* |

**Carried over from Phase 1.6 (not re-queried):** `CHEMBL2026` (AmpC *E. coli*,
199), `CHEMBL2065` (TEM-1, 89), `CHEMBL5031` (AmpC/PDC, 68), `CHEMBL5094`
(SHV-1, 2), `CHEMBL3885669` (OXA-23, 2), `CHEMBL1287604` (OXA-48, 1).

**Total selection pool = 22 new + 6 carried = 28 targets.**

### Counting and selection (reuse, do not copy)

Each of the 22 new candidates is retrieved (**IC50**) and run through the
**same** 12-stage audited count, `scripts/03_feasibility_d005.py` (reused), with
the confidence filter via the assay join. The full 28-target pool is then
passed through the tested rule `scripts/05_benchmark_select.py` (reused). The
result is recorded in a separate application note added **after** this pool was
committed, so the pool provably preceded the counts.

### Scope guards

- D-015 stands: no quantum-advantage claim arises from the benchmark.
- D-003/D-006 stand: no pooling; IC50 only; NDM-1 and all class B separate;
  KPC-2 is never a benchmark of itself.
- The benchmark target's results are a methods benchmark, never KPC-2 activity;
  D-045 is unaffected.

---

## D-051 APPLICATION (2026-12-15) — result: still 0 qualifiers, proceed to D-052

Added **after** the D-051 pool was committed and pushed (commit `b228a73`), so
the pool provably preceded the data. The pool was applied verbatim; the outcome
is recorded as-is and **not** engineered.

**Counts** (`scripts/03_feasibility_d005.py` reused; IC50; 12-stage audit; raw
+ provenance under `data/raw/.../BENCH_*`; full table in
`reports/d051_benchmark_counts.md`). Best of the 22 **new** candidates:

| target | enzyme / organism | raw IC50 | unique usable | ≥ 300 |
|---|---|---:|---:|:---:|
| `CHEMBL2725` | AmpC, *Enterobacter cloacae* | 315 | 123 | no |
| `CHEMBL4114` | β-lactamase, *S. aureus* | 148 | 46 | no |
| `CHEMBL5956` | SHV-1, *E. coli* record | 68 | 42 | no |
| `CHEMBL4314` | IMI-1, *E. cloacae* | 15 | 13 | no |

**Decision (`scripts/05_benchmark_select.py`, the tested rule):** **0 of 28**
candidates (22 new + 6 carried over) reach the pre-registered `>= 300`
threshold. The overall maximum is unchanged — AmpC *E. coli* (`CHEMBL2026`,
199); the best new candidate is *Enterobacter cloacae* AmpC (`CHEMBL2725`,
123). Per D-051/D-049 the threshold is **not** loosened and no sub-threshold
target is selected (`reports/d005_benchmark_selection.md`).

**Consequence:** the owner's pre-registered **step 2** now applies — the
threshold is re-derived from the **D-050 protocol parameters** (D-052), never
from any observed count. Phase 2+ stays gated until D-052 resolves.

**Scope guards hold:** IC50 only, not pooled (D-006); KPC-2 and NDM-1 excluded;
methods-benchmark feasibility result, not a KPC-2 result, D-045 stands; no
quantum-advantage claim (D-015).

---

## D-052 — DESIGN-DERIVED benchmark threshold (owner step 2; result: STOP)
**Status: SUPERSEDED by D-054 (2026-12-15) — a methodological bug in the
arithmetic (see D-054); the body below is preserved unchanged (D-035). The STOP
outcome is unchanged (the corrected threshold is higher, not lower).**
**Status (original): CONFIRMED (threshold derived; artifact `reports/d005_design_threshold.json`).**
Triggered because D-051's expanded pool still yielded 0 qualifiers at the
unchanged ≥ 300 threshold. Per the owner's pre-registered step 2, the benchmark
feasibility threshold is **re-derived from the D-050 protocol parameters**,
never from any observed candidate count.

### Contamination disclosure (explicit, not hidden)

**199 (the best observed count, AmpC *E. coli*) was already known at this
point.** The derivation was therefore deliberately confined to the D-050
protocol parameters plus conventional, pre-specified statistics, and the
computation is isolated in `scripts/06_design_threshold.py`, which is **blind
to every real count** — a regression test (`scripts/test_design_threshold.py`,
53/53) asserts the source contains no real count or target id. The comparison
against 199 happens only in the report/decision, outside the derivation. This
records the contamination risk rather than concealing it.

### Derivation (protocol-only)

A benchmark's usable pool is scaffold-split into a held-out **test set** plus a
**training pool** that the D-050 subsamples are drawn from, so
`threshold = training pool + test set`.

Fixed by D-050: grid (25, 50, 100, 200, 400); 10 repeats/point; BH α = 0.05.
Pre-specified a priori (conventional; fixed before computing, not tuned):
power 0.80 (Cohen); MDES **dz = 0.5** (Cohen "medium", the default with no
prior effect); **k_min = 3** curve points (fewest for a trend + non-degenerate
BH) → sizes {25, 50, 100}; **ρ = 0.5** max per-repeat subsample fraction (each
of the 10 repeats is a random half of the training pool; ρ = 1 makes every
repeat identical and the paired test degenerate).

- minimum **test set** n_test = ⌈((z₁₋α/2k + z_power)/dz)²⌉ = **42**
  (sizing α = BH bound α/k = 0.05/3);
- largest required curve point = 100; minimum **training pool** = ⌈100/ρ⌉ = **200**;
- **threshold = 200 + 42 = 242** unique usable compounds.

Sensitivity (disclosure only, not used to choose): dz {0.3→317, 0.4→266,
0.5→242, 0.8→217}; ρ {0.25→442, 0.5→242, 0.75→176}; k_min {3→242, 4→445,
5→847}. Every defensible setting is well above the best observed count; only
the degenerate ρ = 1 would fall to 142.

### Decision (STOP)

The derived threshold **242 > 199** (best available, AmpC *E. coli*). Per the
owner's instruction, when the design-derived threshold **exceeds** the best
candidate, the candidate is **not** used and the parameters are **not** adjusted
to rescue the number. Therefore **no benchmark target is selected**; even a
minimum-viable D-050 run (3 curve points, medium effect, 10 genuinely-varying
repeats) needs ~242 usable compounds, which no serine β-lactamase in ChEMBL_37
currently provides for IC50. **Phase 2+ stays gated and the decision is
escalated to the owner.** Full report: `reports/d052_threshold_derivation.md`.

### Scope guards
IC50 only, not pooled (D-006); methods benchmark, not KPC-2 (D-045 stands);
no quantum-advantage claim (D-015).

---

## D-053 — Claim-scope constraint for any reduced-data benchmark (pre-registered)
**Status: CONFIRMED (constraint pre-registered).** D-052 was applied and its
result is STOP (242 > 199), so **no benchmark is run and no claim is made now**.
This entry pre-registers the limits that **bind automatically** if the owner
later elects to proceed on a sub-threshold target against D-052. It is written
now so those limits cannot be relaxed after seeing results.

1. **Comparative claims only.** On such a dataset, only a **paired
   hybrid-vs-classical** (parameter-matched, D-038/D-050 §5) comparison may be
   claimed. **No absolute performance claim** (e.g. "model X achieves RMSE Y")
   may be made or reported — the data is too small to support one.
2. **Pre-declared truncation.** If the usable pool cannot supply a curve point,
   that point is **skipped and logged**, never fabricated (D-050 §1). Any
   learning curve that must stop at n = 200 or 400 for want of data has its
   truncation stated **in advance** in the Phase 5/6 entry.
3. **Uncertainty always reported.** Every benchmark report states the **test-set
   size** and the **width of the confidence/credible interval** on the paired
   difference, at every curve point, so no comparison is read as more certain
   than the data allows. (With only 10 seeds the paired test resolves only
   large effects; that limitation is reported, not hidden.)
4. **D-015 stands.** This is a per-parameter / low-data behaviour comparison,
   **not** a quantum-advantage test; a **null result is a valid, reportable
   outcome**.

No model is trained by this entry; it is the claim contract any future reduced
benchmark must obey.

---

## D-054 — CORRECTED design-derived threshold (supersedes D-052; result still STOP)
**Status: CONFIRMED (threshold re-derived; artifacts `scripts/06_design_threshold.py`
corrected, tested 70/70; `reports/d054_design_threshold_corrected.json`,
`reports/d054_threshold_derivation.md`).** Supersedes D-052 (preserved as
written, D-035). Fixing the bug did **not** change the outcome: the corrected
threshold is **higher**, so the STOP stands.

### The bug (self-verified by reading the code)

In the D-052 version of `scripts/06_design_threshold.py`:
- `n_test = paired_sample_size(mdes_dz, alpha_eff, power)` — that function's own
  docstring is *"Minimum number of **pairs** for a two-sided paired test"*, so
  its result (42) is a count of **paired observations / repeats**, a compute
  cost. It was assigned to the **test-set compound count** `n_test` and summed
  into `threshold = n_pool + n_test`. Repeats and compounds were conflated.
- `n_repeats` was accepted, validated and echoed, but **never used** in any
  formula; D-050's actual pairing unit never entered the power calculation.

### Corrected derivation — three separate quantities

Pre-specified statistics **unchanged** from D-052 (power 0.80, dz 0.5, k_min 3
→ curve {25,50,100}, ρ 0.5, BH α 0.05). Only the arithmetic is corrected.

- **(a) Required repeats R = 42** — the paired-power formula result; a
  **compute** cost (number of D-050 repeats), **not** part of the threshold.
- **(b) Minimum test set n_test = 97** — newly pre-specified **precision**
  criterion (NOT the paired-pair formula): a 95% CI on a [0,1]-normalized test
  metric must have half-width ≤ 0.10, worst-case per-compound variance 0.25
  (Bernoulli, distribution-free) → `ceil(z²·0.25/0.10²)` = 97. *Why:* a held-out
  set is standardly sized by a target CI half-width on its metric; a metric
  known only to ±0.10 cannot carry per-curve-point comparisons. Margin and
  confidence fixed a priori, with no reference to any real count.

  > **Annotation (D-058, 2026-12-16) — criterion label corrected, value kept.**
  > The n_test = 97 derivation uses a [0,1] range and worst-case variance 0.25,
  > i.e. a **proportion/Bernoulli** construct. D-050's actual metric is
  > **regression** (RMSE / R²): R² can be negative and its sampling variance is
  > not p(1−p). So n_test = 97 is **not derived** for RMSE/R²; it is adopted as
  > a deliberately **conservative convention**. It is conservative for the
  > D-053 paired comparison because the two arms share the same held-out
  > molecules, so the *difference* in metric is estimated more precisely than
  > either absolute score — the convention over-provisions rather than
  > under-provisions test data. The value 297 is unchanged; only the
  > justification is relabelled (D-035: supersede/annotate, do not rewrite).
- **(c) Minimum training pool n_pool = 200** — `ceil(n_max/ρ)` = ceil(100/0.5),
  unchanged.

**Threshold = n_pool + n_test = 200 + 97 = 297** unique usable compounds;
**R = 42 reported separately, excluded from the threshold.**

### Contamination guard (kept and extended)

The corrected script is still **blind to every real count**; the regression
test asserts the source contains no real count or target id, and now also
asserts the threshold is **independent of dz** (the old bug made it move with
the effect size) and that `n_repeats` affects the output.

### Decision (STOP, unchanged)

Corrected **297 > 199**, and the training pool **alone (200) > 199**, so the
STOP does **not** depend on the test-set criterion. The bug fix is not a licence
to change the result: no β-lactamase target is selected; the benchmark is
pursued elsewhere (D-056). ρ is kept at the pre-registered 0.5 and **not** bent
to 0.75. D-045 (KPC-2) and D-051 (28-target pool) negatives stand.

### Scope guards
IC50 only, not pooled (D-006); methods benchmark, not KPC-2 (D-045); no
quantum-advantage claim (D-015).

### Application to the 28-target pool (artifacts `reports/d054_threshold_application.{json,md}`)
The corrected threshold (297) was applied to the D-051 28-target expanded serine
β-lactamase pool using the **unmodified** pre-registered selection mechanism
(`scripts/05_benchmark_select.py`, `--no-reports` so the historical D-049
artifact is untouched). Result: **0/28 qualify**; the maximum is `CHEMBL2026`
(AmpC *E. coli*) at **199** unique usable IC50 compounds — below the training
pool alone (200). **STOP confirmed.** No sub-threshold target substituted.

---

## D-055 — D-050 repeat-count corrected (supersedes D-050 item 2)
**Status: CONFIRMED; R=42 → R=45 by D-066 (2026-12-16).** The R=42 figure
below is kept verbatim (D-035); its operative value is now **R=45**, revised by
D-066 (this entry's own escape clause anticipated it: "re-derive and log a new R
… with design justification and no reference to any observed count"). The
derivation of 42 assumed a paired-*t* power formula; the primary test is the
Wilcoxon signed-rank test (asymptotic relative efficiency ~0.955 under
normality), so R was scaled by 1/0.955 (42/0.955 = 43.98 → 45) to carry the
power the t-derivation targeted. No results were seen. See D-066.

**Status: CONFIRMED.** Supersedes **only item 2** of D-050 ("10 repeats"), which
is inconsistent with the corrected power analysis (D-054). D-050's body is
preserved (D-035); all other items stand.

- **Required repeats = R = 42** (from D-054(a): paired power for dz = 0.5 at the
  BH-bounded α/k with power 0.80). The D-050 subsampling must use **42**
  repeats, not 10, per curve point.
- **With only 10 repeats**, the smallest detectable paired effect is
  **dz ≈ 1.02** — a *large* effect only. A hybrid-vs-classical difference
  smaller than ~1 pooled SD would be missed regardless of the target.
- This is a **dataset-independent design flaw**: it holds for whatever benchmark
  target is eventually chosen (D-056), and is recorded here rather than worked
  around. Phase 5/6 must adopt R = 42 (or re-derive and log a new R if a
  pre-specified parameter is ever changed, with design justification and no
  reference to any observed count).
- D-015 stands: this is a power/design correction, not a quantum-advantage claim.

---

## D-056 — benchmark scope: mechanism-neutral primary benchmark (PRE-REGISTRATION)
**Status: PRE-REGISTERED (count-blind). Artifacts `reports/d056_benchmark_scope_prereg.{json,md}`.**
Owner's decision: the benchmark need **not** be a β-lactamase. The hypothesis is
about the **method** (hybrid-QML low-data learning behaviour, D-050), so the
primary benchmark is an established single-protein **IC50** QSAR/ML benchmark
large enough for the full D-050 curve (25…400) plus the corrected repeat count
(R = 42, D-055). This entry fixes the candidate set and the selection rule
**before any compound count is queried**; it is pushed **before** the
application commit.

### Primary benchmark — selection rule (fixed a priori)
- **Candidate set (fixed below).** Inclusion: human, **reviewed (Swiss-Prot)
  SINGLE PROTEIN**, recognized small-molecule IC50 QSAR/ML benchmark.
- **Endpoint:** IC50 only, not pooled (D-006).
- **Qualify:** unique usable IC50 compounds **≥ 297** (D-054 corrected threshold).
- **Select:** highest unique usable IC50 count among qualifiers; **tie-break**
  lowest ChEMBL target id (integer after `CHEMBL`).
- **No substitution / no loosening:** if none qualifies, **STOP** and report.
- **Blindness:** counts are queried only in the D-056 *application* commit,
  which is pushed **after** this pre-registration.

### Candidate set (identity confirmed count-blind, ChEMBL_37, all HTTP 200)
Resolved via ChEMBL target detail + EBI Proteins API; **no** activity/assay/
compound/count request was made.

| ChEMBL | protein | UniProt | recognized as |
|---|---|---|---|
| `CHEMBL4822` | Beta-secretase 1 (BACE1) | P56817 | MoleculeNet "BACE" benchmark (Wu et al. 2018) |
| `CHEMBL230` | Prostaglandin G/H synthase 2 (COX-2) | P35354 | classic QSAR benchmark enzyme |
| `CHEMBL202` | Dihydrofolate reductase (DHFR) | P00374 | classic QSAR benchmark enzyme |
| `CHEMBL220` | Acetylcholinesterase (AChE) | P22303 | classic QSAR benchmark enzyme |

All four verified: `SINGLE PROTEIN`, *Homo sapiens*, single component, reviewed
Swiss-Prot.

**A-priori exclusions (recorded, not count-driven):** hERG (KCNH2, CHEMBL240) —
ion-channel anti-target, patch-clamp blockade IC50 is assay-semantically distinct
from ligand-binding potency; Carbonic anhydrase II (CHEMBL205) — canonical
inhibition benchmark is a Ki dataset, endpoint-incoherent under D-006. Both
excluded on assay/endpoint grounds before any count.

### Secondary / domain replication
**AmpC *E. coli* (CHEMBL2026), 199 unique usable IC50 compounds** — **exploratory,
low-power only**; it is **not** the primary test. D-053 applies: any result on it
is hypothesis-generating, not confirmatory.

### Preserved negatives (not erased)
KPC-2 insufficiency (D-045) and the 28-target serine β-lactamase pool result
(0/28 ≥ threshold; D-051, D-054 application) **stand and remain reportable**.

### Standing decisions
D-003 (no pooling), D-006 (IC50 only, not pooled) and D-015 (no quantum-advantage
claim) remain in force for the benchmark exactly as for KPC-2.

### Application (artifacts `reports/d056_benchmark_selection.{json,md}`, `reports/d056_feasibility_*.json`)
Counts queried **after** the pre-registration commit was pushed. IC50 activities
and assays for all four candidates were retrieved (committed raw under
`data/raw/`, with provenance sidecars), and each was passed through the
**unmodified** 12-stage feasibility audit (`scripts/03_feasibility_d005.py`);
the **unmodified** selection mechanism (`scripts/05_benchmark_select.py`) was
then applied at the corrected threshold (297).

| rank | ChEMBL | protein | unique usable IC50 compounds | qualifies (≥ 297) |
|---:|---|---|---:|:---:|
| 1 | `CHEMBL4822` | BACE1 | 8066 | yes |
| 2 | `CHEMBL220` | AChE | 5712 | yes |
| 3 | `CHEMBL230` | COX-2 (PTGS2) | 4359 | yes |
| 4 | `CHEMBL202` | DHFR | 933 | yes |

**Selected primary benchmark: `CHEMBL4822` (human BACE-1), 8066 unique usable
IC50 compounds** — the deterministic highest-count choice (no tie-break, no
substitution; all four qualified). At 8066 it comfortably supports the full
D-050 learning curve (25…400) with the corrected R = 42 repeats (D-055). This is
a **methods** benchmark; it is **not** a KPC-2 result (D-045 unchanged) and
carries no quantum-advantage claim (D-015). The AmpC *E. coli* secondary
replication (199, low-power, D-053) and the KPC-2/28-pool negatives
(D-045/D-051) stand.

---

## D-057 — repository size guard (committed-raw policy unchanged)
**Status: POLICY (procedural guard).** The committed-raw reproducibility policy
(`.gitignore`: raw ChEMBL retrievals + provenance sidecars are committed) is
**unchanged**. History is **not** rewritten — SCIENTIFIC_DECISIONS.md cites
commit hashes as provenance, and a rewrite would void every such citation; and
the clone cost is the *packed* size, which is small because ChEMBL JSON packs
~12×.

**Measured sizes (2026-12-16, this session).**
- `data/raw` working tree: **71 MB**.
- `.git`: **6.3 MB** after `git gc` (12 MB loose before packing).
- `git count-objects -vH` size-pack: **5.81 MiB** (740 objects).
- Largest committed file: `BENCH_BACE1_IC50__…json` **28.5 MB**.
- Consistent in order of magnitude with the owner's earlier measurement
  (71 MB tree / 8.5 MB .git / 3.42 MiB pack); the pack figure varies with gc
  aggressiveness.

**Guard (followed before every commit that adds files).**
1. **Per-file:** if any staged file exceeds **50 MB**, do **not** commit — STOP
   and ask the owner. (50 MB is GitHub's own warning threshold; 100 MB is a hard
   reject.)
2. **Packed repo:** if the packed repository would exceed **100 MiB**, do
   **not** commit — STOP and ask. Operationally: current size-pack plus a
   conservative 1/10 of the total bytes of raw files being added (ChEMBL JSON
   packs ≥ 10×); if that estimate exceeds 100 MiB, stop.

**Justification of 100 MiB.** A full clone transfers the pack; 100 MiB keeps
`git clone` fast and stays far under GitHub's ~1 GB recommended repo size, while
leaving ~17× headroom over the current 5.81 MiB for future benchmark
retrievals. The guard never loosens the policy or rewrites history; it only
forces an owner decision before the repo grows large.

---

## D-058 — benchmark characterization metrics (PRE-REGISTRATION)
**Status: PRE-REGISTERED. Machine-readable rules: `reports/d058_characterization_prereg.json`.**
Phase 2 may not begin until BACE-1 (`CHEMBL4822`, 8066 usable IC50) is
characterized. This entry fixes **which** metrics are measured and **what is
done for each outcome** — **before any metric value is observed**. "Measure and
see" is disallowed; every metric carries an a-priori decision rule with a
conventional, justified threshold. All metrics are computed from the
already-committed BACE-1 raw files (no new retrieval; `document_year`,
`assay_chembl_id`, `assay_description`, `standard_relation`, `canonical_smiles`
are all present in the raw activity records).

**(a) Scaffold diversity** (Bemis–Murcko): unique scaffolds, largest-family
share, top-10 cumulative share, singleton fraction. **R1:** largest-family
share > 0.20 **or** top-10 cumulative > 0.50 ⇒ D-050 subsampling must be
**scaffold-balanced** (recorded); else random within the scaffold split is
acceptable. **R2:** singleton fraction > 0.50 ⇒ record HIGH diversity (reporting
only).

**(b) Assay heterogeneity:** assays-per-compound, compounds-per-assay,
cross-assay |ΔpIC50| for compounds in ≥ 2 assays, coarse assay-type grouping.
**R3 (ties to D-060):** median cross-assay |ΔpIC50| > 1.0 log unit ⇒
assay-type **stratified sensitivity** analysis required; else pooled target kept
with heterogeneity as a **documented limitation**.

**(c) Label noise:** replicate-spread distribution of the 3338 multi-measurement
compounds; spread magnitudes of the 583 flagged compounds; how far the
aggregated median can sit from the farthest replicate. **R4 (ties to D-059):**
median flagged spread > 2.0 log units (> 100×) ⇒ flagged compounds **excluded
from primary** (sensitivity-only); else **kept** under D-009 median aggregation,
with a sensitivity analysis excluding them run regardless.

**(d) pIC50 distribution:** min/max/mean/median/std/skewness; censored fraction
(`standard_relation` ≠ `=`); activity cliffs (ECFP4 r2 2048-bit Tanimoto ≥ 0.90
and |ΔpIC50| ≥ 2.0). **R5:** censored fraction > 0.10 ⇒ handle censoring
explicitly & report. **R6:** any activity-cliff pairs ⇒ record the RMSE/R²
cliff caveat. **R7:** |skew| > 1.0 ⇒ record asymmetry.

**(e) Time distribution:** records/compounds per `document_year`, year span,
max single-year share, fraction in the last 5 years. **R8:** max single-year
share > 0.30 ⇒ record that a temporal-split sensitivity analysis is warranted
(possible series effect); the primary split stays scaffold-based (D-050).

**Stop conditions.** If any metric needs a new retrieval → STOP and report. If
an output would violate the D-057 size guard → STOP and ask. The application
commit reads this JSON and applies every rule mechanically, accepting the
outcome whatever it is.

---

## D-059 — label-noise policy for flagged compounds (supersedes D-009 handling; PRE-REGISTRATION)
**Status: PRE-REGISTERED.** Supersedes **only the downstream handling** of
D-009-flagged compounds (the > 1.0-log-spread flag); D-009's audit behaviour and
the frozen `03_feasibility_d005.py` are **unchanged** (D-035: annotate/supersede,
do not rewrite). This governs how the 583 flagged compounds enter Phase-2
modelling, decided **before** seeing their spread magnitudes.

- **Primary analysis:** **keep** the 583 flagged compounds with D-009 median
  aggregation. *Rationale (count-blind):* the median is robust to a single
  discordant replicate, and dropping flagged compounds would bias the set toward
  "well-behaved" chemistry and shrink it **non-randomly**, confounding the very
  low-data learning-curve question under study.
- **Sensitivity analysis (always run):** repeat the headline D-053 paired
  comparison with the 583 flagged compounds **excluded**; if the conclusion
  changes materially, report it as a robustness caveat.
- **Conditional escalation (D-058 R4):** if the median flagged spread exceeds
  **2.0 log units** (a > 100× activity contradiction a median cannot represent),
  the flagged compounds are moved to **sensitivity-only** and excluded from the
  primary set as well.
- **Weighting is not adopted** — it introduces a tunable knob that invites
  post-hoc choices; primary/sensitivity separation is cleaner and pre-committed.

---

## D-060 — assay-heterogeneity policy for the pooled BACE-1 target (PRE-REGISTRATION)
**Status: PRE-REGISTERED.** Collapsing 1226 BACE-1 assays into one pIC50
regression target assumes the measurements are **commensurable** (comparable
format/readout up to noise). This is an **within-target** heterogeneity question
for a single protein (`CHEMBL4822`); it is **not** endpoint pooling (D-006) nor
target pooling (D-003), both of which remain forbidden. A first control is
already applied in the audit: the confidence filter (`min_confidence = 8`) drops
low-confidence assays.

- **Default stance:** keep the pooled single-target regression and record
  assay heterogeneity as a **documented limitation**; BACE-1 IC50 are expected
  to be predominantly biochemical enzyme-inhibition assays (to be checked by the
  D-058(b) coarse-grouping metric).
- **Conditional (D-058 R3):** if the median cross-assay |ΔpIC50| for compounds
  measured in ≥ 2 assays exceeds **1.0 log unit** (the D-009 within-replicate
  bound — i.e. assay identity, not noise, moves the label), then adopt
  **coarse assay-type stratification** and run a **sensitivity analysis
  restricted to the single dominant coherent assay group**.
- **Research-log open question closed/narrowed.** The prior open question — "are
  the measurements from comparable assay series?" — is resolved into this
  metric-driven policy: it is answered by the D-058(b) cross-assay disagreement
  metric and R3, rather than left open.

---

## D-061 — mandatory cross-assay-disagreement sensitivity analysis (extends D-060; PRE-REGISTRATION)
**Status: PRE-REGISTERED.** D-060's primary rule keyed on the **median**
cross-assay |ΔpIC50| (0.198 log) and therefore could not see the tail: of the
3214 compounds measured in ≥ 2 assays, **16.1% (~517)** disagree by **more than
1 log unit** across assays. D-060's primary rule is **not** changed retroactively
(D-035). Instead this entry pre-registers a **mandatory** sensitivity analysis.

- **Sensitivity analysis (always run alongside the primary):** repeat **every**
  primary analysis (the full D-064 paired comparison across the n-grid) with the
  compounds whose cross-assay |ΔpIC50| > 1.0 log **excluded**.
- **Reporting:** reported **both** jointly with and **separately from** the
  D-059 exclude-flagged sensitivity, so the two confounds (within-compound
  replicate noise vs between-assay disagreement) are not conflated.
- **Dataset support:** the Phase-2 dataset marks these compounds in a dedicated
  boolean column (`cross_assay_disagree_gt1log`) so the sensitivity set is
  reproducible without recomputation.

**Lesson (recorded for future pre-registrations).** A decision rule bound to the
**median** (or any central statistic) of a distribution is structurally blind to
harm concentrated in the **tail**. Future pre-registrations must bind to **both**
a central and a tail statistic (e.g. median AND the fraction beyond a bound, or a
high quantile), so a heavy tail cannot pass a median-only gate unnoticed.

---

## D-062 — secondary (loose) activity-cliff definition (strengthens/weakens D-058 R6; PRE-REGISTRATION)
**Status: PRE-REGISTERED.** D-058's primary cliff definition (ECFP4 Tanimoto
≥ 0.90 AND |ΔpIC50| ≥ 2.0) is **strict**; its 128 pairs / 214 compounds (2.7%)
are therefore a **lower bound** on cliff prevalence. The primary definition is
**not** changed (D-035). This entry pre-registers a **secondary, looser**
definition used only to **strengthen or weaken the `record_caveat` branch**, not
to change the primary count.

- **Secondary definition:** ECFP4 (radius 2, 2048-bit) Tanimoto **≥ 0.80** AND
  |ΔpIC50| **≥ 1.0**.
- **Rationale (fixed a priori):** the activity-cliff / SALI literature commonly
  places the structural-similarity cut for a cliff pair in the **0.8–0.9**
  Tanimoto range and the potency gap at **≥ 1 log** (a 10-fold change); the
  strict (0.90, 2.0) pair is the conservative end, the loose (0.80, 1.0) pair is
  the permissive end. The two bracket the plausible range.
- **Use:** if the loose count is also small, the `record_caveat` is **weakened**
  (cliffs are rare under either definition); if it is large, the caveat is
  **strengthened** (the strict count understated cliff prevalence). Either way
  the **primary** cliff metric and R6 branch are unchanged.
- Computed by a dedicated script (D-058's `scripts/07_characterize_benchmark.py`
  is frozen and is **not** modified); result in
  `reports/d062_activity_cliffs_secondary.{md,json}`.

---

## D-063 — pin matplotlib in requirements.txt (reproducibility)
**Status: CONFIRMED (config).** matplotlib was installed manually (3.11.2) for
the D-058 figures but left unpinned. `requirements.txt` `matplotlib>=3.8` is
tightened to **`matplotlib>=3.8,<4`**, matching the project's bounded pin style
(e.g. `pandas>=2.1,<3`), so figure generation is reproducible and a future
matplotlib 4.x cannot silently change rendering. No code change.

---

## D-064 — FROZEN metric, statistic, success criterion, and fixed test set (D-050 item 6)
**Status: FROZEN** — fixed **before any model is trained or any baseline is
run** (D-050 item 6 requires this before the first training run). Machine-readable
copy: `reports/d064_metric_freeze.json`. **Immutable:** any change needs a new
decision entry **and** explicit owner approval. No training code may be written
until this entry is committed and pushed.

- **Primary metric:** **RMSE on the pIC50 scale**, on the fixed test set (lower
  is better). RMSE is in interpretable log units and its paired difference
  between two models on the same fixed test set is the directly comparative
  quantity (D-053). **R² and MAE** are reported as secondary descriptive
  statistics. (The D-054 `n_test = 97` figure was a proportion construct, **not**
  the metric — see the D-054 annotation.)
- **Comparison unit:** at each training size *n*, the hybrid and a
  **parameter-matched classical** control (D-038 / D-050 item 5; trainable
  parameters only, D-042 caveat 7) are trained on the **same seeded subsample**
  and evaluated on the **same fixed test set**. Paired difference
  **diff_i = RMSE_classical_i − RMSE_hybrid_i**; **diff_i > 0 ⇒ hybrid better**.
- **Repeats:** **R = 42** (D-055, supersedes D-050 item 2), deterministic seeds
  `BASE_SEED (20260116) + 1000·k + r` for curve-point index *k*, repeat *r*;
  seeds recorded, never chosen after seeing results.
- **n-grid:** 25, 50, 100, 200, 400, **max** (= training-pool size, reported);
  an *n* above the pool is skipped and logged, never faked (D-050 item 1).
- **Primary statistic:** **Wilcoxon signed-rank test, two-sided** (H₀: median of
  the 42 paired differences at *n* is 0). Distribution-free and robust; the
  **paired t-test** is a normality **sensitivity**. Multiple comparisons across
  the n-grid corrected with **Benjamini–Hochberg (α = 0.05)**; **Benjamini–
  Yekutieli** reported as the dependence-robust sensitivity.
- **Effect size:** **Cohen's dz = mean(diff)/sd(diff) with 95% CI**, plus the
  median paired difference with a 95% bootstrap CI, reported at **every** *n*
  regardless of significance.
- **Success criterion (frozen):**
  - **SUPPORTS** — at ≥ 1 *n*, BH-corrected q < 0.05 **and** median diff > 0
    **and** dz 95% CI entirely > 0 (hybrid lower RMSE). Comparative claim only
    (D-053); never absolute performance or quantum advantage (D-015).
  - **FAVORS CLASSICAL** — at ≥ 1 *n*, BH-corrected q < 0.05 **and** median
    diff < 0 **and** dz 95% CI entirely < 0.
  - **INCONCLUSIVE / NULL** — no *n* reaches BH-corrected q < 0.05. A valid,
    reportable null (D-015); **not** evidence of equivalence.
  - **MIXED** — opposite-direction significant *n* points are reported per-*n*
    with their effect sizes; no single global claim.
- **Fixed test set:** a **5-fold** Bemis–Murcko scaffold split
  (`src/preprocess.scaffold_split_indices`, deterministic, scaffold-disjoint);
  **fold 0 is the test set**, folds 1–4 the training pool. Held constant across
  **all** *n* and **all** 42 repeats (D-050 item 4); subsamples drawn only from
  the training folds (D-050 item 3). The splitter's `seed` has no effect
  (in-source); reproducibility is from the fixed scaffold set + n_folds +
  test_fold_index. Phase 4 materializes the explicit frozen test-set ID list with
  a SHA-256 (this entry fixes the **definition**, Phase 4 fixes the **members**).
- **Sensitivities bound to this freeze:** D-059 (exclude the 583 flagged) and
  D-061 (exclude cross-assay-disagreement > 1 log) re-runs accompany every
  primary result.
- **Not now:** no model trained; the parameter-matched encoder is unresolved
  (**D-037 OPEN**) and chosen later from the Phase-3 descriptor count.

---

## D-065 — D-064 estimand clarification + mandatory test-set-bootstrap sensitivity
**Status: FROZEN annotation on D-064 (2026-12-16).** Adds to D-064 without
altering its primary metric, primary test, or success criterion
(`reports/d064_metric_freeze.json` → `annotations.D-065_estimand`).

- **Estimand (made explicit).** D-064's null hypothesis is on the median of the
  paired differences, which vary **only** with the training subsample; the
  **fixed test set contributes no variance** to the primary statistic.
  Therefore the primary inference **generalizes over training subsamples and is
  CONDITIONAL on this one fixed test set** — it does **not** generalize to new
  molecules. A significant result is a statement about this scaffold-held-out
  test set, not about the population of BACE-1 chemotypes.
- **Reporting rule.** Every report states this conditionality. No unconditional
  "the hybrid is better" phrasing; claims are "on this fixed test set, per
  trainable parameter, in the low-data regime" (consistent with **D-053**).
- **Mandatory added sensitivity (test-set bootstrap).** At each *n*, in addition
  to the R repeats over training subsamples, resample the **test-set compounds**
  with replacement and recompute the paired RMSE-difference summary with the
  trained models held fixed. **B_test = 1000** replicates, fixed a priori;
  seed `TEST_BOOT_BASE_SEED = 20260117 + 1000*k + b`. Report a 95% percentile
  interval of the per-*n* median paired difference under test-set resampling
  **alongside** the primary result. This is an **addition**; it does not replace
  the primary Wilcoxon-over-training-repeats test, and the success criterion is
  unchanged. It makes the test-draw conditioning visible; it does **not** turn
  the estimand into a population claim.
- D-053, D-015 stand.

---

## D-066 — R = 42 → 45 to match the Wilcoxon primary test
**Status: FROZEN (2026-12-16), before any results.** Revises only the repeat
count; the primary test is unchanged.

- **Problem.** R = 42 (D-054/D-055) was derived from a normal-approximation
  paired-*t* power formula, but the **primary test is the Wilcoxon signed-rank
  test**. Under normality the Wilcoxon test's asymptotic relative efficiency
  (ARE) vs the *t*-test is ~**0.955**, so at R = 42 the Wilcoxon test carries
  slightly less power than the derivation targeted.
- **Decision (chosen between the two owner-offered options).** **Raise R to 45**
  (rather than keep 42 with a power-loss caveat). Justification: 42 / 0.955 =
  43.98, rounded up to **45**, restores at least the power the *t*-derivation
  targeted when the less-efficient Wilcoxon test is used. Cost is 3 extra
  repeats per curve point — trivial — and it removes the derivation/test
  mismatch outright, which is cleaner than carrying a standing caveat.
- **Scope.** Only the repeat count changes. The primary test (two-sided
  Wilcoxon signed-rank), the metric, and the success criterion are untouched.
  The seeding formula is unchanged with r now ranging 0..44
  (`BASE_SEED + 1000*k + r`). Decided with no results seen. D-055's R=42 is
  annotated as superseded; D-064's `repeats.R` is 45 with `R_history` recorded.
- D-015 stands: a power/design correction, not a quantum-advantage claim.

---

## D-067 — Representation protocol: resolve D-037 with a fixed, data-independent reduction
**Status: FROZEN (2026-12-16); item (a) SUPERSEDED by D-069 (2026-12-16).**
Full machine-readable text: `reports/d067_representation_protocol.json`. Resolves
**D-037** (encoder-size risk).

> **Annotation — D-069 (2026-12-16) supersedes ONLY item (a) below.** A
> representation signal gate (D-068) found that the item-(a) fixed **random
> projection** 2265→4 is no better than the mean predictor (independently
> reproduced; see `reports/d068_representation_gate.json`): it fails the gate.
> D-069 replaces the reduction method with an **a-priori, convention-chosen,
> data-independent descriptor subset** (still d=4, still 0 trainable parameters,
> still data-independent). **Items (b), (c), (d) and (e) of D-067 stand unchanged**
> — only the way the 4 numbers fed to the circuit are produced changes. The
> random-projection artifact `bace1_projection_2265to4.npz` and
> `scripts/31_reduce_representation.py` are kept as a historical record of the
> rejected method. The text below is preserved verbatim (D-035).

- **Problem.** The feature space is 2265 (ECFP4 2048 + 217 descriptors), but
  architecture F (n=4, L=2) has only **25 trainable head parameters** (20 circuit
  `3nL−n` + 4 readout + 1 bias). A **trainable** 2265→4 encoder is ~9000
  parameters, so the quantum block would be a fraction of a percent of the model
  and a "parameter-matched" comparison would measure encoder noise — and fitting
  such an encoder on the 6452-compound pool would make "n=25" not a 25-compound
  regime at all.
- **(a) Fixed, UNTRAINED reduction.** Reduce 2265 → **d = 4** with a **fixed
  Gaussian random projection** `R` (shape 2265×4, iid N(0,1)/√2265, seed
  **20260118**), **data-independent** (fit to no data), 0 trainable parameters,
  frozen as a committed artifact. **d = 4 is dictated by the architecture**:
  `AngleEmbedding(rotation='Y')` encodes exactly one feature per qubit (the
  circuit raises if `features.size != n`), so n=4 qubits ingest 4 features with
  **no trainable layer** between projection and circuit. Random projection, not
  PCA: PCA is data-dependent and (per D-037 option D) "changes the research
  question"; the fixed projection never looks at data. Severe 2265→4 information
  loss is an accepted, pre-registered limitation, **shared identically by both
  arms**, so the comparison stays fair.
- **(b) Scaling within subsample.** Every data-dependent statistic is fit on the
  **n training compounds only** (never pool, never test): descriptor NaN →
  subsample-train median (the 86 NaN cells / 13 descriptors, D-064); descriptor
  StandardScaler on the n; ECFP4 bits unscaled; apply `R`; then standardize the
  4 projected dims on the n before angle embedding. This is the Phase-5 per-fold
  pipeline; it is **not** run now.
- **(c) Parameter count — trainable head only.** Frozen hypothesis: *given a
  fixed representation, does the quantum head beat a parameter-matched classical
  head?* The fixed projection (0 trainable) and the readout structure are shared
  and identical in both arms; the classical control gets the **same** 4-dim
  representation; matching is on **trainable head parameters only** (matched-block
  D-028/D-038, D-050 item 5, D-042 caveat 7, D-017 masking). The exact classical
  block is built in Phase 5 to match the count; this entry fixes the matching
  **rule**.
- **(d) Two hypotheses, named.** **H1** = quantum head wins on low-labeled data
  with a representation **learned from the training pool**. **H2** = the hybrid
  wins when everything learned from data is learned **only from the n training
  compounds**. **This project tests H2** (the fixed data-independent projection
  introduces no pool/supervised information; only the head + subsample-local
  scalers are fit, only on the n). **H1 is OUT OF SCOPE** (a pool-fit
  representation would collapse the low-data regime); it stays an explicit open
  question for future work.
- **(e) Full parameter accounting (sensitivity).** Report the fixed projection's
  9060 stored-but-untrained values, the 25 trainable head parameters, and the
  quantum block's share: **80%** of the trainable head (20/25) and **~0.22%** of
  all stored numbers (20 / (9060+25)). **Never** quote 20 or 25 as "the model
  size" (mirrors the PROJECT_PLAN "never quote 66" rule); both arms share the
  9060 untrained numbers.
- **Not now.** No model trained. Phase 3 only generates `R`, proves determinism,
  writes it with a SHA-256 manifest, and reports diagnostic properties. Frozen
  sources (03/05/06/07/20/30, `src/preprocess`) untouched. D-053, D-015 stand.

---

## D-068 — Representation signal gate (go/no-go diagnostic before any experiment)
**Status: FROZEN (2026-12-16), before the gate is applied.** Machine-readable:
`reports/d068_gate_prereg.json`. A representation **diagnostic**, NOT a
hypothesis test; it does not touch or change D-064's primary
metric/statistic/success criterion.

- **Why.** The D-067a fixed random projection (2265→4) was found to be **no
  better than the mean predictor** on a training-pool probe (reproduced with
  independent code on 2026-12-16; numbers in
  `reports/d068_representation_gate.json`). A representation that cannot beat the
  trivial mean carries no usable pIC50 signal, so the quantum-vs-classical
  experiment on it would measure noise. This gate makes the check mandatory and
  pre-registered.
- **Probes:** (i) mean predictor (zero-information baseline), (ii) the candidate
  representation, (iii) the full 2265 feature set (upper reference).
- **Models:** `Ridge(alpha=1.0)` and `RandomForestRegressor(n_estimators=100,
  random_state=0, n_jobs=2)` — fixed, cheap, pre-specified defaults; no tuning,
  no model selection. Two models so linear and simple non-linear signal are both
  detectable.
- **Data:** the **training pool only**. Train = **folds 1,2,3**; validation =
  **fold 4**. **FOLD 0 (the fixed test set) is NEVER loaded or used** in the gate
  (asserted in code). NaN → train-fold median; StandardScaler fit on train folds
  only; ECFP4 bits unscaled (mirrors D-067b).
- **Metric:** validation-fold RMSE on pIC50.
- **Pass criterion (pre-registered):** a candidate PASSES iff the **better** of
  its two models reduces validation RMSE by **≥ 5%** relative to the mean
  predictor — `min(RMSE_ridge, RMSE_rf) ≤ 0.95 · RMSE_mean` — and neither model is
  worse than the mean. **Rationale:** 5% is a standard minimal-meaningful-effect
  bar; a ~1600-compound validation fold estimates RMSE with a sampling spread of
  a couple of percent, so the bar sits clearly above split noise yet below the
  level any genuinely signal-bearing representation reaches. Set on principle,
  **not** fitted to the observed margins.
- **Consequence:** if the frozen representation fails the gate, **Phase 5/6 do
  not start** until a representation passes. The result is recorded in
  `reports/d068_representation_gate.{md,json}` whatever its outcome — never hidden.
- No hypothesis test is run; hybrid and matched-classical controls are NOT
  trained this phase. D-053, D-015, D-064 stand.

---

## D-069 — D-067(a) superseded: a-priori convention descriptor subset replaces the random projection
**Status: PRE-REGISTERED (2026-12-16); frozen once it passes the D-068 gate.**
The descriptor set below is fixed a priori from convention in this
pre-registration commit; it is then run against the D-068 gate in the
application commit and, on passing, becomes the frozen D-067(a) replacement
(result in `reports/d068_representation_gate.{md,json}`). If it were to fail, it
would not be frozen and the matter would return to the owner. Supersedes **only
item (a)** of D-067; items **(b), (c), (d), (e) stand unchanged**. D-067 is
annotated, not rewritten (D-035).

- **Why.** The D-067a random projection fails the D-068 gate (no better than the
  mean). The reduction method is replaced; everything else about the protocol
  (subsample-local scaling, trainable-head-only matching, H2 scope, full
  parameter accounting) is untouched.
- **New (a) — a-priori, data-independent, UNTRAINED descriptor subset.** Feed the
  circuit the **d = 4** RDKit descriptors below (d = 4 = architecture F's n = 4
  qubits, one feature per qubit; architecture unchanged). **0 trainable
  parameters; no data dependence in the selection.** The set is chosen from
  **established drug-likeness convention (Lipinski Rule of Five + Veber)**, NOT
  from a performance search:
  - **MolWt** — molecular weight; Lipinski Ro5 (MW ≤ 500). Fundamental size /
    permeability descriptor.
  - **MolLogP** — Crippen logP; Lipinski Ro5 (LogP ≤ 5). Lipophilicity; drives
    membrane permeability and hydrophobic binding.
  - **TPSA** — topological polar surface area; Veber (TPSA ≤ 140 Å²). Polarity /
    H-bonding capacity; absorption and permeability.
  - **NumHDonors** — H-bond donor count; Lipinski Ro5 (HBD ≤ 5). H-bonding,
    solubility / permeability.
  These four are the canonical Lipinski/Veber physicochemical quartet.
- **Scaling/imputation** remain fit **within each training subsample only**
  (D-067b): NaN → subsample-train median, StandardScaler on the subsample-train,
  applied unchanged to the fixed test set.
- **Proof then freeze.** The set is proven to pass the D-068 gate in
  `reports/d068_representation_gate.{md,json}` **before** being frozen. Once
  frozen it is **immutable** and is **not** tuned to results.
- The random-projection artifacts (`bace1_projection_2265to4.npz`,
  `scripts/31_reduce_representation.py`) are **kept** as a historical record of
  the rejected method, with a note that it failed the gate.
- D-053, D-015, D-064, D-065, D-066 stand.

---

## D-070 — Pre-registered OPTION: larger n if d=4 passes only narrowly (NOT implemented)
**Status: PRE-REGISTERED OPTION, NOT triggered, NOT implemented.** Requires a new
decision **and explicit owner approval** before any use, because it changes the
frozen architecture.

> **Annotation (2026-12-17, Phase 7 — do not rewrite the original below):** the
> D-070 *trigger was never met* (the d=4 representation passed the D-068 gate
> comfortably, 10.68% ≫ 5%, not narrowly). The n=8 branch was nonetheless run as
> an **owner-approved NEW decision, D-074**, which reuses D-070's n=8 named
> descriptor set but is labelled as a new decision rather than a trigger firing.
> See **D-074** and `reports/d074_prereg.json`. This annotation records the link;
> the original option text below is unchanged.

- **Condition.** If the d=4 a-priori representation (D-069) passes the D-068 gate
  only **narrowly** (better-model relative RMSE reduction only marginally above
  the 5% threshold), increasing the qubit count is a pre-registered fallback:
  **n = 8** or **n = 16** qubits, fed by the correspondingly larger a-priori
  descriptor set (one feature per qubit, still data-independent, still 0
  trainable parameters). The descriptor sets are fixed a priori by convention:
  - **n = 8:** the D-069 four + **NumHAcceptors** (Lipinski), **NumRotatableBonds**
    (Veber), **NumAromaticRings**, **FractionCSP3** (sp³ fraction, Lovering).
  - **n = 16:** the eight above + **NumHeteroatoms**, **RingCount**, **qed**,
    **LabuteASA**, **HeavyAtomCount**, **NumSaturatedRings**, **NumAliphaticRings**,
    **MolMR** (molar refractivity).
- **Blocking constraints (why this is only an option).**
  - **Architecture F (n=4, L=2) is frozen** (D-022/D-038); changing n is a new
    decision needing owner approval.
  - **Barren-plateau interaction (D-012 / Phase 9):** the gradient variance
    scales ~ 2^−n, so n=8 or 16 means an **exponentially harsher barren plateau**
    — more qubits buy representation capacity at a direct, quantified
    trainability cost.
  - **Simulation cost:** the statevector is 2^n complex amplitudes, so n=8 is
    256-state and n=16 is 65 536-state per forward pass, on the two-core
    environment — a steep compute increase across the n-grid × R=45 repeats.
- **This phase pre-registers only the condition and the cost; the branch is NOT
  implemented and the architecture is NOT changed.**
- D-015 stands.

---

## D-071 — FROZEN training protocol for both arms (n=4 parameter match, symmetric hyperparameters, validity gate)
**Status: FROZEN (2026-12-16), before either arm is trained.** Machine-readable:
`reports/d071_training_protocol.json`. Pushed before any training run so one
arm's result cannot tune the other. Supersedes D-038's parameter figures for the
frozen n=4 architecture (D-038 annotated).

- **Parameter match (n=4, independently verified today).** `numpy_sim.QuantumLayer(
  n=4, L=2).n_params` is the full tensor `3nL = 24`; exactly the **n=4
  final-layer ω** weights have identically-zero gradient across all ⟨Z_q⟩ and all
  random draws (the inactive indices are exactly `(1,0,2),(1,1,2),(1,2,2),(1,3,2)`
  — D-017), so architecture F (2-parameter final layer, D-018) has **20**
  trainable circuit parameters. The matched **classical block**
  `Linear(4,2,bias=False)+Linear(2,4,bias=True) = 8+12 = 20`. The **shared
  readout** `Linear(4,1) = 5` is identical in both arms. **Both arms: 25
  trainable** (20+5 = 20+5). 20 = 20 confirmed from source, not assumed.
- **Architectures.** Input = the D-069 a-priori 4 descriptors, scaled within the
  training subsample (D-067b). Quantum arm: AngleEmbedding(RY) → architecture F
  (n=4, L=2) → ⟨Z_q⟩ for all 4 qubits → shared readout. Classical arm: same 4
  scaled descriptors → `Linear(4,2,nb)` → **tanh** → `Linear(2,4,b)` → **tanh**
  (output in [−1,1]⁴, matching the ⟨Z_q⟩ range) → the **same** shared readout.
  The tanh/tanh control is **mandatory** because the a-priori-4 signal is
  non-linear (D-068: ridge 1.5% vs RF 10.7%); a linear control would trivially
  lose and void the comparison.
- **Symmetric hyperparameters (identical both arms).** Adam
  (β₁0.9/β₂0.999/ε1e-8), **LR 1e-2 fixed** (no per-subsample search), full-batch,
  max 3000 epochs, early stopping on a seeded 20% inner-validation split
  (patience 200, restore best), MSE loss. The fixed test set (fold 0) is never
  used for any stopping or selection decision. Seeds: subsample draw =
  `20260116 + 1000·k + r` (D-064); init + inner-split = `20260201 + 1000·k + r`,
  matched (k,r) across arms.
- **Init asymmetry (declared, not hidden).** Quantum circuit `0.01·randn`
  (D-011 small-angle); classical Glorot; readout `0.01·randn` in both. Because
  the schemes differ, an **init-scale sensitivity** is pre-registered (quantum
  {0.005, 0.02}; classical small-angle instead of Glorot).
- **Validity gate.** At the largest training size, train the arm on folds 1,2,3
  and evaluate on fold 4 (the D-068 split); require validation RMSE ≤ **1.2142**
  (the ridge floor on the a-priori-4 representation, D-068). Failure ⇒ the arm is
  under-trained; that configuration's comparison is **INVALID, skipped, and
  reported**. Rationale: a 25-parameter non-linear model that cannot match plain
  ridge on the same features given the full training pool has failed to train, so
  any difference there would reflect training failure, not architecture.
- **Pre-registered sensitivities:** LR {1e-3, 3e-3}; epochs {1000, 5000};
  quantum init scale {0.005, 0.02}; classical small-angle init.
- **Not this phase:** the hybrid arm is NOT trained and D-064's paired Wilcoxon
  test is NOT run in Phase 5 — only the classical control + references. The
  hybrid arm and the paired comparison are Phase 6, after this freeze is pushed.
- D-064, D-065, D-066, D-067, D-069, D-053, D-015 stand.

---

## D-072 — matched-init confound control elevated to a PRIMARY reported analysis
**Status: PRE-REGISTERED (2026-12-16), before the hybrid arm is trained.**
Machine-readable: `reports/d072_d073_prereg.json`. This is an **additional
analysis only**; it does **not** modify the frozen D-071 primary protocol or the
frozen D-064 success criterion. Pushed before the hybrid run.

At n=25 and n=50 the 25-parameter classical control is **worse than the mean
predictor** (1.4575, 1.3087 vs 1.2368, 1.2357 on the fixed test set), so in that
regime the comparison effectively asks *which arm over-fit less*, and the quantum
arm's `0.01·randn` near-identity start can act as an implicit regularizer. A
low-data "win" for the hybrid could then come from the **initialization scale**,
not the quantum feature map.

The classical small-angle-init sensitivity already pre-registered in D-071 is
therefore **elevated to a primary confound control**, reported **beside** the
primary result at every n (not a footnote). Procedure: re-run the classical
control with `0.01·randn` small-angle init on the block Linear layers (readout
stays `0.01·randn`, so only the block init scheme changes) under the **identical
(k,r) seeds, subsamples, inner splits, scaling and optimizer** as the primary,
and report its RMSE and the hybrid-vs-small-angle-classical paired differences
next to the hybrid-vs-Glorot-classical ones at every n.

**Pre-registered interpretation rule (written before seeing the hybrid
results):** if a small-n hybrid advantage over the Glorot-init control
**disappears** (loses significance *and* shrinks toward zero median difference)
when the classical control is given the matched small-angle init, that advantage
is attributed to **initialization scale, not the quantum feature map**, and no
quantum-favorable claim is made at that n. If it persists under matched init, the
init-scale confound is ruled out as its sole explanation. The primary classical
control remains Glorot-init; this cannot change the frozen criterion.

---

## D-073 — estimand caveats for n=25 and n=6452 (recorded, not a correction)
**Status: PRE-REGISTERED (2026-12-16).** Machine-readable:
`reports/d072_d073_prereg.json`. Transparency caveats on how each n is
interpreted; they do **not** change the protocol, grid, R, metric, statistic, or
success criterion (adjusting any of those after the classical results were seen
is forbidden — D-064/D-071 are frozen).

- **n=25 inner-validation is 5 compounds.** The 20% inner-val split (D-071, with
  a ≥4 floor) holds 5 compounds at n=25, so early stopping (patience 200) is
  governed by a noisy 5-point signal. Both arms carry the **same** disadvantage
  (identical inner split via matched (k,r) seeds), so the paired test at n=25 is
  still **valid**, but the n=25 point's interpretation is **weak** and is labelled
  as such in reports; the overall verdict does not lean on it.
- **n=6452 has no subsample-draw variance.** At the full-pool size the subsample
  *is* the entire training pool, so the 45 repeats differ **only** by the
  init + inner-split seed. The R=45 spread there measures **optimizer/init
  variance, not training-subsample variance** as at smaller n — a **different
  estimand**, stated explicitly in reports. The paired Wilcoxon at n=6452 remains
  a valid paired comparison under matched init/inner-split seeds, but of
  optimization outcomes on a fixed training set, not of low-data subsampling
  behaviour.

### D-073(c) — epoch-ceiling confound (OBSERVED after the arms were run; not pre-registered)

**Added 2026-12-16, after Phase 6 training, as a transparency CONFOUND — it does
not change the frozen protocol, the D-064 metric/statistic/criterion, or the
MIXED verdict.** The 3000-epoch ceiling (D-071) is **symmetric as a rule** (both
arms share it) but **asymmetric in effect**: the hybrid systematically needs
**2–4× the epochs of the classical control and is cut off by the ceiling**, while
the classical control is never cut off until n=6452. Verified directly from the
committed artifacts (`reports/d071_hybrid_arm.json`,
`reports/d071_classical_baselines.json`; mean `epochs_run`, and ceiling-hit =
`stopped_early == false`):

| n | hybrid mean epochs | hybrid ceiling-hit | classical mean epochs | classical ceiling-hit |
|---:|---:|---:|---:|---:|
| 25 | 1135 | 3/45 | 559 | 0/45 |
| 50 | 1452 | 5/45 | 580 | 0/45 |
| 100 | 1765 | 10/45 | 582 | 0/45 |
| 200 | 2197 | 15/45 | 665 | 0/45 |
| 400 | 2617 | 22/45 | 708 | 0/45 |
| 6452 | 2985 | 42/45 | 1810 | 13/45 |

**Interpretation consequence (does not alter the verdict):**
- The **small margins at n=200 and n=400** (median diffs −0.077 and −0.030) must
  be treated as **confounded / "dirty"**: the hybrid is being cut off (15/45 and
  22/45 at the ceiling) and may not have converged, so part of the classical
  advantage there could be under-training rather than a representational gap.
- The **large margins at n=25 and n=50** (median diffs −0.834 and −0.426) are
  **not** materially affected: only 3/45 and 5/45 hybrid runs hit the ceiling, so
  the decisive classical advantage in the scarcest regime cannot be explained by
  the epoch budget.
- This is precisely what the **epoch sensitivity** (D-064 pre-registered;
  epochs {1000, 5000}) exists to probe. **Note:** the pre-registered **LR
  sensitivity is one-directional — both {1e-3, 3e-3} are *below* the frozen
  1e-2**, so among the pre-registered tools **only the epoch sensitivity can
  answer the under-training question** (a higher LR, which could also shorten the
  epochs-to-convergence, was not pre-registered and will not be added now).

**Owner-approved sensitivity budget (2026-12-16), run in this order and scoped to
the low grid n ∈ {25,50,100,200,400}:** (1) epochs=5000; (2) quantum init
{0.005, 0.02}; (3) LR {1e-3, 3e-3}. The **low-grid narrowing is a documented
narrowing within each sensitivity's scope, not a change to the frozen primary
protocol**, and its rationale is on record: ~85% of the compute cost sits at
n=6452, whereas the claim under test lives in the low-data regime. **n=6452 at
5000 epochs is deliberately NOT run** (~10 h; a D-073(b) different estimand; the
effect is inside test-set noise and its D-065 bootstrap CI straddles zero). The
sensitivities **inform interpretation only** and do **not** change the D-064
MIXED verdict.

D-064, D-065, D-066, D-067bcde, D-069, D-071, D-053, D-015 all stand.

## D-074 — n=8 extension of the hybrid-vs-classical comparison (NEW owner-approved decision; PRE-REGISTERED before the n=8 arms were trained)

**Added 2026-12-17 (Phase 7), written and pushed BEFORE any n=8 arm was trained
(`reports/d074_prereg.json`).** This is a **NEW owner-approved decision, NOT a
triggered D-070.** D-070 said to expand to n=8 only if the d=4 representation
passed the D-068 gate **narrowly**; it did not — a-priori-4 passed **comfortably**
(10.68% reduction vs the 5% threshold), so the D-070 trigger was **not met**. The
owner approved this extension explicitly; it is labelled as a new decision, not a
trigger firing.

**Purpose.** Close the objection "the hybrid lost only because 4 descriptors were
an information bottleneck." Give the hybrid 8 qubits and 8 descriptors under the
same frozen protocol and report whatever results. **This does NOT change the n=4
primary (D-064 MIXED) — that result is not re-run or retro-mixed; the extension is
a separate section.**

**Representation.** The D-070 named a-priori-8 set: the a-priori 4
{MolWt, MolLogP, TPSA, NumHDonors} plus {NumHAcceptors, NumRotatableBonds,
NumAromaticRings, FractionCSP3} — convention-chosen, data-independent, 0 trainable
encoder params (`data/processed/bace1_representation_apriori8.npy`).

**Parameter match — re-derived from source, not assumed** (verified in
`scripts/test_model_nq_equivalence.py`, `scripts/test_control_nq_equivalence.py`;
both reproduce the frozen n=4 counts of 25 and give 49 at n=8):
- hybrid circuit = 3nL − n = 3·8·2 − 8 = **40** (architecture F `final_rot="rz_ry"`
  drops the n final-layer ω), shared readout Linear(8,1) = n+1 = **9** → **49**;
- classical control `Linear(8→h)→tanh→Linear(h→8)→tanh→Linear(8,1)` with the
  bottleneck width **forced** by equating totals: h = (3L−2)/2 = **2** for L=2
  (identical bottleneck to the frozen n=4 control; not chosen for performance).
  Block = 2nh+n = **40**, readout **9** → **49**. So **49 == 49**.

**D-068 representation gate applied to a-priori-8 (`scripts/60_d074_representation_gate.py`,
rule imported verbatim from the frozen `scripts/32_representation_gate.py`): PASS**
— best relative reduction 16.66% (RF 1.0278 vs mean 1.2333); train folds 1,2,3 →
fold 4, fold 0 untouched (`reports/d074_representation_gate.*`). Had it failed, the
extension would not run.

**Protocol = the rest of D-071 EXACTLY** — low grid n ∈ {25,50,100,200,400},
R=45, D-066 seeds (same k index into the full grid → identical subsamples to the
n=4 primary), Adam LR 1e-2 full-batch, **max_epochs = 5000** (the confound-relieved
setting from D-073(c)), patience 200 with best-weight restore, per-subsample
scaling D-067b. **Validity floor = the a-priori-8 ridge validation RMSE = 1.1659**
— the IDENTICAL construction to D-071's floor (D-071's 1.2142 is exactly the
a-priori-4 ridge validation RMSE), applied to the wider representation; this is
**not** a relaxation. An arm failing the floor is reported as under-trained /
INVALID, never dropped. **D-064's metric, statistic, and success criterion are
applied verbatim; the verdict is not re-interpreted and the criterion is not
relaxed.**

**Barren-plateau expectation, pre-written before results.** Random-PQC gradient
variance scales ~2^−n, so the n=8 hybrid has ~16× smaller expected gradients than
n=4 and may train more slowly, bind the epoch ceiling more often even at 5000, or
fail the validity floor. Ceiling-hit rates are reported per n for both arms; if the
hybrid fails to converge, that **non-convergence is itself an informative finding**
and is reported as such — not worked around, and the criterion is not relaxed to
accommodate it.

**n=6452 @ 5000 epochs is deliberately NOT run** (different estimand, expensive,
low value for the low-data claim).

**Framing (hard).** Any conclusion stays narrow — this protocol / representation /
architecture pair / target / fixed test set only (D-053 comparative; D-065
conditional; D-015 null is valid). The a-priori representation is deliberately weak
(a-priori-4 RF 1.1015 vs full-2265 RF 0.8326); **both arms carry the identical
handicap**, so the comparison is fair while absolute performance is not the claim.

D-064, D-065, D-066, D-067bcde, D-069, D-071, D-053, D-015 all stand; the n=4
primary verdict (MIXED) is unchanged.
