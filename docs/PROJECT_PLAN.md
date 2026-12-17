# Project plan

Phase-by-phase plan with explicit gates. A phase does not begin until its
entry gate is satisfied by a committed artifact.

**Research question.** Can a compact hybrid quantum-classical neural network,
using a task-optimized classical bottleneck and a data-reuploading quantum
circuit, predict KPC-2 beta-lactamase inhibitor activity more efficiently —
per trainable parameter, and under limited training data — than a
parameter-matched classical neural network?

**Primary hypothesis.** A 4-6 qubit hybrid model may achieve better prediction
performance per trainable parameter than a parameter-matched classical MLP,
particularly when only a small fraction of the training data is used.
This is to be tested. A null result is a valid outcome.

**Project status (2026-12-17): the pre-registered comparative question is
ANSWERED.** The consolidated results are in [`RESULTS.md`](RESULTS.md). Under
the frozen protocol (D-071), the a-priori representation, architecture F, the
BACE-1 methods benchmark and the single fixed test set (D-065), the compact
hybrid showed **no per-trainable-parameter advantage** over a parameter-matched
classical control in the low-data regime: the **n=4 primary verdict is MIXED**
(D-064) and the **n=8 extension is FAVORS_CLASSICAL** (D-074, a new
owner-approved pre-registered decision; the n=4 primary is unchanged). A null is
a valid result and no quantum-advantage claim is made (D-015, D-053). The later
planned phases below (compression ablations, hardware, transfer) remain optional
future work; the core question did not require them.

**Out of scope, permanently.** Wet-lab work of any kind: no culturing or
modification of microorganisms, no handling of resistant strains, no chemical
synthesis. The project is entirely computational, on public data. Generated
molecules are never described as drugs or as validated inhibitors.

---

## Status board

| Phase | Description | Gate to enter | Status |
|---|---|---|---|
| 0 | Environment, structure, docs | — | **done** |
| 1 | Target identification + data feasibility | network access to ChEMBL | **done — D-005 CLOSED NEGATIVE** (D-045): KPC-2 ChEMBL_37 retrieved; 5 usable IC50 / 2 Ki compounds, `< 150`; single-target modelling not defensible |
| 2 | Standardization + dataset construction | **gate MET (D-056) + characterized (D-058)** — human BACE-1 `CHEMBL4822`, 8066 usable IC50 ≥ 297 (D-054) | **done**: `scripts/20_build_dataset.py` → `data/processed/bace1_dataset.csv` (8066 compounds, median pIC50 per D-009; 583 `flag_high_spread` kept per D-059, 517 `cross_assay_disagree_gt1log` kept per D-061) + SHA-256 manifest; D-062 secondary cliffs STRENGTHEN the R6 caveat (128→1723 pairs); test 11/11 + 7/7 |
| 3 | Molecular representation (ECFP4 + descriptors) | Phase 2 clean dataset | **done**: `scripts/30_featurize.py` → ECFP4 (2048-bit) ⊕ RDKit descriptors, **D = 217 measured** (total dim 2265); test 20/20. **D-037 RESOLVED (D-067)** with no trainable encoder. Representation reduction: D-067(a) random projection **FAILED the D-068 signal gate** (no better than the mean) → **superseded by D-069**: a-priori Lipinski/Veber descriptors {MolWt, MolLogP, TPSA, NumHDonors}, d=4, 0 trainable params, which **PASSES** (RF 10.68% RMSE reduction). Tests 19/19 + 17/17 |
| 4 | Scaffold splits + leakage prevention | Phase 3 features | **done**: `scripts/40_split.py` materializes the D-064 fixed test set — 5-fold Bemis-Murcko split, test = fold 0 (**1614 compounds**, ordered-ID SHA-256 `503350cb…`), training pool 6452, scaffold leakage **NONE**; test 14/14 |
| 5 | Classical baselines | Phase 4 fixed folds + representation frozen + **D-068 gate passed** | **done**: training protocol **frozen (D-071)** and pushed before any run — n=4 param match **proven** (quantum 20 + readout 5 = classical 20 + readout 5 = 25), symmetric hyperparameters, init-asymmetry sensitivity pre-registered, validity gate (≤1.2142 ridge floor). PennyLane 0.45.1 installed + **D-042 parity re-verified green** (1226 checks). Parameter-matched classical control + Ridge/RF/mean run on D-069 a-priori-4, D-050 grid, **R=45** (`scripts/50_classical_baselines.py`); test 26/26. Control beats ridge by n≥400; **validity gate PASS** (control 1.1419 ≤ 1.2142). Hybrid NOT trained, paired test NOT run (Phase 6) |
| 6 | Hybrid quantum-classical model | Phase 5 baselines reported + **D-071 frozen & pushed** | **done (2026-12-16): verdict MIXED.** Hybrid arm (20 circuit + 5 readout = 25) trained under the frozen D-071 protocol via an owner-approved exact-adjoint fast path (parity-proven ~6e-16; FD 5.3e-11); validity gate **PASS** (1.1477 ≤ 1.2142). D-064 paired test applied verbatim: **classical control decisively better across the low-data grid n=25…400** (q ≪ 0.05, D-065 bootstrap CIs entirely < 0); n=6452 hybrid +0.0057 but a D-073 different-estimand point whose D-065 CI straddles zero. D-072 small-angle control + D-059/D-061/paired-t/BY all MIXED. `reports/d071_hybrid_arm.*`, `reports/d064_paired_test.*`; full suite 38/38. **Sensitivity sub-phase (2026-12-17, owner-approved, verdict UNCHANGED):** pre-registered retraining sensitivities on the low grid n=25…400 — epochs=5000, quantum-init {0.005,0.02}, LR {1e-3,3e-3} — **all five FAVORS_CLASSICAL**; epochs=5000 relieves the D-073(c) ceiling confound (hybrid ceiling-hits 3/5/10/15/22 → 1/1/2/3/3) yet the hybrid still loses by the same margins; n=6452@5000 deliberately NOT run. `reports/d064_sensitivities.*`; informs interpretation only |
| 7 | Compression ablations (bottleneck / PCA / autoencoder) | Phase 6 stable training | not started |
| 8 | Barren-plateau + optimization diagnostics | none (dataset-independent) | **partially done** |
| 8B | Architecture audit + full-readout diagnostics | none (dataset-independent) | **done** (PennyLane parity CONFIRMED later, narrow scope, D-042) |
| 9A | Verification, parameter accounting, feasibility re-check | none | **done**; D-023 since CONFIRMED (narrow scope, D-042); D-005 still OPEN |
| 9 | Evaluation + statistical validation | Phases 5-7 | not started |
| 10 | NDM-1 transfer evaluation | Phase 9 stable KPC-2 model | not started |
| 11 | IBM Quantum hardware experiment (optional) | Phase 6 simulator validated | not started |
| 12 | Candidate prioritization (optional) | Phase 9 validated model | not started |

**Results write-up (2026-12-17, D-074 extension + `docs/RESULTS.md`).** A new
owner-approved pre-registered decision (**D-074** — *not* a triggered D-070)
re-ran the frozen protocol at **n=8 qubits / 8 a-priori descriptors**, parameter
match re-derived from source (**49 == 49**), D-068 gate re-applied (PASS, 16.66%),
everything else held exactly; low grid n=25…400, R=45, epochs=5000, n=6452 NOT
run. Both validity gates pass (floor 1.1659; hybrid 1.1200, classical 1.1045).
**Verdict FAVORS_CLASSICAL** (classical better at every n; ceiling-hits low, so
not a convergence artifact) — closing the "4-feature bottleneck" objection. The
**n=4 primary (MIXED) is unchanged**; the extension is additive. Three findings
consolidated in `docs/RESULTS.md`. Artifacts: `reports/d074_prereg.json`,
`reports/d074_representation_gate.*`, `reports/d074_n8_extension.*`.

---

## Phase 0 — Environment and structure ✔

Delivered: project tree, `environment.yml`, four `docs/` files, preflight
script, and a validated dependency-free simulator.

Key findings recorded: no ChEMBL access, no package installs, Python 3.13 in
the scaffolding session (3.11 targeted instead, D-002), 2 CPUs / 7 GiB / no
GPU — sufficient for the project as scoped.

## Phase 1 — Target and data feasibility ✔ done — D-005 CLOSED NEGATIVE

**Outcome (2026-12-15, D-045).** Targets were confirmed (D-003:
primary CHEMBL6132 / KPC-2, transfer-eval CHEMBL1667695 / NDM-1) and ChEMBL_37
was retrieved for KPC-2. The audited 12-stage count gives **5** unique usable
IC50 compounds (`reports/d005_feasibility_IC50.md`), **2** Ki
(`reports/d005_feasibility_Ki.md`; both already in the IC50 set — 5 distinct
compounds across both endpoints), and a mass-unit upper bound of **15**
(D-044, `reports/d005_sensitivity_mw_IC50.md`). All are in the `< 150` band, so
**single-target KPC-2 modelling is not defensible** and D-005 is closed
negative. This is a data-quantity/format result, not evidence of inactivity.

**Consequence for downstream phases.** Phases 2–7, 9 and 10 are gated on a
usable KPC-2 dataset that does not exist, so they do not proceed on this
target. The primary deliverable is reframed to the data-independent methods
work (D-046). A project-scope question (prediction vs. protein design) is open
for the owner (D-047). The research question is **not** changed unilaterally
and D-004 pooling is **not** activated.

The rules below were the governing rules for this phase and were followed:

Non-negotiable rules for this phase:
- No target ID is hardcoded. `config/targets_confirmed.json` is written by a
  human after verifying each UniProt accession.
- The schema is probed before any filter is written (D-007).
- IC50 and Ki are retrieved and modelled separately (D-006).
- Raw responses are immutable; every processing step is reproducible from them.
- Every filter reports before / removed / after / reason.
- Apply the D-005 decision rule to the final unique-compound count; record the
  outcome; do not silently change the research question.

## Phase 2 — Standardization and dataset construction

**Gate: a benchmark target is selected by the pre-registered selection rule.**
Phase 2 is **not** about KPC-2 (D-045, negative); it builds the dataset for the
selected data-rich **methods benchmark**, never a KPC-2 result. The low-data
hypothesis is then tested by subsampling that set per the pre-registered D-050
protocol (fixed test set; n = 25/50/100/200/400/max; **R = 42** seeded repeats
per curve point — corrected in D-055, not 10; scaffold-split-respecting;
parameter-matched classical control; pre-specified statistic with
multiple-comparison correction). KPC-2 (and NDM-1) are not the benchmark target
(D-003/D-006).

**Gate status (Phase 1.8, 2026-12-15): SATISFIED (D-056).** History: the
serine β-lactamase route was exhausted — **D-051** expanded the pool to 28
reviewed single proteins (0 qualified at ≥ 300; max AmpC *E. coli* 199), and the
threshold was re-derived from the D-050 protocol alone. **D-054** then corrected
a bug in that derivation (paired-repeat count mislabelled as test-set compounds;
`n_repeats` unused); the corrected threshold is **297** (training pool 200 +
test set 97; required repeats R = 42 reported separately). Applied to the
28-pool this still gives **0/28** (the training pool alone, 200, exceeds the
max 199), so the β-lactamase benchmark **STOPs**. The owner then made the
scope **mechanism-neutral** (**D-056**): the benchmark need not be a
β-lactamase. A count-blind pre-registered candidate set of four recognized
single-protein IC50 QSAR/ML benchmarks was evaluated by the unchanged audit +
selection at ≥ 297 (pushed before counting); all qualified, and the
deterministic highest-count choice is **human BACE-1 (`CHEMBL4822`), 8066
unique usable IC50 compounds**. AmpC *E. coli* (199) remains an exploratory,
low-power secondary replication only (**D-053** binds any reduced-data result to
comparative-only claims). Evidence: `reports/d054_threshold_derivation.md`,
`reports/d054_threshold_application.md`, `reports/d056_benchmark_scope_prereg.md`,
`reports/d056_benchmark_selection.md`, `reports/d056_feasibility_*.json`.

**Characterization gate (Phase 1.9, 2026-12-16): PASSED (D-058).** Before any
dataset is built, BACE-1 was characterized against pre-registered metrics +
decision rules (`reports/d058_characterization_prereg.json`, fixed before any
value was seen; applied mechanically by `scripts/07_characterize_benchmark.py`;
results `reports/d058_bace1_characterization.{md,json}` + figures). Outcome fixes
the Phase-2 construction choices: **2953** Murcko scaffolds, largest family 1.5%
→ **random subsampling within the scaffold split** (R1); 583 flagged compounds
(spread median 1.39 log < 2.0) **kept in primary** under D-009 median aggregation
with a mandatory exclude-flagged **sensitivity analysis** (**D-059**);
cross-assay |ΔpIC50| median 0.20 log → assay heterogeneity a **documented
limitation** (**D-060**); censoring 5.1% (negligible); **128 activity-cliff**
pairs (2.7% of compounds) → RMSE/R² cliff caveat (R6); years 2002–2025, no
single-year dominance (temporal split optional). A repository size guard
(**D-057**) was added without changing the committed-raw policy or history.

Pipeline: parse → cleanup → largest fragment → uncharge → canonical tautomer →
canonical SMILES, **preserving stereochemistry** (D-008). Original SMILES and
molecule IDs retained throughout. Failures recorded with reasons.

Duplicates grouped on isomeric canonical SMILES; median aggregation; groups
spanning >1 log unit are **flagged for inspection, not dropped** (D-009),
with contributing assay and document IDs preserved.

Outputs (**built 2026-12-16**, commit `1dce9ce`): the Phase-2 dataset is the
selected **benchmark** (BACE-1), not KPC-2 — the original KPC-2 output names
(`kpc2_ic50_clean.csv` etc.) were never produced because D-005 closed negative.
`scripts/20_build_dataset.py` reuses the frozen contracts unchanged to write
`data/processed/bace1_dataset.csv` (8066 compounds, one row each, median pIC50
per D-009) + `bace1_dataset.manifest.json` (provenance + SHA-256). The 583
high-spread compounds (`flag_high_spread`, D-059) and the 517 cross-assay
compounds (`cross_assay_disagree_gt1log`, D-061) stay in the primary set, marked
in separate columns for the mandatory sensitivity re-runs.
`scripts/21_activity_cliffs_secondary.py` applies the D-062 secondary loose cliff
definition (07 is frozen, so cliffs are recomputed there): primary 128 pairs,
secondary 1723 pairs → **STRENGTHENS** the R6 caveat without changing the primary
number. Synthetic tests 11/11 and 7/7.

## Phase 3 — Molecular representation

ECFP4 (Morgan, radius 2, 2048 bits) concatenated with RDKit physicochemical
descriptors. **The descriptor count is computed and reported, not assumed to
be 200.** Invalid or missing descriptor values handled explicitly. All scaling
and imputation fitted on training data only, inside each fold.

**Built 2026-12-16** (commit `d7d8295`): `scripts/30_featurize.py` →
`data/processed/bace1_features_ecfp4.npz` (CSR uint8, 8066×2048) +
`bace1_features_descriptors.npy` (float32, 8066×**D=217**, measured not assumed)
+ `bace1_features.manifest.json` (dims, descriptor names, NaN counts, per-file
SHA-256, row-order hash). Total feature dim 2265; row i aligns with row i of
`bace1_dataset.csv`. Missing values are NaN (86 cells / 13 descriptors),
including float64-finite values that overflow float32 (e.g. `Ipc`) mapped to NaN
so the stored array carries 0 inf. **No scaling/imputation here** — fitted
per-fold in Phase 5. Synthetic test 20/20.

**Representation protocol — D-037 RESOLVED (2026-12-16, D-067, commit `9f3bca9`).**
A *trainable* encoder reducing 2265 → the few inputs a small quantum circuit
takes would be ~9000 parameters, dwarfing architecture F's 25 trainable head
parameters and collapsing the low-data regime. D-067 removes the trainable
encoder: `scripts/31_reduce_representation.py` generates a **fixed, data-
independent Gaussian random projection** 2265 → **d = 4** (seed 20260118, iid
N(0,1)/√2265, **0 trainable parameters**, fit to no data). d = 4 is dictated by
architecture F (n = 4 qubits; `AngleEmbedding` takes one feature per qubit), so
the projection feeds the circuit with no trainable layer between. Descriptor
imputation/scaling and the 4-dim embedding scaler are fit **within each training
subsample only** (Phase 5), never on the pool or test set. The quantum head is
compared against a **parameter-matched classical head on the same fixed
representation** (matching on trainable head params only). **This project tests
H2** (everything learned from data is learned only from the n training
compounds); **H1** (a pool-learned representation) is out of scope. Diagnostic
information loss for d = 4 is large and reported honestly (pairwise-distance
Pearson 0.57), and is shared identically by both arms. The projection is frozen
in `data/processed/bace1_projection_2265to4.npz` + manifest; protocol in
`reports/d067_representation_protocol.json`; test 19/19.

**Representation signal gate — D-068, and the D-067(a) fix — D-069 (2026-12-16,
Phase 4, commits `3b3a40f`/`ac0673f`).** A mandatory, cheap, pre-registered
**diagnostic** (not a hypothesis test) was added before any expensive experiment:
on the **training pool only** (train = folds 1,2,3, validation = fold 4,
**fold 0 never used**), the better of ridge/random-forest must beat the mean
predictor by ≥ 5% validation RMSE. The D-067(a) **random projection FAILED** it
(RF 1.2078 vs mean 1.2333 — 2.1%; independently reproduced). **D-069 supersedes
only item (a)**: an a-priori, convention-chosen, data-independent descriptor set
{MolWt, MolLogP, TPSA, NumHDonors} (Lipinski Ro5 + Veber; d = 4 = n qubits; 0
trainable parameters) **PASSES** (RF 1.1015 — 10.68%). D-067 items (b)–(e) stand.
The random-projection script/artifact are kept as a historical record.
`scripts/32_representation_gate.py`, `reports/d068_representation_gate.{md,json}`,
new artifact `data/processed/bace1_representation_apriori4.npy`; test 17/17.
**D-070** pre-registers (does not implement) a larger-n fallback, gated behind
owner approval (it changes the frozen architecture and worsens the barren
plateau, variance ~2⁻ⁿ).

## Phase 4 — Splits and leakage prevention

5-fold Bemis-Murcko scaffold cross-validation; identical folds for every
model compared. Report the scaffold distribution and fold sizes. If the
scaffold distribution makes balanced 5-fold splitting impossible, report that
and choose a defensible alternative rather than forcing misleading folds.

Leakage sources to guard: duplicate and near-duplicate structures,
preprocessing statistics, feature selection, hyperparameter choice, and
target/assay metadata.

The splitter is implemented and tested (no scaffold spans two folds;
deterministic; complete coverage).

**Materialized 2026-12-16** (commit `9b10b58`): `scripts/40_split.py` fixes the
D-064 test set once and for all — a 5-fold Bemis-Murcko split via the frozen
`scaffold_split_indices` (unchanged), **test = fold 0**, folds 1–4 the training
pool. Fold sizes 1614/1613/1613/1613/1613; scaffolds 591/590/590/591/591
(sum 2953, each scaffold in exactly one fold); **fixed test set 1614 compounds**
(ordered molecule_chembl_id SHA-256 `503350cb…`); training pool 6452. The 20
ring-less / empty-Murcko compounds are grouped as one via the non-blank sentinel
`__NO_SCAFFOLD__` (matching the frozen characterization's empty-string group,
D-058's 2953 = 2952 ring + 1 empty; the splitter delegates blank-label meaning
to the caller, T7f). The leakage check asserts no scaffold spans more than one
fold — **NONE**. Per D-064/D-050 this test set is constant across all n and all
R=42 repeats; subsamples are drawn only from the training pool. Output
`data/processed/bace1_split.json` + manifest. Synthetic test 14/14.

## Phase 5 — Classical baselines

**Entry gate (D-068): PASSED.** Phase 5 may begin only once a representation
clears the D-068 signal gate; the D-069 a-priori descriptor set passed
(RF 10.68% RMSE reduction over the mean on the training-pool validation fold),
so the gate is satisfied. Phase 5 uses that frozen representation
(`bace1_representation_apriori4.npy`) with per-subsample scaling (D-067b).

**Status: done (2026-12-16).** The training protocol was **frozen before any
arm was trained (D-071)** and the freeze commit was **pushed before the first
run**, so one arm's result cannot tune the other's protocol. The critical
control is a **parameter-matched** MLP whose trainable-parameter count equals
the hybrid head's; the match is **proven, not assumed** (quantum block 20 +
shared readout 5 = classical block 20 + shared readout 5 = **25 per arm**;
`reports/d071_training_protocol.json`, independently verified from
`src/quantum/numpy_sim.py`). Because the a-priori-4 signal is **non-linear**
(D-068: ridge 1.5% vs RF 10.7%), a linear control would trivially lose and the
comparison would be meaningless, so the control is **non-linear by mandate**:
`Linear(4,2,bias=False) → tanh → Linear(2,4,bias=True) → tanh` (output in
[−1,1]⁴, matching the ⟨Z_q⟩ range) → the shared readout.

**Results (`scripts/50_classical_baselines.py`, R=45, fixed-test-set RMSE):**

| n | control (25p) | ridge | random forest | mean predictor |
|---:|---|---|---|---|
| 25 | 1.4575 | 1.3650 | 1.2769 | 1.2368 |
| 50 | 1.3087 | 1.2729 | 1.2563 | 1.2357 |
| 100 | 1.2284 | 1.2233 | 1.2187 | 1.2286 |
| 200 | 1.1926 | 1.2074 | 1.2006 | 1.2261 |
| 400 | 1.1559 | 1.1962 | 1.1827 | 1.2242 |
| 6452 | 1.1267 | 1.1847 | 1.0864 | 1.2223 |

The 25-parameter control is worse than the mean predictor at n=25 (extreme
scarcity — reported as-is, not hidden), crosses below it around n=100, and by
n≥400 **beats the linear ridge**, as expected from the non-linear signal. The
**D-071 validity gate** (control on folds 1,2,3 → fold 4, require RMSE ≤ 1.2142
ridge floor) **PASSES**: control 1.1419 ≤ 1.2142, and the ridge floor recomputed
on that split is exactly 1.2142 (reproducing the D-068 pre-registration). The
control is therefore adequately trained at the largest configuration and the
Phase-5 baselines are valid.

Also in this phase: PennyLane 0.45.1 + lightning 0.45.0 installed (pins bounded
per D-063), and the four D-042 parity suites **re-verified green** (1226 checks,
no rc=77 sentinel) so numpy_sim ↔ PennyLane parity is confirmed before any
hybrid training (`reports/d042_phase5_reverify/`).

No improvement may be attributed to the quantum layer if a larger parameter
count or a longer training budget could explain it. The hybrid arm is **not**
trained here and D-064's paired Wilcoxon test is **not** run (Phase 6); this
ordering is what guarantees neither arm's result can tune the other.

## Phase 6 — Hybrid model

**Entry gate (D-071): PASSED.** The training protocol for BOTH arms is frozen
(D-071) and pushed, and the Phase-5 classical baselines are reported. Phase 6
trains the **hybrid arm under the identical D-071 protocol** (same Adam/LR,
epoch budget, inner-val early stopping, per-subsample scaling, D-050 grid and
R=45 seeds — matched (k,r) so both arms see the same subsample and inner split,
only the init scheme differing), applies the **same validity gate** (hybrid on
folds 1,2,3 → fold 4, require RMSE ≤ 1.2142), and only then runs D-064's
**paired two-sided Wilcoxon signed-rank** test on the per-seed classical−hybrid
RMSE differences (with BH FDR across the n grid, Cohen's dz). Any configuration
whose arm fails the validity gate is declared INVALID, skipped, and reported —
never silently dropped. The classical control it is compared against is the
25-parameter tanh/tanh model already run in Phase 5. The hybrid circuit is
architecture F (n=4, L=2); the parameter match is 20+5 vs 20+5 = 25 per arm,
proven in D-071.

**Status: done (2026-12-16) — verdict MIXED.** The hybrid arm was trained under
the frozen D-071 protocol (matched (k,r) seeds / subsamples / inner splits /
optimizer / LR / epochs / early-stop; per-subsample scaling D-067b; a-priori-4
D-069) via an **owner-approved exact analytic adjoint gradient** fast path
(`src/hybrid/vectorized_circuit.py`, `src/hybrid/model.py`), parity-proven to the
frozen `ReferenceCircuit` and PennyLane (~6e-16) and to finite differences over
all 25 parameters (5.33e-11). The compute budget was estimated **before**
running: parameter-shift ≈ 40 h was reported, the owner chose the exact-adjoint
path (≈ 7 h), and **the protocol was not shortened**. The **D-071 validity gate
PASSES** for the hybrid (1.1477 ≤ 1.2142), so the arm is valid, not skipped.
The D-064 paired test was applied **verbatim** (no re-interpretation):

| n | median diff (classical − hybrid) [95% CI] | q(BH) | D-065 test-boot CI |
|---:|---|---|---|
| 25 | −0.8339 [−0.9465, −0.6357] | 5.1e-13 | [−0.894, −0.755] |
| 50 | −0.4264 [−0.5425, −0.3646] | 3.4e-13 | [−0.490, −0.384] |
| 100 | −0.2071 [−0.3551, −0.1504] | 2.8e-12 | [−0.245, −0.168] |
| 200 | −0.0770 [−0.1006, −0.0538] | 9.6e-08 | [−0.104, −0.056] |
| 400 | −0.0295 [−0.0425, −0.0184] | 9.6e-08 | [−0.049, −0.012] |
| 6452 | +0.0057 [+0.0047, +0.0078] | 2.0e-08 | [−0.009, +0.020] |

Significant in **both directions ⇒ MIXED**. The **classical control is
decisively better across the whole low-data grid n = 25…400** (the regime of
interest); the lone n = 6452 reversal is a **D-073 different-estimand** point
(whole pool, no subsample-draw variance) whose D-065 test-set bootstrap CI
straddles zero. The **D-072** matched small-angle-init control is also MIXED
(no small-n hybrid advantage to attribute), as are D-059, D-061, paired-t, BY.
The result is **conditional on the fixed test set (D-065), comparative /
per-parameter / low-data only (D-053, D-015)** — not a general quantum claim.
Artifacts: `reports/d071_hybrid_arm.*`, `reports/d064_paired_test.*`,
`reports/d071_hybrid_fold0_predictions.npz`; full regression suite 38/38.

**Sensitivity sub-phase (2026-12-17, owner-approved; verdict UNCHANGED).** An
observed-not-pre-registered confound (D-073(c)) showed the symmetric 3000-epoch
ceiling is asymmetric in effect — the hybrid is cut off far more than the
classical control. The owner approved pre-registered retraining sensitivities on
the **low grid n = 25…400, R=45** (≈85% of compute is at n=6452 while the claim
is low-data), each varying one D-071 knob. **All five → FAVORS_CLASSICAL.** The
decisive one, **epochs = 5000**, largely relieves the ceiling (hybrid
ceiling-hits collapse 3/5/10/15/22 → 1/1/2/3/3 per 45) yet the hybrid **still
loses at every n by the same margins** — the confound does not rescue it. Quantum
init {0.005, 0.02} → no material change; LR {1e-3, 3e-3} → strictly worse
(one-directional, as noted). **n=6452 @ 5000 deliberately NOT run** (~10 h,
D-073 different estimand, effect within test-set noise, D-065 CI straddles zero).
Integrity guard: `primary_classical` reproduces committed classical RMSEs to
0.0. Artifacts: `reports/d064_sensitivities.{json,md,manifest.sha256}`,
`scripts/53_sensitivity_runs.py` + `scripts/test_sensitivity_runs.py` (36/36).
These **inform interpretation only — the D-064 primary verdict stays MIXED.**

_The pseudocode and defaults below are the earlier (6-qubit) plan text, kept for
history (D-035). The arm actually run is architecture F at n=4, L=2, 25 params,
as frozen in D-071 — see the status block above and `reports/d071_*`._

```
input → Linear(d, 256) + ReLU + Dropout(0.2)
      → Linear(256, 64) + ReLU
      → Linear(64, n_qubits) → tanh × π/2
      → quantum circuit  (architecture F, below)
      → ⟨Z_q⟩ for EVERY qubit q          <- full vector, not one observable
      → Linear(n_qubits, 1)
```

**Quantum circuit — architecture F, fixed by Phase 8B (D-022):**

```
for l in range(n_layers):
    RY(x_q) on every qubit q                    # re-uploaded every layer
    if l < n_layers - 1:
        Rot(φ, θ, ω) on every qubit q           # full 3-parameter rotation
        CNOT(q, (q+1) % n) for q = 0..n-1       # fixed range-1 ring
    else:                                        # FINAL layer
        RZ(φ) then RY(θ) on every qubit q       # NO trailing RZ(ω)
        # no entangling gates after this point
measure ⟨Z_q⟩ for every q
```

Defaults: 6 qubits (4 as comparison), **depth 2** (depth 3–4 only as a
labelled ablation — see D-029), Huber loss, mini-batches,
early stopping, fixed seeds, separate classical (1e-3) and quantum (5e-3)
learning rates, `0.01·randn` initialization — starting points, not optima.

**Trainable quantum parameters: `3·n·(L−1) + 2·n`.** At n = 6, depth 4 that
is **66**, not 72; at depth 2 it is **30**. None are structurally inert.

**But 66 is the QUANTUM BLOCK only (D-027).** End-to-end the model has
~592,655 trainable parameters at D=200 descriptors, of which the encoder is
99.989%. Never quote 66 as the model's size. Phase 5 therefore uses the
**matched-block** protocol as primary (D-028): identical encoder and readout
in both arms, with the quantum block replaced by an exact 66-parameter
classical block, `Linear(6,5,bias=False)+Linear(5,6,bias=True)`.

> **Annotation — D-067 (2026-12-16) supersedes the trainable-encoder plan.**
> The "encoder is 99.989%" figure and the `Linear(d,256)→…→Linear(64,n_qubits)`
> stack in the Phase-6 diagram below describe the *old* trainable-encoder design.
> D-067 replaces that encoder with a **fixed, data-independent projection**
> 2265 → d = 4 (0 trainable parameters, shared identically by both arms), so the
> encoder no longer dominates and the matched-block comparison is on the
> **trainable head only** (quantum circuit + readout, 25 params for architecture
> F n=4/L=2, vs a parameter-matched classical head). Full accounting is reported
> as a sensitivity: the fixed projection carries 9060 untrained numbers (both
> arms), the quantum block is 80% of the trainable head and ~0.22% of all stored
> numbers — and, as before, neither 20 nor 25 is quoted as "the model size". The
> project tests **H2** (data-learned parameters come only from the n training
> compounds); **H1** (pool-learned representation) is out of scope. See
> `reports/d067_representation_protocol.json` and D-067 in SCIENTIFIC_DECISIONS.

**Three Phase 8B corrections to the earlier plan** (see
`reports/phase8b_architecture_audit.md`):
- The final layer's `RZ(ω)` is **exactly unobservable** in every CNOT variant
  — with or without a final ring — because CNOT is Clifford and an all-Z
  measurement stays diagonal. It is removed. Expressivity cost: exactly zero.
- The final entangling ring is still omitted, but **not** for the reason
  Phase 8 gave. That reason (a dead parameter at depth 1) was an artifact of
  measuring `⟨Z₀⟩` alone and does not exist under the real readout. The ring
  is omitted because doing so raises gradient variance 2–10× at depth 1–2 and
  saves `n` two-qubit gates.
- Entanglement must **never** be disabled by passing a range divisible by
  `n_qubits`: PennyLane rejects it. Use the explicit `entangle_final_layer`
  flag.

Use `lightning.qubit` where available, documented fallback to `default.qubit`.
**Before training, cross-check the PennyLane circuit against
`src/quantum/numpy_sim.py`** on identical weights and inputs; agreement to
~1e-10 is the acceptance criterion. Investigate layerwise training only after
a stable standard procedure exists.

## Phase 7 — Compression ablations

Three independently evaluated conditions on identical folds: (A) trainable
task-optimized bottleneck, (B) PCA, (C) autoencoder. Unsupervised
preprocessing fitted on training data only; the pretraining set documented;
retained variance reported. **Method A is not assumed to win** — the point is
to find out whether task-specific compression beats variance-preserving or
unsupervised compression here.

## Phase 8 / 8B — Diagnostics ◐ 8 partial, 8B done

Done: gradient-variance sweep over qubits × depth × observable × init, with
a verified structural-zero finding and its fix. See
`reports/gradient_diagnostics.md`.

**Phase 8B (done)** re-measured with the real full readout and found that
Phase 8's headline result did not survive: the depth-1 "dead parameter" was
a proxy artifact (D-016). A genuine inert parameter group was found instead
— the final layer's `ω` (D-017). Six architectures were compared as a
controlled 2x3 factorial. See `reports/phase8b_architecture_audit.md`.

PennyLane numerical parity is CONFIRMED within the narrow D-042 scope
(statevector simulators, the recorded configurations): parameter-shift
gradients in `reports/phase9b_d023/`, and `backprop` on `default.qubit` plus
`adjoint` on `lightning.qubit` in `reports/d042_training_diff/`. For the same
two pairs, the gradient of a synthetic full-batch MSE loss (circuit, linear
readout and loss) also matches a NumPy chain rule and finite differences. It
was checked for architecture F, n = 4, L = 2, at five fixed parameter points
(`reports/d042_full_mse_gradient/`). These are numerical-parity results only,
not hardware, model-performance or quantum-advantage results.

Optimizer trajectory, narrow synthetic scope (D-043):
`qml.GradientDescentOptimizer` was checked for the same two pairs:
- Configuration: architecture F, n = 4, L = 2, one fixed six-sample synthetic
  batch, two parameter points.
- Optimizer: 8 steps at step size 1e-3, over the 25-coordinate vector, with
  the four unused ω slots masked (D-017).
- Result: every update, and the whole trajectory, matches an independent
  NumPy gradient-descent reference (154/154; `reports/d043_optimizer_trajectory/`).

This is update and trajectory mechanics only. It is not training, convergence
or model quality.

Remaining:
- no full hybrid-model training. Phase 6 is not started; no encoder,
  Torch/`TorchLayer`, native batching, n = 6 or depth-4 configuration has
  been run through an optimizer;
- the circuit Jacobian was evaluated at two fixed weight points;
- the full-MSE gradient was checked at five fixed parameter points;
- shot-noise and hardware-noise conditions remain untested.

D-005 remains OPEN.

Language discipline: distinguish theoretical expectation, numerical
observation, and supported conclusion. Never claim barren plateaus were
"eliminated" because a 6-qubit model trained.

## Phase 9 — Evaluation

RMSE, MAE, R², Pearson, Spearman. Optional ranking metrics (ROC-AUC, PR-AUC,
EF@5%) with the pIC50 ≥ 7 threshold treated as an **explicit analysis choice,
not a biological fact**.

Identical folds across models; mean ± SD; confidence intervals. Paired tests
only where their assumptions hold — and cross-validation folds are correlated,
so that limitation is discussed rather than ignored. Y-randomization as a
negative control. Learning curves at 10/25/50/75/100% of training data: the
central comparison is whether any advantage survives in the low-data regime.

Every number must come from a real run.

## Phase 10 — NDM-1 transfer

NDM-1 retrieved and preprocessed independently, kept external to KPC-2
training. Check endpoint compatibility; compare structural and assay
distributions; evaluate zero-shot transfer before any fine-tuning. A poor
result is a meaningful finding about cross-family generalization, to be
reported as such. KPC-2 and NDM-1 activities are never presented as
interchangeable.

## Phase 11 — Hardware (optional)

Train on simulator, freeze parameters, run inference on a documented
representative subset. Compare ideal simulation, noise simulation and real
device. Record device metadata, calibration, transpiled depth, two-qubit gate
counts, shot counts; compare mitigated vs unmitigated.

Verify the current IBM Quantum API against its documentation first — do not
assume an older backend or class still exists. **Credentials via environment
variable only; never in source, never committed.** If hardware is
unavailable, a documented noise simulation is the substitute.

The most defensible hardware claim is about **rank preservation** (Spearman
between ideal and device predictions), not absolute accuracy.

## Phase 12 — Candidate prioritization (optional)

Only after the model passes Phase 9. SELFIES-based generation, validity
checks, Lipinski/Veber, PAINS, synthetic accessibility, novelty against public
databases, applicability-domain analysis, uncertainty-aware ranking. Docking
as orthogonal validation; the PDB structure chosen and verified by hand, not
from a remembered ID.

Outputs are described as "computationally prioritized candidates for
experimental evaluation" — never as drugs, hits, or validated inhibitors.
