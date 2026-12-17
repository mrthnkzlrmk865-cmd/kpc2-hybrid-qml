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

**The pre-registered research question has been answered. See
[`docs/RESULTS.md`](docs/RESULTS.md) for the consolidated results.** In one
line, narrowly scoped (D-053 comparative-only, D-065 conditional-on-the-fixed
-test-set, D-015 no quantum-advantage claim): under this frozen protocol, this
deliberately compact a-priori representation, this ansatz, this target and this
single fixed test set, the compact hybrid model showed **no per-trainable
-parameter advantage** over a parameter-matched classical control in the
low-data regime — the n=4 primary verdict is **MIXED** and the n=8 extension
(D-074) is **FAVORS_CLASSICAL**. This is a methods result, not a statement
about QML in general, about the original disease target, or about quantum
advantage.

Entirely computational, on public data. Both project gates are now decided:
D-023 (PennyLane numerical parity) is CONFIRMED within a narrow scope, and
D-005 (is there enough KPC-2 data?) is **CLOSED — NEGATIVE**.

| Gate | Status | Meaning |
|---|---|---|
| **D-005** — is there enough KPC-2 data? | **CLOSED — NEGATIVE** (D-045, 2026-12-15) | ChEMBL_37 was retrieved (provenance committed): **5** unique usable IC50 compounds and **2** Ki (both already in the IC50 set; 5 distinct compounds across both endpoints). Even the optimistic mass-unit upper bound (D-044) is 15. All are in the `< 150` band, so single-target KPC-2 modelling is **not defensible**. This is a data-*format* and data-*quantity* result, **not** evidence the compounds are inactive. |
| **D-023** — PennyLane numerical parity | **CONFIRMED (narrow scope)**, D-042; technical classification **PASS WITH CAVEATS** | Numerical parity between the NumPy reference circuit and the PennyLane implementation on statevector simulators, under the recorded configurations only. The evidence is in this repository under `reports/phase9b_d023/`. It is not a hardware, model-performance or quantum-advantage result. |

**D-005 is closed negative (D-045).** No single-target KPC-2 feature
extraction, training or modelling will proceed on *that* dataset; the KPC-2
insufficiency stays as a documented, reproducible negative result.

**Scope is settled (D-047, CLOSED).** The owner confirmed **Formulation A**:
the project stays small-molecule KPC-2 inhibitor activity **prediction**
(QSAR). It is **not** a protein-design project; the "protein design" phrase
referred to **visualization** (structure/simulation figures), governed now by
the figure policy **D-048** (protein images are contextual illustration only,
never a model input/output, never implying structure-based or wet-lab work).

**The method is exercised on a pre-registered benchmark (D-049/D-050/D-056).**
Since KPC-2 is too small, a separate, data-rich target is selected by a rule
written and committed *before* any count was queried
(`scripts/05_benchmark_select.py`: highest unique usable IC50 count among
qualifiers; tie → lowest ChEMBL id; no substitution). The low-data hypothesis is
then tested by **subsampling** that benchmark (D-050), not by using a tiny set.
These results are a **methods benchmark**, never presented as a KPC-2 result.
Nothing here is a model-performance or quantum-advantage result (D-015).

**Phase 1.7 — serine β-lactamase benchmark not feasible.** A pre-registered
two-step escalation (endpoint pooling rejected; IC50 stays primary, D-006).
Step 1 (**D-051**) expanded the candidate pool mechanically to **28** reviewed
single-protein serine β-lactamases: **0 qualified** at ≥ 300 (max AmpC
*E. coli* 199). Step 2 (**D-052**) re-derived the threshold from the D-050
protocol alone.

**Phase 1.8 — D-052 derivation bug fixed; benchmark scope made mechanism-neutral;
Phase 2+ unblocked.**
- **D-054** corrects a bug in `scripts/06_design_threshold.py` (a count of
  paired *repeats* was mislabelled as test-set *compounds*, and `n_repeats` was
  never used). The corrected derivation keeps every pre-registered statistic
  unchanged and reports three separate quantities: required repeats **R = 42**
  (a compute cost, excluded from the threshold), test set **97** (a pre-specified
  precision criterion), training pool **200**; **threshold = 297**. The fix
  *raised* the threshold (242 → 297), so applied to the 28-target pool it still
  gives **0/28** (max 199; the training pool alone, 200, already exceeds 199):
  the β-lactamase benchmark search **STOPs**. Test 70/70; the script stays blind
  to real counts. **D-055** records that D-050's "10 repeats" is a
  dataset-independent design flaw (only dz ≈ 1.02 detectable); R = 42 is required.
- **D-056** (owner decision): the hypothesis is about the **method**, so the
  primary benchmark need not be a β-lactamase. A candidate set of four recognized
  single-protein IC50 QSAR/ML benchmarks (identity confirmed count-blind, pushed
  *before* counting) was evaluated by the unchanged audit + selection at ≥ 297.
  All four qualified; the deterministic highest-count choice is **human BACE-1
  (`CHEMBL4822`), 8066 unique usable IC50 compounds** — the primary methods
  benchmark for the D-050 curve (25…400, R = 42). AmpC *E. coli* (199) is kept
  only as an **exploratory, low-power** secondary replication (D-053). The KPC-2
  (D-045) and 28-pool (D-051/D-054) negatives stand and remain reportable.

**Phase 1.9 — BACE-1 characterized; Phase 2 dataset-construction gate passed.**
Before building the dataset, the benchmark was characterized against metrics and
decision rules **pre-registered before any value was seen** (D-058; rules in
`reports/d058_characterization_prereg.json`, applied mechanically by
`scripts/07_characterize_benchmark.py`; results in
`reports/d058_bace1_characterization.{md,json}` + figures). Findings (8066
compounds): **2953** Murcko scaffolds, largest family only **1.5%** → random
subsampling within the scaffold split is adequate (no chemotype dominance);
replicate-spread median **0.21** log and flagged-compound (583) spread median
**1.39** log (< 2.0) → the 583 flagged stay in the **primary** set under D-009
median aggregation, with a sensitivity analysis excluding them (**D-059**);
cross-assay |ΔpIC50| median **0.20** log over 3214 shared compounds → assay
heterogeneity is a **documented limitation**, not a stratification trigger
(**D-060**); censoring **5.1%** (negligible); **128 activity-cliff** pairs (2.7%
of compounds) → recorded as an RMSE/R² caveat; years 2002–2025, no single-year
dominance. A repository **size guard** (**D-057**) was added (committed-raw
policy and history unchanged). Phase 2 may now begin on BACE-1.

**Phases 2–4 — dataset, features, fixed split built; metric & statistic FROZEN
before any training (D-064).** Per D-050 item 6 the comparison was frozen before
a single model was trained: **primary metric** RMSE on the pIC50 scale over the
**fixed** test set (R²/MAE secondary); **comparison** the paired difference
RMSE_classical − RMSE_hybrid per seed; **R = 42** repeats (D-055), n-grid
25/50/100/200/400/max; **primary statistic** two-sided Wilcoxon signed-rank with
Benjamini–Hochberg FDR across the grid (BY sensitivity); **effect size** Cohen's
dz + 95% CI reported at every n; and an explicit, non-re-interpretable success
criterion (SUPPORTS / FAVORS_classical / INCONCLUSIVE-null / MIXED) — all
comparative only (D-053), with the null a valid result (D-015). The freeze is in
`reports/d064_metric_freeze.json`. The owner's D-061 (mandatory cross-assay
exclusion sensitivity + a lesson on median-blind rules), D-062 (secondary loose
activity-cliff definition) and D-063 (pin matplotlib) were recorded first.
Then, in separate commits: `scripts/20_build_dataset.py` →
`data/processed/bace1_dataset.csv` (8066 compounds, median pIC50; 583
high-spread and 517 cross-assay compounds kept in the primary set, marked for
sensitivity); `scripts/21_activity_cliffs_secondary.py` shows the secondary cliff
definition **strengthens** the caveat (128 → 1723 pairs); `scripts/30_featurize.py`
→ ECFP4 (2048-bit) ⊕ RDKit descriptors with a **measured D = 217** (total dim
2265); and `scripts/40_split.py` materializes the fixed test set (**1614
compounds**, scaffold leakage **NONE**). No model has been trained. Four new
synthetic test suites pass (11 + 7 + 20 + 14 checks); the frozen contracts are
untouched.

**Phase 3 (cont.) — representation protocol frozen; D-037 RESOLVED (D-067);
estimand clarified (D-065); R = 45 (D-066).** Before any training run the
representation was frozen so the comparison is honest. **D-067** resolves the
long-open **D-037** encoder-size risk: rather than a trainable ~9000-parameter
encoder that would dwarf architecture F's 25 trainable head parameters (and,
if fit on the pool, collapse the low-data regime), the 2265-dim features are
reduced to **d = 4** by a **fixed, data-independent** Gaussian random projection
(`scripts/31_reduce_representation.py`, seed 20260118, **0 trainable
parameters**, fit to no data). d = 4 is dictated by architecture F (n = 4
qubits, one feature per qubit), so no trainable encoder sits between the
projection and the circuit; descriptor scaling/imputation are fit **within each
training subsample only** (Phase 5). The quantum head is compared against a
**parameter-matched classical head on the same fixed representation**; the
project tests **H2** (all data-learned parameters come only from the n training
compounds), with **H1** (a pool-learned representation) declared out of scope.
**D-065** records that the primary inference is **conditional on the fixed test
set** (it does not generalize to new molecules) and adds a mandatory test-set
bootstrap sensitivity; **D-066** raises the repeat count to **R = 45** so the
Wilcoxon primary test carries the power the t-based derivation targeted. Still
no model trained; test 19/19; full suite green.

**Phase 4 — representation signal gate (D-068); D-067(a) superseded (D-069);
larger-n option (D-070).** A cheap, pre-registered **representation diagnostic**
(not a hypothesis test) was added as a mandatory go/no-go before any expensive
experiment: on the training pool only (train = folds 1,2,3, validation = fold 4,
**fold 0 never used**), a candidate representation must let the better of
ridge/random-forest beat the mean predictor by ≥ 5% validation RMSE. It was first
**independently reproduced** that the D-067(a) fixed **random projection is no
better than the mean** (RF 1.2078 vs mean 1.2333 — 2.1%, **FAILS** the gate).
**D-069** therefore supersedes *only* item (a) of D-067: the reduction is now an
**a-priori, convention-chosen, data-independent** descriptor subset
{MolWt, MolLogP, TPSA, NumHDonors} (Lipinski Ro5 + Veber; d = 4 = architecture
F's n = 4; 0 trainable parameters), which **PASSES** the gate (RF 1.1015 vs mean
1.2333 — **10.68%**); D-067 items (b)–(e) are unchanged. The random-projection
script and artifact are kept as a historical record of the rejected method.
**D-070** pre-registers (but does **not** implement) raising n to 8/16 with a
larger a-priori set if ever needed — gated behind owner approval because it
changes the frozen architecture and worsens the barren plateau (variance ~2⁻ⁿ).
No hypothesis test was run; hybrid/classical controls are not trained; D-064's
primary metric/test/success criterion are unchanged. New test 17/17; full suite
green. **Phase 5 may now begin on the gate-passing representation.**

**Phase 5 — training protocol frozen for both arms (D-071); PennyLane parity
re-verified; classical baselines run.** The training protocol was **frozen for
BOTH arms before either was trained** (D-071, `reports/d071_training_protocol.json`)
and the freeze was **pushed before the first run**, so one arm's result cannot
tune the other's protocol. The parameter match at n=4 is **proven, not assumed**
(verified from `src/quantum/numpy_sim.py`): quantum block 20 + shared readout 5
= classical block 20 + shared readout 5 = **25 per arm** (the 4 final-layer ω are
identically inert, D-017/D-018; D-038 is annotated SUPERSEDED-for-n=4). Because
the a-priori-4 signal is non-linear (D-068), the classical control is non-linear
by mandate: `Linear(4,2,no-bias)→tanh→Linear(2,4)→tanh` (output in [−1,1]⁴,
matching ⟨Z_q⟩) → the shared readout. PennyLane 0.45.1 + lightning 0.45.0 were
installed (pins bounded per D-063) and the four D-042 parity suites **re-verified
green** (1226 checks, no rc=77 sentinel; `reports/d042_phase5_reverify/`). The
control + Ridge/RF/mean references were run under the frozen protocol (D-050 grid,
R=45, subsampling the training pool only, per-subsample scaling, evaluating on the
fixed test set fold 0 — never used for selection): the 25-param control is worse
than the mean at n=25 (extreme scarcity, reported as-is), crosses below it ~n=100,
and **beats the linear ridge by n≥400** (e.g. n=6452: control 1.1267 vs ridge
1.1847). The **D-071 validity gate PASSES** (control 1.1419 ≤ 1.2142 ridge floor).
The new control test passes 26/26 (analytic gradient == finite differences to
1e-10). **The hybrid arm is NOT trained and D-064's paired Wilcoxon test is NOT
run here — that is Phase 6.** Results: `reports/d071_classical_baselines.*`.

**Phase 6 — hybrid arm trained and the D-064 paired test run: verdict MIXED.**
The hybrid arm (architecture F: 20 circuit + 5 shared readout = 25 trainable)
was trained under the **frozen D-071 protocol** — same (k,r) seeds, subsamples,
inner splits, optimizer/LR/epochs/early-stop as the classical control — using an
**owner-approved exact adjoint gradient** fast path that is parity-proven to the
frozen reference and to PennyLane (~6e-16; FD 5.3e-11). The compute budget was
estimated first; the parameter-shift path (~40 h) was reported and the owner
chose the exact-adjoint path (~7 h) rather than shortening the protocol. The
**D-071 validity gate passes for the hybrid too** (1.1477 ≤ 1.2142). The D-064
paired test was then applied **verbatim** (two-sided Wilcoxon per n, BH FDR
α=0.05, Cohen's dz + CI, median diff + bootstrap CI, D-065 test-set bootstrap):
the **verdict is MIXED**. Across the entire low-data grid n = 25…400 — the
regime the study is about — the **parameter-matched classical control is
decisively better** (large negative effect sizes, q ≪ 0.05, D-065 bootstrap CIs
entirely below zero); at n = 6452 the hybrid is better by only +0.0057 RMSE,
which per **D-073** is a *different estimand* (whole pool, no subsample-draw
variance) and whose D-065 test-set bootstrap CI straddles zero, so it is not
robust. The **D-072** matched small-angle-init control is also MIXED, so there is
no small-n hybrid advantage to attribute to anything. Cheap sensitivities
(D-059, D-061, D-072, paired-t, BY) are all MIXED. This is a **conditional
(D-065), comparative, per-parameter, low-data** result (D-053, D-015) for this
architecture pair / representation / target — **not** a quantum-advantage or
quantum-disadvantage claim in general.
Results: `reports/d071_hybrid_arm.*`, `reports/d064_paired_test.*`.

**Sensitivity sub-phase (owner-approved; verdict UNCHANGED).** An
observed-not-pre-registered confound (**D-073(c)**) showed the symmetric
3000-epoch ceiling is asymmetric in effect — the hybrid is cut off far more
than the classical control. With owner approval the pre-registered retraining
sensitivities were run on the **low grid n = 25…400, R = 45** (≈85% of compute
is at n=6452 while the claim is low-data), each varying one D-071 knob. **All
five → FAVORS_CLASSICAL.** The decisive **epochs = 5000** run largely relieves
the confound (hybrid ceiling-hits collapse 3/5/10/15/22 → 1/1/2/3/3 per 45) yet
the hybrid **still loses at every n by the same margins** — the epoch ceiling
does not explain the low-data classical advantage. Quantum init {0.005, 0.02}:
no material change. LR {1e-3, 3e-3}: strictly worse (one-directional, as noted).
**n = 6452 @ 5000 epochs deliberately NOT run** (~10 h; a D-073 different
estimand; effect inside test-set noise; D-065 CI straddles zero). These
**inform interpretation only — the D-064 primary verdict stays MIXED.**
Results: `reports/d064_sensitivities.{json,md,manifest.sha256}`.

**Phase 7 — n=8 extension (D-074) and results write-up.** A **new,
owner-approved, pre-registered** decision (**D-074** — explicitly *not* a
triggered D-070; the D-068 gate passed comfortably, not narrowly) re-ran the
entire frozen protocol at **n = 8 qubits / 8 a-priori descriptors** to close the
objection that the hybrid lost only because 4 descriptors were a bottleneck. The
n=8 parameter match was **re-derived from source** (hybrid 40 circuit + 9 readout
= classical 40 + 9 = **49 == 49**); the D-068 representation gate was re-applied
to the 8-descriptor representation (**PASS**, 16.66% RF reduction); and D-071 /
D-064 / D-065 / D-066 were held **exactly** (same seeds, low grid n=25…400, R=45,
max_epochs=5000, per-subsample scaling). Both validity gates pass (floor =
a-priori-8 ridge 1.1659; hybrid gate 1.1200, classical 1.1045). **Verdict:
FAVORS_CLASSICAL** — the classical control is better at every n, the gap narrows
with n but never reverses, and ceiling-hit rates are low (hybrid 0–2/45), so
non-convergence does not explain it. **n = 6452 was deliberately NOT run**, and
**the n=4 primary verdict (MIXED) is unchanged** — the extension is additive,
not retroactively mixed into the primary (D-074). The consolidated three
findings (two negative feasibility results, the method/diagnostic contribution,
and the hybrid-vs-classical comparison) are written up in
[`docs/RESULTS.md`](docs/RESULTS.md), with learning-curve figures (n=4 and n=8
arms, the paired difference with 95% CI, and the classical references) in
`reports/figures/d074_fig*` (generated by `scripts/62_results_figures.py`,
every value read from the artifacts, provenance + SHA-256 manifest alongside).
Results: `reports/d074_prereg.json`, `reports/d074_representation_gate.*`,
`reports/d074_n8_extension.*`.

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
docs/     RESULTS.md (consolidated three findings), PROJECT_PLAN,
          SCIENTIFIC_DECISIONS (incl. D-041), RESEARCH_LOG (incl. Session 5),
          DATA_DICTIONARY, LOCAL_EXECUTION_GUIDE,
          README.handoff_original.md (the original handoff README, verbatim)
src/      chembl/ preprocess/ quantum/  (reference + PennyLane circuits, numpy sim)
scripts/  preflight, data-retrieval (gated), diagnostics, tests incl.
          test_pennylane_parity.py (the corrected D-023 parity test)
reports/  generated Phase 5/6/7/8/8B/9A results, audit tables, figures,
          provenance (incl. d064_paired_test.*, d064_sensitivities.*,
          d074_prereg.json, d074_representation_gate.*, d074_n8_extension.*)
data/     raw/ ChEMBL_37 KPC-2 IC50 + Ki retrievals with provenance sidecars
          (D-045; KPC-2 itself has no model-ready dataset — D-005 closed
          negative). processed/ the BENCHMARK (BACE-1) Phase 2-4 artifacts:
          bace1_dataset.csv, bace1_features_*.{npz,npy}, bace1_split.json,
          bace1_representation_apriori4.npy (D-069 frozen representation),
          bace1_projection_2265to4.npz (D-067a random projection, rejected by
          the D-068 gate, kept as a historical record), each with a SHA-256
          manifest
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
