# Research log

Append-only. Newest entry first. Every entry states what was attempted, what
the evidence was, and what remains unknown.

---

## 2026-12-17 — Phase 8 — results-document completion (closing phase): **no new experiment, no verdict change; three clarifications + learning-curve figures**

**What was attempted.** Close three small gaps in the results document and
finish the project. Explicitly **no model trained, no decision made, no verdict
changed** (D-064 stays MIXED, D-074 stays FAVORS_CLASSICAL). Commit order
A (RESULTS.md fixes) → B (figures) → C (docs); PR opened, not merged.

**(1) n=6452 bootstrap statement made precise (commit A).** `RESULTS.md` §3a
previously said the only point where the hybrid leads "straddles the boundary".
Replaced with the actual number read from `reports/d064_paired_test.json`
(`d065_test_set_bootstrap.per_n`): the test-set bootstrap (B=1000) 95% CI for the
median difference at n=6452 is **[−0.0085, +0.0204]** (mean +0.0060) — it
**includes zero**, so resampling the fixed test set can flip the sign of the
hybrid's only lead. Vague phrasing at the one favourable point invited doubt; the
interval removes it.

**(2) "The classical control is not a strawman" section added (commit A, §3e).**
From `reports/d071_classical_baselines.json` `aggregates`, **independently
re-derived from the raw per-repeat `rows`** (max difference 4.9e-05): at **n=200
and n=400 the 25-parameter matched control has the lowest fixed-test-set RMSE of
all four models**, beating unconstrained Random Forest and Ridge — so the hybrid
loses, in the low-data band, to the strongest classical model tested, not a weak
one. Reported without selective quotation: the control is **worse than the mean**
at n=25/50 (over-fitting 20–40 points) and the **Random Forest beats it at
n=6452** (1.0864 vs 1.1267). A re-presentation of the frozen Phase-5 baselines
(D-071), not a new result.

**(3) Learning-curve figures (commit B).** `scripts/62_results_figures.py` (a new
script; 60/61 were taken) plots already-committed results into `reports/figures/`
— D-048 category "simulation figures = real results": Fig 1 (n=4 arms, MIXED),
Fig 2 (n=8 arms, FAVORS_CLASSICAL), Fig 3 (paired diff classical−hybrid with 95%
bootstrap CI + zero line, n=4 and n=8 — both below zero across the low grid, only
n=4/n=6452 reaches zero), Fig 4 (n=4 control vs unconstrained ridge/RF/mean).
Every value is read from the artifacts; bands on Fig 1/2/4 are mean ± 1.96·SEM
over R=45, Fig 3 uses the artifacts' own 95% bootstrap CI; each caption states
what the figure is and is **not** (D-053/D-065/D-015) and carries a provenance
footer; a SHA-256 manifest over inputs + outputs is written and verified
consistent. Synthetic regression test `scripts/test_results_figures.py` (13/13)
covers the data-prep helpers and a PNG render smoke test. `RESULTS.md` gains a
"Figures" section referencing all four.

**Evidence / verification.** All numbers trace to `reports/d064_paired_test.json`,
`reports/d071_classical_baselines.json`, `reports/d071_hybrid_arm.json`,
`reports/d074_n8_extension.json`; the baseline table and the figure bands were
recomputed by independent code before being written; manifest consistent; run
under `OMP_NUM_THREADS=1`. No history rewritten, no force-push; decisions
annotated, not rewritten (D-035).

**What remains unknown.** Unchanged from Phase 7 — the conditioned scope
(conditional on one fixed test set, D-065; comparative, D-053; null valid,
D-015). This phase adds presentation, not knowledge.

---

## 2026-12-17 — Phase 7 — n=8 extension (D-074) and results write-up: **the n=8 extension is FAVORS_CLASSICAL; the n=4 primary (MIXED) is unchanged**

**What was attempted.** Two things, in strict commit order (A pre-reg → push →
B run → C `RESULTS.md` → D docs), PR opened but not merged, per the owner's
Phase-7 brief. (1) A **new, owner-approved, pre-registered** decision **D-074**
to extend the hybrid-vs-classical comparison to **n=8 qubits / 8 a-priori
descriptors**, to close the objection that the hybrid lost only because 4
descriptors were a bottleneck. It is labelled explicitly as a NEW decision, not
a triggered D-070 (the D-068 gate passed comfortably — a-priori-4 reduction
10.68%, not a narrow pass). (2) The consolidated results write-up `docs/RESULTS.md`.

**What was frozen before running (D-074 pre-registration, `reports/d074_prereg.json`).**
The n=8 parameter match was **re-derived from source and verified, not assumed**:
hybrid 3nL−n circuit + (n+1) readout = 40 + 9 = **49**; matched classical block
2nh + n with hidden width h=(3L−2)/2=**2** (forced by equating totals, not chosen
for performance) + (n+1) readout = 40 + 9 = **49**; **49 == 49** (n=4 reproduces
25 as a sanity check). The 8 descriptors are the existing 4 {MolWt, MolLogP,
TPSA, NumHDonors} plus {NumHAcceptors, NumRotatableBonds, NumAromaticRings,
FractionCSP3}. The D-068 representation gate was re-applied to the 8-descriptor
representation (`scripts/60_d074_representation_gate.py`, importing the frozen
gate logic from `scripts/32_representation_gate.py`): **PASS**, best RF 1.0278 vs
mean 1.2333 = **16.66%** reduction; a-priori-4 reference reproduced exactly
(ridge 1.2142 = D-071 floor; RF 1.1015), cross-validating the frozen gate. The
rest of D-071 was held EXACTLY (same D-066 (k,r) seeds as the n=4 primary, low
grid n=25…400, R=45, same optimizer/LR, **max_epochs=5000** = the D-073(c)
confound-relieved setting, per-subsample scaling D-067b); the validity floor =
a-priori-8 ridge RMSE **1.1659** (same construction as D-071's 1.2142, not a
relaxation). The fast path was parity-checked at n=8 to machine precision
against the reference circuit and PennyLane before use
(`scripts/test_hybrid_vectorized_parity_n8.py`, 8/8).

**Evidence (run: `scripts/61_n8_extension.py`; `reports/d074_n8_extension.*`).**
452 jobs (2 gates + 2 arms × 5 n × 45 repeats). Both validity gates pass: hybrid
gate 1.1200 (ran the full 5000 epochs, no early stop), classical gate 1.1045,
floor 1.1659. **D-064 success-criterion verdict: FAVORS_CLASSICAL.** The
classical control has lower fixed-test-set RMSE at every n (median diff −1.0993
at n=25 → −0.0646 at n=400; all q(BH) ≪ 0.05; all dz strongly negative; D-065
test-set bootstrap CIs exclude zero). The gap narrows with n but never reverses.
Ceiling-hit rates are low (hybrid 0–2/45, classical 0/45), so non-convergence
does NOT explain the result — the barren-plateau expectation (Var ~ 2^−n, n=8
gradients ~16× smaller than n=4) did not prevent the hybrid from meeting the
floor; it simply did not yield an advantage. Integrity guard: stored predictions
reproduce stored scalar RMSE to 0.0; SHA-256 manifest over outputs + inputs all
verified under `OMP_NUM_THREADS=1`.

**One engineering note (bit-identical, not a numerics change).** The n=8 hybrid
validity gate trains one model on 4839 compounds for up to 5000 epochs (~2.7
s/epoch), which exceeds a single compute window. A resumable fitter was added
(`_resumable_hybrid_fit` in `scripts/61_n8_extension.py`) that snapshots the
Adam state + params + patience counter + epoch index and resumes
**bit-identically** to a one-shot run — proven in `scripts/test_gate_resume.py`
(21/21: straight, paused-every-epoch, and early-stop paths all identical). No
pre-registered D-074/D-071 numerics changed; the gate ran across two windows and
produced the same result a single window would have.

**Framing (unchanged obligations).** The n=4 **primary verdict stays MIXED**
(`reports/d064_paired_test.*`); the extension is additive and is **not** mixed
back into the primary (D-074). The two verdicts differ only because n=6452 — the
one point where the n=4 hybrid edged ahead — was **deliberately not run** at n=8;
on the shared low grid both n=4 and n=8 favour the classical control. The claim
stays narrow: under this protocol, representation, architecture, target and
single fixed test set, the hybrid showed no per-parameter advantage in the
low-data regime (D-053 comparative-only, D-065 conditional, D-015 null valid).

**What remains unknown.** Everything outside the conditioned scope: a
pool-learned representation (H1, out of scope), generalization to new molecules
(the estimand is conditional on fold 0, D-065), n=6452 at n=8, larger qubit
counts, hardware/shot noise, and absolute predictive accuracy (the a-priori
representation is deliberately weak — a-priori-8 RF 1.0278 vs full-2265 RF
0.8406 — a limitation both arms carry equally, D-067a/D-053).

---

## 2026-12-17 — Phase 6 (sensitivity sub-phase) — owner-approved pre-registered retraining sensitivities on the low grid: **all five FAVORS_CLASSICAL; the epoch-ceiling confound does not rescue the hybrid**

**Status up front: the D-064 primary verdict stays MIXED.** These sensitivities
*inform interpretation only*. No result is re-interpreted, the frozen success
criterion is not relaxed, and D-071 / D-064 are unchanged
(`reports/d064_paired_test.*`).

**What prompted this (D-073(c), an OBSERVED confound, NOT pre-registered).** The
owner verified, and I independently reproduced against the committed arms, that
the frozen 3000-epoch ceiling (D-071) is symmetric *as a rule* but asymmetric
*in effect*: the hybrid needs ≈2–4× the classical's epochs and is cut off far
more often, while the classical control is essentially never cut off until
n=6452. Mean epochs / ceiling-hits per n (hybrid vs classical): 25 → 1135, 3/45
vs 559, 0/45; 50 → 1452, 5/45 vs 580, 0/45; 100 → 1765, 10/45 vs 582, 0/45;
200 → 2197, 15/45 vs 665, 0/45; 400 → 2617, 22/45 vs 708, 0/45; 6452 → 2985,
42/45 vs 1810, 13/45. Recorded as a confound (observed, post-hoc) in D-073(c) —
`docs/SCIENTIFIC_DECISIONS.md`, `reports/d072_d073_prereg.json` (commit F1,
`f12d60f`). The pre-registered LR sensitivity is one-directional (downward only),
so among pre-registered tools only the epoch sensitivity can probe the
under-training question directly.

**Owner-approved budget, run in order (commits F2 `80229c6` runner + synthetic
test; F3–F5 the grid; F6 this write-up).** Scope deliberately narrowed to the
**low grid n ∈ {25,50,100,200,400}, R=45** — ≈85% of the compute sits at n=6452
while the claim is about the low-data regime. This is a documented narrowing
*within a sensitivity's scope*, not the frozen primary. Each sensitivity varies
**one** knob from D-071; everything else frozen. Seeds, subsamples, inner
splits, scaling (D-067b), a-priori-4 (D-069) identical to the arms; k = index
into the full grid (k = 0…4), matching the primary. **Integrity guard:** the
`primary_classical` pairing baseline reproduces the committed Phase-5 classical
RMSEs to **0.0e+00** before any diff is formed. 2025 jobs total; runner
resumable + 2-worker parallel; all four input hashes and both output hashes
verified (`reports/d064_sensitivities.{json,md,manifest.sha256}`).

**Results — all five verdicts FAVORS_CLASSICAL on the low grid** (diff =
RMSE_classical − RMSE_hybrid; diff > 0 ⇒ hybrid better; every median < 0, every
q(BH) ≪ 0.05, every D-065 test-boot CI entirely below zero):

- **epochs = 5000 (the under-training probe).** This is the decisive one. Raising
  the ceiling from 3000 → 5000 **largely relieves the confound**: hybrid
  ceiling-hits collapse from 3/5/10/15/22 (per 45, at 3000) to **1/1/2/3/3**.
  And the hybrid **still loses at every n, by essentially the same margins** —
  median diff 25 → −0.7989, 50 → −0.4264, 100 → −0.2066, 200 → −0.0770,
  400 → −0.0316 (cf. primary −0.8339 / −0.4264 / −0.2071 / −0.0770 / −0.0295).
  **Removing the epoch-ceiling confound does not rescue the hybrid in the
  low-data regime.** (The hybrid no longer meaningfully binds at 5000, so this is
  not a "hybrid still cut off" caveat — it is trained-to-near-convergence and
  still behind.)
- **quantum init {0.005, 0.02}:** no material change — verdicts and margins
  track the primary (e.g. n=25 −0.834 / −0.834; n=400 −0.0295 / −0.0293). Init
  scale is not the lever.
- **LR {1e-3, 3e-3}:** strictly **worse** for the hybrid (e.g. n=400 median diff
  −0.871 at 1e-3, −0.227 at 3e-3; hybrid ceiling-hits balloon to 44–45/45 at
  1e-3), confirming the pre-registered LR sensitivity is one-directional —
  lowering LR cannot help. Reported for completeness, as approved.

**n=6452 @ 5000 epochs — DELIBERATELY NOT RUN.** Recorded rationale: ≈10 h; a
D-073 *different estimand* (whole pool, no subsample-draw variance); the primary
pool effect (+0.0057) is inside test-set noise and its D-065 bootstrap CI
straddles zero. Stated in the report and the PR.

**What this adds / what remains.** The low-data classical advantage is robust to
the one pre-registered knob that could have explained it away (epochs) and to
init scale, and only worsens under lower LR. The MIXED verdict is driven entirely
by the single different-estimand n=6452 point, which these low-grid sensitivities
do not and are not meant to touch. Still conditional on the fixed test set
(D-065), comparative / per-parameter / low-data only (D-053, D-015), and specific
to this architecture pair / representation / target.

---

## 2026-12-16 — Phase 6 — hybrid arm trained and the D-064 paired test run: **verdict MIXED** (classical wins the low-data grid; a different-estimand pool point goes the other way)

**Purpose.** PR #39 merged (main @ `98136b6`); the frozen D-071 protocol and
the D-064 metric/statistic/criterion were already in place from Phase 5. This
phase (a) pre-registers two owner findings that *sharpen interpretation without
changing the frozen protocol* (D-072, D-073); (b) estimates the compute budget
before running; (c) trains the hybrid arm under the frozen protocol; (d) runs
the D-064 paired test exactly as frozen; (e) documents. The result was **not**
known to any protocol or criterion choice — D-071 and D-064 were frozen and
pushed in Phase 5, before this arm existed.

**Pre-registration (commit A, `1216a7f`), written before any hybrid result.**
- **D-072** elevates the classical small-angle-init sensitivity (already in
  D-071) to a **primary confound control**, reported beside the primary at every
  n, with a pre-registered interpretation rule: *if a small-n hybrid advantage
  over the Glorot-init control disappears under matched small-angle init,
  attribute it to initialization scale, not the quantum feature map.*
- **D-073** records (does not correct) two estimand caveats: at n=25 the inner
  validation fold is 5 compounds (noisy early stopping; the paired test stays
  valid but the label is weak); at n=6452 the subsample is the **whole pool**
  (no subsample-draw variance — the 45 repeats vary only by init/inner-split
  seed, so this point measures optimizer/init variance, a **different estimand**
  from the low-data points).

**Compute budget → owner decision (commit B, `76e9ac9`).** A parameter-shift
hybrid grid was measured at ≈40 h on 2 cores — unreasonable. Per the standing
rule I **stopped and asked the owner rather than shortening epochs/repeats/grid.**
The owner approved an **exact analytic adjoint gradient** as the fast path. I
built a batch-vectorized architecture-F forward + exact adjoint Jacobian +
single-sweep reverse-mode VJP (`src/hybrid/vectorized_circuit.py`,
`src/hybrid/model.py`), and **re-proved parity**: forward vs the frozen
`ReferenceCircuit` (all 6 archs, ~5e-16) and vs PennyLane (arch F); adjoint ==
parameter-shift (~6e-16); VJP == cotangent·Jacobian (4.4e-16); full-MSE grad ==
finite-difference over all 25 params (5.33e-11). The VJP cut the grid to ~7 h;
the runner was made resumable + 2-worker parallel.

**Hybrid arm (commit C, `6fbd946`; float64 fix `9e95169`).** Trained under the
frozen D-071 protocol — same (k,r) seeds, subsamples, inner splits, optimizer /
LR / epochs / early-stop, per-subsample scaling (D-067b), a-priori-4 (D-069) —
on grid n = [25, 50, 100, 200, 400, 6452], R = 45. **D-071 validity gate applied
to the hybrid too: RMSE 1.1477 ≤ 1.2142 → PASS** (valid, not skipped).
Fixed-test (fold 0) RMSE, mean ± sd: 25 → 2.3877 ± 0.5962; 50 → 1.8215 ± 0.3128;
100 → 1.5249 ± 0.2505; 200 → 1.2963 ± 0.1284; 400 → 1.1891 ± 0.0331;
6452 → 1.1201 ± 0.0046. Per-compound fold-0 predictions stored at **float64** so
they reproduce the committed scalar RMSEs exactly (the paired test asserts this
to 1e-9; float32 storage missed by ~1e-7 and was corrected).

**Paired test — D-064, applied verbatim (commit D, `9948339`).** diff = RMSE_classical
− RMSE_hybrid (diff > 0 ⇒ hybrid better). Classical fold-0 predictions were
re-derived under the frozen protocol with identical seeds and verified
**bit-identical** to the committed baselines at every n.

| n | median diff [95% CI] | dz [95% CI] | q(BH) | D-065 test-boot CI |
|---:|---|---|---|---|
| 25 | −0.8339 [−0.9465, −0.6357] | −1.531 [−1.934, −1.287] | 5.1e-13 | [−0.894, −0.755] |
| 50 | −0.4264 [−0.5425, −0.3646] | −1.618 [−2.040, −1.363] | 3.4e-13 | [−0.490, −0.384] |
| 100 | −0.2071 [−0.3551, −0.1504] | −1.160 [−1.450, −0.971] | 2.8e-12 | [−0.245, −0.168] |
| 200 | −0.0770 [−0.1006, −0.0538] | −0.743 [−1.050, −0.550] | 9.6e-08 | [−0.104, −0.056] |
| 400 | −0.0295 [−0.0425, −0.0184] | −0.905 [−1.292, −0.648] | 9.6e-08 | [−0.049, −0.012] |
| 6452 | +0.0057 [+0.0047, +0.0078] | +0.895 [+0.676, +1.248] | 2.0e-08 | [−0.009, +0.020] |

**Verdict = MIXED** (significant results in *both* directions; the frozen
criterion is not re-interpreted). Reading it honestly:
- Across the entire **low-data grid (n = 25…400)** — the regime the whole study
  is about — the parameter-matched **classical control is decisively better**:
  large negative effect sizes, CIs entirely below zero, tiny q-values, and the
  D-065 test-set bootstrap CIs also entirely negative.
- At **n = 6452** the hybrid is "better" by **+0.0057 RMSE**. Per D-073 this is a
  **different estimand** (whole pool, no subsample-draw variance), and its D-065
  test-set bootstrap CI **straddles zero** [−0.0085, +0.0204] → the pool
  advantage is not robust to resampling the test compounds. It is reported, not
  elevated.
- **D-072 confound control:** there is no small-n hybrid advantage to explain —
  the small-angle-init control is also MIXED and classical still wins at small n.

**Cheap sensitivities (no hybrid retraining), all MIXED:** D-059 (exclude 142
high-spread flagged), D-061 (exclude 124 cross-assay > 1 log), D-072
small-angle, paired-t, BY. The result is stable to these.

**What this does NOT establish / what remains.** The result is **conditional on
the fixed test set** (D-065), **comparative / per-parameter / low-data only**
(D-053, D-015); it is a null-to-classical result for *this* architecture pair,
*this* representation, *this* target — not a general statement about quantum ML.
The three **retraining sensitivities** pre-registered in D-064 (LR {1e-3, 3e-3},
epochs {1000, 5000}, quantum init {0.005, 0.02}) each need a full hybrid-grid
re-run (~28–34 h on 2 cores; epochs=5000 at n=6452 ~12 h alone). Per the
standing budget rule these were **not** launched unilaterally; the primary
verdict is in, and this budget is flagged to the owner for a decision.

---

## 2026-12-16 — Phase 5 — training protocol frozen for BOTH arms (D-071); PennyLane parity re-verified; classical baselines run

**Purpose.** PR #38 merged (main @ `c817102`); the D-068 gate passed on the
D-069 a-priori-4 representation. Freeze the training protocol for BOTH arms
**before either is trained**, install PennyLane and prove numpy_sim↔PennyLane
parity goes green, then run the classical control + references under the frozen
protocol. **The hybrid arm is NOT trained and D-064's paired Wilcoxon test is
NOT run (Phase 6); the freeze commit was pushed before the first run so one
arm's result cannot tune the other.**

**Owner findings — independently verified (first, with my own code).**
- **D-038 is invalid for n=4** (it was written for the old 6-qubit arch). The
  correct n=4 match, verified from `src/quantum/numpy_sim.py`: the full weight
  tensor `QuantumLayer(n=4, L=2)` has `3·n·L = 24` slots, of which the 4
  final-layer ω at indices (1,0,2),(1,1,2),(1,2,2),(1,3,2) have **identically
  zero gradient** (confirmed by a parameter-shift gradient check across random
  draws — the architecture-F 2-parameter final layer, D-017/D-018). Trainable
  quantum block = 24 − 4 = **20**. Classical block
  `Linear(4,2,bias=False)+Linear(2,4,bias=True)` = 8+12 = **20**. Shared readout
  `Linear(4,1)` = **5** in both arms. **Per arm = 25; 20+5 == 20+5.** Proven,
  not assumed.
- **A non-linear control is mandatory.** The a-priori-4 signal is non-linear
  (D-068: ridge 1.5% vs RF 10.7% RMSE reduction). A linear control would
  trivially lose, so the control is `tanh/tanh` with output in [−1,1]⁴ matching
  the ⟨Z_q⟩ range.

**Protocol freeze (commit `594afc3`, pushed before any training).** D-071
(`reports/d071_training_protocol.json`, and the full entry in
SCIENTIFIC_DECISIONS) freezes, identically for both arms: the architectures and
the proven 25-param match; symmetric hyperparameters (Adam β1 0.9/β2 0.999/ε
1e-8, LR 1e-2 fixed, full-batch, max 3000 epochs, 20% seeded inner-val early
stopping patience 200 with best-weight restore, MSE loss, fold 0 never used for
any stopping/selection); matched (k,r) seeds so both arms see the same subsample
and inner split, only the init scheme differing (quantum 0.01·randn small-angle,
classical Glorot, readout 0.01·randn both) — the asymmetry is explicit and an
init-scale **sensitivity is pre-registered**; and a **validity gate** (train
folds 1,2,3 → eval fold 4, require RMSE ≤ 1.2142 ridge floor, else that
configuration is INVALID, skipped, reported). D-064/065/066/067/069 scope
guards all stand. D-038 annotated SUPERSEDED-for-n=4 (text preserved, D-035).

**PennyLane install + parity (commit `a5a8b35`).** Installed PennyLane 0.45.1 +
lightning 0.45.0 (numpy stayed 2.4.6, no breakage); pins bounded to
`>=0.45,<0.46` (D-063 style). The four D-042 parity suites were re-run in the
installed environment and go **GREEN** (rc=0, not the rc=77 skip sentinel):
parity 208/208, full-MSE-gradient 144/144, optimizer-trajectory 154/154,
training-diff 720/720 = **1226 checks** on `lightning.qubit`. Provenance +
SHA-256 manifest in `reports/d042_phase5_reverify/`. numpy_sim↔PennyLane parity
is confirmed before any hybrid training is contemplated.

**Classical baselines (commit `9d6b5e1`).** `src/classical/mlp.py` (new,
non-frozen) implements the 25-param control with pure-NumPy forward, **exact
analytic backprop** (verified == central finite differences to **1e-10** over
all 25 params), a from-scratch Adam, and the D-071 early-stopping loop; the
synthetic/offline/deterministic test passes **26/26**. `scripts/50_classical_baselines.py`
runs the control + Ridge/RF/mean references on the D-069 a-priori-4
representation, D-050 grid n=25,50,100,200,400,pool(6452), **R=45**, subsampling
the training pool (folds 1-4; scaffold-disjoint from fold 0, asserted),
per-subsample scaling (D-067b), evaluating on the **fixed test set fold 0** (the
frozen D-064 eval set — used for evaluation, never for selection).

Fixed-test-set RMSE (mean ± sd over R=45):

| n | control (25p) | ridge | random forest | mean predictor |
|---:|---|---|---|---|
| 25 | 1.4575 ± 0.1785 | 1.3650 ± 0.1876 | 1.2769 ± 0.0576 | 1.2368 ± 0.0195 |
| 50 | 1.3087 ± 0.0938 | 1.2729 ± 0.0701 | 1.2563 ± 0.0465 | 1.2357 ± 0.0196 |
| 100 | 1.2284 ± 0.0514 | 1.2233 ± 0.0294 | 1.2187 ± 0.0335 | 1.2286 ± 0.0119 |
| 200 | 1.1926 ± 0.0407 | 1.2074 ± 0.0291 | 1.2006 ± 0.0273 | 1.2261 ± 0.0064 |
| 400 | 1.1559 ± 0.0257 | 1.1962 ± 0.0107 | 1.1827 ± 0.0182 | 1.2242 ± 0.0038 |
| 6452 | 1.1267 ± 0.0066 | 1.1847 ± 0.0000 | 1.0864 ± 0.0033 | 1.2223 ± 0.0000 |

The 25-param control is **worse than the mean predictor at n=25** (extreme
scarcity — reported as-is), crosses below it ~n=100, and by n≥400 **beats the
linear ridge**, consistent with the non-linear signal. **Validity gate: PASS** —
control on folds 1,2,3 → fold 4 gives RMSE **1.1419 ≤ 1.2142**, and the ridge
floor recomputed on that split is exactly **1.2142** (reproducing the D-068
pre-registration). Provenance + SHA-256 manifest in
`reports/d071_classical_baselines.*`.

**Still unknown / next (Phase 6).** Train the **hybrid arm** under the identical
D-071 protocol (matched seeds, same validity gate), then — and only then — run
D-064's paired two-sided Wilcoxon signed-rank test on the per-seed
classical−hybrid RMSE differences with BH FDR across the n grid and Cohen's dz.
Whether the 25-param hybrid head beats this 25-param classical control
per-parameter in the low-data regime is exactly the open question Phase 6
answers; a null result is valid and reportable (D-015).

---

## 2026-12-16 — Phase 4 — representation signal gate (D-068); D-067(a) random projection fails and is replaced by a-priori descriptors (D-069); larger-n option (D-070)

**Purpose.** PR #37 merged (main @ `03c17e3`). The owner reported that the
D-067(a) fixed random projection (2265→4) is **no better than the mean
predictor**, and asked for independent verification before anything else. Then:
pre-register a permanent representation **signal gate**, fix D-067(a), and
pre-register a larger-n fallback. **No hypothesis test run; no model trained;
D-064 primary metric/test/success criterion unchanged; fold 0 never used.**

**Independent verification (first, with my own code).** Training pool only
(train = folds 1,2,3; validation = fold 4; **fold 0 untouched**, 1614 held out),
median-impute + StandardScaler fit on train folds only. My numbers vs the
owner's: mean predictor **1.2333** (exact); random projection ridge 1.2162 / rf
1.2078 (owner 1.2322 / 1.2333) — both agree it is signal-poor; **4 a-priori
descriptors** {MolWt, MolLogP, TPSA, NumHDonors} ridge **1.2142** (exact) / rf
1.1015 (owner 1.1044); full-2265 rf 0.8406 (owner 0.8326). The full-2265 *ridge*
differed in a first scratch run (1.44) because that run double-standardized and
z-scored the binary ECFP bits; the committed gate script preps once and leaves
bits 0/1, giving ridge 0.994 — but full-2265 is only a reference (RF is the
meaningful one and matches), so the gate decision is unaffected. **Conclusion
confirmed:** the random projection carries essentially no usable signal; a-priori
descriptors do.

**Pre-registration (commit `3b3a40f`, pushed before application).**
- **D-068 — representation signal gate** (`reports/d068_gate_prereg.json`): a
  cheap go/no-go diagnostic, NOT a hypothesis test. Probes = mean predictor /
  candidate / full 2265; models = Ridge(α=1) + RF(100, seed 0), fixed; data =
  training pool only (folds 1,2,3 train / 4 validation), **fold 0 never used**;
  scaling fit on train folds only. **Pass** = better of {ridge, RF} reduces
  validation RMSE ≥ **5%** vs the mean predictor, neither worse than the mean.
  The 5% bar is principled (above split noise, below real-signal level), set not
  fitted to margins. If a representation fails, Phase 5/6 do not start; results
  are recorded, never hidden.
- **D-069 — supersede D-067(a) only.** Replace the random projection with an
  **a-priori, convention-chosen, data-independent** descriptor subset
  {MolWt, MolLogP, TPSA, NumHDonors} (Lipinski Ro5 + Veber), d = 4 = architecture
  F's n = 4, 0 trainable parameters. Items (b)–(e) of D-067 unchanged; selection
  from convention, not a performance search; proven on the gate then frozen.
- **D-070 — larger-n option, pre-registered but NOT implemented.** If d = 4 ever
  passes only narrowly, raise n to 8/16 with a named larger a-priori set. Blocked
  by: architecture F is frozen (needs owner approval); barren-plateau variance
  ~2⁻ⁿ worsens; statevector cost 2ⁿ on two cores. Condition + cost only.

**Application (commit `ac0673f`).** `scripts/32_representation_gate.py` runs the
gate with a hard fold-0 guard. Results (`reports/d068_representation_gate.{md,json}`,
mean RMSE 1.2333): **a-priori-4 PASSES** — ridge 1.2142 / rf 1.1015, best
reduction **10.68%**; **random projection FAILS** — ridge 1.2161 / rf 1.2078,
2.07%; full-2265 RF 0.8406 (reference). The a-priori-4 set is frozen as the
D-069 representation: `data/processed/bace1_representation_apriori4.npy` (raw
columns, 0 trainable params, row-aligned) + SHA-256 manifest. The random-
projection script (`31_reduce_representation.py`) and artifact are **kept** as a
historical record of the rejected method. Synthetic offline test **17/17** (incl.
train-only preprocessing / no val leakage, gate threshold edge cases, signal vs
no-signal probe).

**Evidence / integrity.** Full suite after the changes: **30 pass / 0 fail / 4
PennyLane rc=77 sentinels**. Frozen contracts (03/05/06/07/20/30/31,
`src/preprocess`) untouched. D-067 annotated (item (a) superseded, text kept);
every output carries provenance + SHA-256; the two Phase-1.2/1.3 working docs
remain untracked. Fold 0 was not loaded anywhere this phase.

**Still unknown / next.** Phase 5 (classical baselines) is now unblocked by the
gate but NOT started; Phase 6 (hybrid) not started. The D-065 test-set bootstrap
and D-059/D-061 exclusion sensitivities execute with the training phases. Whether
the a-priori-4 signal (modest, nonlinear — ridge 1.5% vs RF 10.7%) is enough for
a meaningful hybrid-vs-classical comparison is itself an open question the gate
does not answer; D-070 stands by if more capacity is wanted (owner approval).
No quantum-advantage claim is or will be made (D-015).

---

## 2026-12-16 — Phase 3 — representation protocol frozen; D-037 resolved (D-067); estimand clarified (D-065); R=42→45 (D-066)

**Purpose.** PR #36 merged (main @ `66e13cd`). Before any training run, freeze
the representation protocol and tie off two loose ends in the D-064 freeze —
per D-050 item 6, the comparison must be fully specified before a single model
is trained. **No model trained this phase.**

**Pre-registration / freeze (commit `c6e6296`, pushed before application).**
- **D-065** annotates D-064 (text unchanged): the **estimand** is made explicit —
  the primary inference generalizes over *training subsamples* and is
  **conditional on the one fixed test set**; it does **not** generalize to new
  molecules (the fixed test set adds no variance to the primary statistic). Every
  report must state this and avoid unconditional "hybrid is better" wording
  (D-053). A **mandatory** test-set bootstrap sensitivity is added (B_test = 1000,
  fixed a priori, seed 20260117 + 1000·k + b), reported alongside — not
  replacing — the primary Wilcoxon test.
- **D-066** revises only the repeat count. R = 42 came from a paired-*t* power
  formula, but the primary test is Wilcoxon signed-rank (ARE ~0.955 under
  normality). Chose (of the two owner-offered options) to **raise R to 45**
  (42/0.955 = 43.98 → 45) rather than keep 42 with a standing power-loss caveat:
  it removes the derivation/test mismatch outright at the cost of 3 repeats per
  curve point. Primary test/metric/success criterion untouched; decided with no
  results seen. D-055 annotated superseded; `d064_metric_freeze.json` `repeats.R`
  = 45 with `R_history`.
- **D-067 (CRITICAL) resolves D-037.** The risk: a *trainable* encoder reducing
  2265 → the handful of inputs a small circuit takes is ~9000 parameters, which
  dwarfs architecture F's 25 trainable head parameters and — if fit on the 6452
  pool — makes "n = 25" not a 25-compound regime at all. Resolution: **remove the
  trainable encoder**. Reduce 2265 → **d = 4** with a **fixed, data-independent
  Gaussian random projection** (seed 20260118, iid N(0,1)/√2265, **0 trainable
  params**, fit to no data). **d = 4 is dictated by the architecture**:
  `AngleEmbedding(rotation='Y')` encodes one feature per qubit and the simulator
  raises if `features.size != n`, so architecture F's n = 4 qubits ingest exactly
  4 features with no trainable layer between projection and circuit. Scaling/
  imputation are fit **within each training subsample only** (never pool/test);
  matching is on **trainable head params only** (quantum circuit + readout, 25 for
  F, vs a parameter-matched classical head on the *same* fixed representation;
  matched-block D-028/D-038, D-042 caveat 7, D-017 masking). Two hypotheses are
  named and separated: the project tests **H2** (everything data-learned comes
  only from the n compounds); **H1** (pool-learned representation) is **out of
  scope**. Full parameter accounting is reported as a sensitivity (the fixed
  projection = 9060 untrained numbers shared by both arms; the quantum block is
  80% of the trainable head and ~0.22% of all stored numbers; neither 20 nor 25
  is quoted as "the model size"). Protocol: `reports/d067_representation_protocol.json`.

**Application (commit `9f3bca9`).** `scripts/31_reduce_representation.py` (new)
generates and freezes the projection `R` (2265×4) to
`data/processed/bace1_projection_2265to4.npz` (71 KB) + SHA-256 manifest; D-057
guard clears. It trains no model. A **diagnostic** characterization (global
standardization, explicitly *not* the training path, feeding no model) reports
the reduced representation's dimension (4), sparsity (dense, 0 exact zeros) and
an information-loss indicator — pairwise Euclidean distance preservation over a
seeded 50k-pair sample: **Pearson 0.569, Spearman 0.455, mean relative distortion
0.964**. The loss from 2265 → 4 is large, as expected and reported honestly, and
is identical for both arms (same reduced representation), so the comparison stays
fair. Synthetic offline test **19/19** (determinism, JL scaling, linearity,
median-impute + z-score, distance-preservation bounds, identity-projection
control).

**Evidence / integrity.** Full suite re-run after the changes: **29 pass / 0 fail
/ 4 PennyLane rc=77 sentinels** (environment-induced, untouched). Frozen contracts
(03/05/06/07/20/30, `src/preprocess`) unmodified. D-037 annotated RESOLVED;
D-055 annotated superseded; D-064 annotated (not rewritten). Every output carries
provenance + SHA-256. The two Phase-1.2/1.3 working docs remain untracked.

**Still unknown / next.** Phase 5 (classical baselines on the fixed folds, with
the D-067 fixed representation and per-subsample scaling) and Phase 6 (hybrid)
are NOT started. The D-065 test-set bootstrap and the D-059/D-061 exclusion
sensitivities are defined but execute with the training phases. H1 (pool-learned
representation) is an explicit open question, out of scope here. No
quantum-advantage claim is or will be made (D-015).

---

## 2026-12-16 — Phase 2/3/4 — frozen BACE-1 dataset, features and fixed scaffold split; metric & statistic freeze (D-064); cross-assay/cliff pre-registration (D-061/D-062/D-063)

**Purpose.** PR #35 merged (main @ `791b3ec`). Build the model-ready BACE-1
dataset, features and the fixed scaffold split — and, per D-050 item 6, FREEZE
the metric, statistic and success criterion **before any training run**. No
model was trained this phase (classical baselines = Phase 5, hybrid = Phase 6).

**Pre-registration / freeze (commit `c9c5fb8`, pushed before any build).**
- **D-061** — the D-060 primary rule keyed on the *median* cross-assay
  disagreement (0.198 log) and is structurally blind to the tail: 16.1%
  (~517 of 3214 shared compounds) exceed 1 log. D-060's primary rule is **not**
  changed retroactively; instead a MANDATORY sensitivity analysis is
  pre-registered — repeat every primary analysis excluding compounds with
  cross-assay |ΔpIC50| > 1 log, reported jointly with and separately from the
  D-059 exclude-flagged sensitivity. **Lesson recorded:** median-bound rules
  miss tail harm; future pre-registrations must bind to center AND tail.
- **D-062** — the primary activity-cliff definition (Tanimoto ≥ 0.90 AND
  |ΔpIC50| ≥ 2.0) is strict; its 128 pairs are a LOWER BOUND. The primary is
  not changed; a secondary loose definition (Tanimoto ≥ 0.80 AND |ΔpIC50| ≥ 1.0)
  is pre-registered a priori to test the direction of the R6 caveat only.
- **D-063** — pin the manually-installed matplotlib: `matplotlib>=3.8` →
  `matplotlib>=3.8,<4`, matching the existing bounded-pin style.
- **D-064 METRIC & STATISTIC FREEZE** (`reports/d064_metric_freeze.json`):
  - **Primary metric:** RMSE on the pIC50 scale on the fixed test set (lower is
    better). RMSE over R² because its paired difference between two models on the
    same fixed test set is the directly comparative quantity (D-053); R²/MAE are
    secondary descriptive. The D-054 n_test = 97 figure was a proportion
    construct, **not** the metric.
  - **Comparison unit:** at each n, hybrid and a parameter-matched classical
    control (trainable params only, D-038/D-042 caveat 7) trained on the SAME
    seeded subsample, evaluated on the SAME fixed test set; diff_i =
    RMSE_classical − RMSE_hybrid (> 0 favours hybrid).
  - **Repeats:** R = 42 (D-055), seed = 20260116 + 1000·k + r, recorded, never
    chosen after seeing results. **n-grid** 25/50/100/200/400/max; an n above the
    pool is skipped and logged, never faked.
  - **Primary statistic:** two-sided Wilcoxon signed-rank (distribution-free),
    H0 = median paired difference 0; BH FDR across the n-grid at α = 0.05, with
    BY (dependence-robust) as sensitivity. Sensitivities: paired t, BY,
    D-059 exclude-flagged, D-061 exclude-cross-assay.
  - **Effect size:** Cohen's dz (paired) + 95% CI, and median paired difference
    + 95% bootstrap CI, reported at every n regardless of significance
    (D-015 — null results are valid).
  - **Success criterion (frozen, not re-interpretable):** SUPPORTS = some n with
    BH q < 0.05 AND median diff > 0 AND dz 95% CI entirely above 0 (comparative,
    per-parameter, low-data only — never absolute performance or quantum
    advantage); FAVORS_classical = the mirror; INCONCLUSIVE_null = no n reaches
    BH q < 0.05 (valid null, not equivalence); MIXED = opposite-direction
    significance reported per-n.
  - D-053 and D-015 stand. The freeze cannot change without a new decision + owner approval.

**Dataset (commit `1dce9ce`).** `scripts/20_build_dataset.py` (new) reuses the
frozen contracts (`standardize_frame`, `aggregate_duplicates`,
`basic_activity_filters`) **unchanged** to produce one row per compound (median
pIC50, D-009). D-059 keep_median: the 583 high-spread compounds STAY in the
primary set, marked in `flag_high_spread`. D-061: the 517 compounds with
cross-assay median range > 1 log STAY in the primary set, marked in
`cross_assay_disagree_gt1log`. Output `data/processed/bace1_dataset.csv`
(8066 rows, 2.41 MB) + SHA-256 manifest; D-057 size guard clears. Synthetic test
**11/11**. `scripts/21_activity_cliffs_secondary.py` (new; 07 is frozen so cliffs
are recomputed here) applies D-062: primary 128 pairs / 214 compounds,
secondary 1723 pairs / 1826 compounds → **STRENGTHENS** the R6 record_caveat
(the strict count understates prevalence); the primary number is unchanged.
Synthetic test **7/7**.

**Features (commit `d7d8295`).** `scripts/30_featurize.py` (new): ECFP4
(Morgan r2, 2048-bit binary) ⊕ the full RDKit descriptor set. The descriptor
count is **measured, not assumed**: **D = 217** for this build (total feature
dim 2265). Deterministic, fetches nothing, row-aligned to the dataset
(`row_order_sha256`). Missing-value policy: NaN for a descriptor that errors, is
non-finite in float64, or is finite in float64 but **overflows float32** (e.g.
`Ipc`, 2 cells) — mapped to NaN on the cast so the stored array carries no inf
and the manifest NaN tally (86 cells across 13 descriptors, 0 inf) is complete.
No scaling/imputation here (fitted per-fold in Phase 5 to avoid leakage). D-037
(encoder-size risk) stays OPEN; the measured D feeds that later choice. Synthetic
test **20/20** (incl. the float32-overflow → NaN case). D-057 guard per file.

**Fixed split (commit `9b10b58`).** `scripts/40_split.py` (new) materializes the
D-064 fixed test set: a 5-fold Bemis-Murcko scaffold split via the frozen
`scaffold_split_indices` (unchanged). Test = fold 0; folds 1–4 = training pool.
Ring-less / empty Murcko scaffolds (20 compounds; stored "" → NaN on CSV
round-trip) are grouped as one via the non-blank sentinel `__NO_SCAFFOLD__`,
matching the frozen characterization's empty-string group (D-058's 2953 = 2952
ring + 1 empty); the splitter rejects blank labels and delegates their meaning
to the caller (T7f), so this is the mechanical application of the existing
convention, **not** a new decision. Result: folds 1614/1613/1613/1613/1613
compounds; 591/590/590/591/591 scaffolds (sum 2953, every scaffold in exactly
one fold); **fixed test set 1614 compounds** (ordered-ID SHA-256
`503350cb…`); training pool 6452. The leakage check asserts NO scaffold spans
more than one fold — **NONE**. Output `data/processed/bace1_split.json` + manifest.
Synthetic test **14/14** (incl. a leakage-detector positive control).

**Evidence / integrity.** No model trained; all claims comparative (D-053),
null valid (D-015). All four new scripts have synthetic, offline, deterministic
regression tests run with `python -I -B` (11+7+20+14 = 52 checks, all pass); the
frozen contracts (03/05/06/07, `src/preprocess`) were not modified. Every output
carries provenance + SHA-256. The two Phase-1.2/1.3 working docs
(`reports/target_identity_review.md`, `reports/target_selection_proposal.md`)
remain intentionally untracked.

**Still unknown / next.** Phase 5 (classical baselines on the fixed folds) and
Phase 6 (hybrid) are NOT started. D-037 encoder size is still open. The D-059
and D-061 sensitivity re-runs are defined but not executed (they run with the
training phases). No quantum-advantage claim is or will be made (D-015).

---

## 2026-12-16 — Phase 1.9 — BACE-1 benchmark characterized (D-058); label-noise (D-059) & assay-heterogeneity (D-060) policies; size guard (D-057)

**Purpose.** PR #34 merged (main @ `d69db84`). Before building the Phase-2
dataset on the selected benchmark (BACE-1, `CHEMBL4822`, 8066 usable IC50), the
owner required a characterization gate: pre-register the metrics and the
decision rule for each, **then** measure — never "measure and see".

**Pre-registration (`8d9c0be`, pushed before measuring).**
- **D-057 size guard** (committed-raw policy and history **unchanged**; measured
  71 MB `data/raw` tree, `.git` 6.3 MB / size-pack 5.81 MiB / 740 objects,
  largest file 28.5 MB): before any file-adding commit, no single staged file
  > 50 MB and projected packed repo ≤ 100 MiB, else STOP and ask.
- **D-054 annotation** (value kept, label corrected): n_test = 97 is a
  proportion/variance-0.25 construct, **not** derived for the RMSE/R² metric; it
  is a conservative convention, conservative for the D-053 paired comparison
  because shared test molecules make the *difference* more precise than either
  absolute score.
- **D-058** fixes five metric groups each with an a-priori rule (R1–R8);
  machine-readable in `reports/d058_characterization_prereg.json`. **D-059**
  (label noise) and **D-060** (assay heterogeneity) pre-commit the policies for
  the 583 flagged and the 1226-assay pooling, before their magnitudes were seen.

**Application (`05f4545`).** `scripts/07_characterize_benchmark.py` (new) reuses
the frozen preprocessing contracts **unchanged** to rebuild the per-record and
per-compound frames from the committed raw files (no new retrieval), computes
the metrics, and applies R1–R8 mechanically. Synthetic offline test 46/46; full
suite **24 pass / 0 fail**, 4 PennyLane rc=77 sentinels untouched.

Measured values and the branch each rule took:
- **(a) scaffold** — 2953 Murcko scaffolds; largest family **1.5%** (121
  compounds), top-10 **10.2%**, singleton fraction 23.4% → **R1
  random_within_scaffold_split** (no chemotype dominates), R2 MODERATE_OR_LOW.
- **(b) assay** — assays/compound median 1 (p90 2, max 27); compounds/assay
  median 7 (max 501); cross-assay |ΔpIC50| for **3214** shared compounds median
  **0.198** log (p90 1.25; 16.1% exceed 1 log); coarse grouping almost entirely
  biochemical/enzyme → **R3 documented_limitation** (median ≤ 1.0; D-060).
- **(c) label noise** — replicate spread median 0.21 log (p90 1.31, max 4.875);
  the **583** flagged compounds' spread median **1.393** log, median
  median→farthest-replicate gap 0.802 log → **R4 keep_median**: under D-059 the
  583 stay in the **primary** set (median aggregation, D-009) with a mandatory
  exclude-flagged **sensitivity analysis**. (Had the flagged median exceeded 2.0
  log they would have moved to sensitivity-only; it did not.)
- **(d) pIC50** — range [2.545, 10.959], mean 6.739, std 1.234, skew −0.179;
  censoring **5.1%** (703 of 13777 raw IC50, measured pre-filter since the audit
  drops non-'=' relations) → **R5 negligible**; **128 activity-cliff** pairs
  (ECFP4 Tanimoto ≥ 0.90, |ΔpIC50| ≥ 2.0) over 214 compounds (2.7%) → **R6
  record_caveat**; **R7 approx_symmetric**.
- **(e) time** — 2002–2025, max single-year compound share 0.200 → **R8
  temporal split optional**; the primary split stays scaffold-based (D-050).

Figures (D-048 category-3, provenance footers): `reports/figures/d058_bace1_*.png`.
Outputs `reports/d058_bace1_characterization.{md,json}`.

**The 583 flagged and 3338 multi-measurement decision.** Flagged compounds are
not gross contradictions (median spread 1.39 log, i.e. ~25×, below the 100×
D-059 exclusion bar), so they stay in the primary set; dropping them would bias
the set toward easy chemistry and shrink it non-randomly. The exclude-flagged
sensitivity analysis is committed regardless.

**Assay-heterogeneity finding.** Within-target pooling of 1226 BACE-1 assays is
defensible: the median shared-compound cross-assay disagreement (0.20 log) sits
well inside the within-replicate bound; it is recorded as a documented
limitation (D-060), not a stratification trigger. 16% of shared compounds still
disagree by > 1 log — noted, but the pre-registered rule keyed on the median.

**What this does not establish.** No model has been trained; these are
dataset-characterization results (D-015: no performance or quantum-advantage
claim). Phase 2 (dataset construction) may now begin on BACE-1 with the
construction choices fixed above.

---

## 2026-12-15 — Phase 1.8 — D-052 threshold bug fixed (D-054/D-055); benchmark scope made mechanism-neutral (D-056); primary benchmark selected

**Purpose.** The owner flagged a suspected bug in the D-052 threshold
derivation and asked me to **verify it independently before fixing**, then to
decide the benchmark scope on the corrected footing.

**Bug — self-verified by reading the code.** In the D-052 version of
`scripts/06_design_threshold.py`, `n_test = paired_sample_size(mdes_dz, …)` took
a count of **paired observations** (that function's docstring: "Minimum number
of pairs", = 42) and summed it into the threshold as if it were the **test-set
compound count**; separately, `n_repeats` was validated and echoed but **never
used** in any formula. Repeats and compounds were conflated. The owner was
right; I confirmed it from the source, not on trust.

**D-054 correction (`265c07b`, pre-registration).** The corrected derivation
keeps every pre-registered statistic unchanged (power 0.80, dz 0.5, k_min 3 →
curve {25,50,100}, ρ 0.5, BH α 0.05) and computes **three separate** quantities:
(a) required repeats **R = 42** — a compute cost, **excluded** from the
threshold; (b) test set **97** — a newly pre-specified *precision* criterion
(95% CI half-width ≤ 0.10 on a [0,1] metric, worst-case variance 0.25), not the
pair formula; (c) training pool **200** = ⌈n_max/ρ⌉. **Threshold = 200 + 97 =
297.** The script stays blind to real counts; the regression test (70/70) keeps
the contamination guard and now also asserts the threshold is independent of dz
(the old bug made it move) and that `n_repeats` affects output. **D-055** records
that D-050's "10 repeats" detects only dz ≈ 1.02 (large effects) — a
dataset-independent design flaw; **R = 42** is required.

**D-054 applied (`278e347`).** The corrected 297 was applied to the 28-target
serine β-lactamase pool with the **unmodified** selection rule: **0/28 qualify**
(max AmpC *E. coli* 199). The fix *raised* the threshold (242 → 297), and the
training pool **alone (200) already exceeds 199**, so the STOP does not depend on
the test-set criterion. The bug fix did not rescue the result; ρ was kept at the
pre-registered 0.5, **not** bent to 0.75. Evidence:
`reports/d054_threshold_derivation.md`, `reports/d054_threshold_application.md`.

**D-056 pre-registration (`2f0b5a9`, count-blind, pushed BEFORE counting).** The
owner ruled the benchmark **need not be a β-lactamase** — the hypothesis is about
the **method** (D-050). I fixed a candidate set of four recognized single-protein
IC50 QSAR/ML benchmarks and the selection rule (highest usable IC50 count ≥ 297;
tie → lowest id; no substitution) **before any count**. Identities were resolved
count-blind via ChEMBL target detail + EBI Proteins API (all reviewed Swiss-Prot,
SINGLE PROTEIN, *Homo sapiens*; all HTTP 200, no activity/count request):
`CHEMBL4822` BACE1, `CHEMBL230` COX-2, `CHEMBL202` DHFR, `CHEMBL220` AChE. hERG
(`CHEMBL240`) and CA-II (`CHEMBL205`) were excluded a priori on assay/endpoint
grounds (not by count). Evidence: `reports/d056_benchmark_scope_prereg.md`.

**D-056 applied (`74b56c9`).** Counts queried only after the pre-registration was
pushed. IC50 activities + assays for all four were retrieved (raw + provenance
committed) and run through the **unmodified** 12-stage audit; the **unmodified**
selection ran at ≥ 297. Unique usable IC50 counts: **BACE1 8066, AChE 5712,
COX-2 4359, DHFR 933** — all qualify. Deterministic highest-count choice:
**primary methods benchmark = human BACE-1 (`CHEMBL4822`), 8066 compounds**, big
enough for the full D-050 curve (25…400) with R = 42. AmpC *E. coli* (199) stays
an exploratory, low-power secondary replication only (D-053). KPC-2 (D-045) and
28-pool (D-051/D-054) negatives stand and remain reportable. Evidence:
`reports/d056_benchmark_selection.md`, `reports/d056_feasibility_*.json`.

**Tests.** Full suite re-run (`OMP_NUM_THREADS=1 python -I -B`): **23 pass, 0
fail**; the 4 PennyLane suites remain the environment rc=77 sentinel (untouched).
`test_design_threshold.py` 70/70, `test_benchmark_select.py` 20/20. No frozen
source was modified (only this session's own `06_design_threshold.py` and its
test).

**What this does not establish.** Nothing here is a model-performance or
quantum-advantage result (D-015). BACE-1 feasibility is a **data-sufficiency**
result for a methods benchmark; no model has been trained. Phase 2 may now begin
on BACE-1.

---

## 2026-12-15 — Phase 1.7 — benchmark pool expansion (D-051) + design-derived threshold (D-052): still not feasible

**Purpose.** D-049's original 7-enzyme pool gave 0 qualifiers (max AmpC
*E. coli* 199 < 300). The owner chose a **two-step, pre-registered** escalation
and **rejected endpoint pooling** (IC50 stays primary, D-006): first expand the
candidate pool with the threshold fixed; if still empty, re-derive the
threshold from the D-050 protocol.

**Step 1 — D-051 (pre-registered, committed & pushed BEFORE any count,
`b228a73`).** The pool was fixed **mechanically**: all ChEMBL_37 SINGLE PROTEIN
targets whose `pref_name` matches {lactamase, cephalosporinase}, kept iff
reviewed (Swiss-Prot), single accession, bacterial, serine (class A/C/D, not
class B), not KPC-family (circularity guard extending D-049's `CHEMBL6132`
exclusion), not NDM-1, not already counted, and accession-unique. Identity
resolution used ChEMBL target search + EBI Proteins API (reviewed status +
lineage) — **identity only, no counts**. Outcome: 122 enumerated → **22 new
candidates KEPT, 6 carried over, 94 dropped** (73 TrEMBL, 11 class B, 5 stale
accessions, 2 KPC-2/NDM-1, 1 dedup, 1 non-bacterial LACTB, 1 KPC family).
Evidence: `reports/d051_pool_resolution.md` / `.json`.

**Step 1 applied (`d1dcaff`).** Each of the 22 new candidates was retrieved
(IC50) and run through the same 12-stage audit (`scripts/03_feasibility_d005.py`
reused) + the tested selection rule (`scripts/05_benchmark_select.py` reused).
Over the full **28**-target pool, **0 reached ≥ 300**. Best new candidate:
*Enterobacter cloacae* AmpC (`CHEMBL2725`) = **123** (315 raw); overall max
unchanged, AmpC *E. coli* 199. (A 0-record target yields 0 usable by
definition; its summary is built in the identical schema without invoking
`run()` on an empty frame — the frozen script is unchanged.) Evidence:
`reports/d051_benchmark_counts.md`.

**Step 2 — D-052 design-derived threshold (`8dd7c40`).** Because the expanded
pool was still empty, the threshold was re-derived from the D-050 protocol
parameters **only**, in an auditable script (`scripts/06_design_threshold.py`,
tested 53/53) that is **blind to every real count** (a regression test asserts
the source contains no real count or target id). With pre-specified
conventional statistics (power 0.80, Cohen medium dz = 0.5, k_min = 3 curve
points, ρ = 0.5 max per-repeat subsample fraction, BH α = 0.05):
n_test = 42, training pool = 200 → **threshold = 242** usable compounds.
**Contamination disclosure (logged, not hidden):** 199 was known at derivation
time; the derivation was therefore confined to protocol parameters and isolated
in the blind script, with the comparison done only in the report.

**Decision — STOP.** 242 > 199, so even a minimum-viable D-050 run does not fit
on AmpC; per the owner's instruction the candidate is **not** used and the
parameters are **not** bent to rescue the number. **No benchmark target is
selected; Phase 2+ stays gated; escalated to the owner.** **D-053** (also
committed) pre-registers that any eventual reduced-data benchmark may make
**comparative (paired hybrid-vs-classical) claims only**, never absolute
performance, always reporting test-set size and interval width (D-015: null is
valid). Secondary disclosure: AmpC's D-044 mass-unit upper bound is still **199**
(0 mass-unit rows — no censoring), explicitly **not** usable for selection
(`reports/d044_ampc_mw_upper_bound.md`).

**Tests.** All data/preprocessing/benchmark suites pass on the pinned env
(pandas 2.3.3), including the new `test_design_threshold.py` (53/53). The 4
PennyLane quantum-parity suites remain environment-blocked (PennyLane not
installed; rc=77 sentinel) and are untouched by this phase.

**Unchanged.** D-045 (KPC-2 CLOSED — NEGATIVE) stands; this is a methods
benchmark, never a KPC-2 result; D-003/D-006 (no pooling; IC50 primary; KPC-2
and NDM-1 excluded) and D-015 (no quantum-advantage claim) all hold.

---

## 2026-12-15 — Phase 1.6 — scope closed (Formulation A), figure policy, benchmark pre-registration

**Purpose.** Record the owner's D-047 decision, fix a figure policy, and
**pre-register** (before looking at any counts) the rule that selects a
data-rich benchmark target and the low-data protocol that will be run on it.

**Owner decision (D-047 CLOSED).** Formulation A confirmed: the project stays
small-molecule KPC-2 activity **prediction** (QSAR). The earlier "QML protein
design" phrase referred to **visualization** (structure/simulation figures),
not the ML task. No pivot; research question unchanged. D-047's original text
is preserved; the resolution is appended as a CLOSURE subsection (D-035).

**Decisions written.**
- D-048 — figure policy: protein-structure images are contextual illustration
  only (caption must say "not a model input/output", not structure-based, no
  wet-lab/docking implication, D-015); "simulation figures" (circuit diagrams,
  gradient-variance heatmaps, parameter tables, learning curves) are real
  results, labelled separately; all figure scripts carry provenance.
- D-049 — PRE-REGISTERED benchmark selection rule. Candidate pool: serine
  β-lactamases (Ambler class A/C/D; AmpC E. coli, AmpC/PDC P. aeruginosa,
  TEM-1, SHV-1, CTX-M-15, OXA-48, OXA-23), mechanism-related to KPC-2; class B
  metallo (NDM-1 etc.) excluded. Qualify ≥ 300 unique usable IC50 compounds
  (D-005 band); select highest; tie → lowest ChEMBL id; none qualifies →
  escalate, do not loosen. Endpoint IC50, not pooled (D-006).
- D-050 — PRE-REGISTERED low-data protocol: subsample the benchmark to
  n = 25/50/100/200/400/max; 10 seeded repeats; scaffold-split-respecting (no
  leakage, reuse Phase 4 splitter); fixed test set across all n;
  parameter-matched classical control counting trainable params only (D-042
  caveat 7 / D-017); pre-specified paired statistic with BH/BY multiple-
  comparison correction (D-039); D-015 stands (not a quantum-advantage test).

**Rule-as-code (committed before any real count).** `scripts/05_benchmark_
select.py` implements the D-049 selection mechanically;
`scripts/test_benchmark_select.py` — **20/20** (`python -I -B`) — covers the
threshold, highest-count, lowest-CHEMBL-id tie-break, no-qualifier escalation,
and the mixed-endpoint / duplicate-id guards on synthetic inputs.

**What was NOT done in this (pre-registration) step.** No candidate counts were
queried; no benchmark target was chosen yet. The rule's application (identity
resolution, retrieval, 12-stage counts, selection) is a **separate** commit, so
the rule provably precedes the data. (That application, and its result, is
recorded in the next log edit / commit.)

**Application (separate commit, after the rule was committed).** Six of seven
candidates resolved to a reviewed single-protein ChEMBL target (ChEMBL target
search + EBI Proteins API, `www.ebi.ac.uk` only); **CTX-M-15 dropped** (only
native target `CHEMBL1667694` is TrEMBL/unreviewed; no substitution). Audited
IC50 counts (12-stage, `03.run` reused): AmpC *E. coli* `CHEMBL2026` **199**,
TEM-1 `CHEMBL2065` 89, AmpC/PDC `CHEMBL5031` 68, SHV-1 `CHEMBL5094` 2, OXA-23
`CHEMBL3885669` 2, OXA-48 `CHEMBL1287604` 1. The tested selector
(`05_benchmark_select.py`) found **0 of 6 at ≥ 300**, so **no target was
selected**; per the rule the threshold was **not** loosened and the choice is
**escalated to the owner** (D-049 APPLICATION note; `reports/d005_benchmark_
selection.md`, `reports/d005_benchmark_targets_resolution.md`). AmpC (199) is in
the D-005 150–299 band; whether to use it at reduced capacity / lower the
threshold / broaden the pool is an owner decision, not taken here. Raw
retrievals + provenance under `data/raw/BENCH_*`. Methods benchmark only; D-045
stands; D-015 stands.

**Limitations.** The candidate pool is a fixed, mechanism-justified list, not
exhaustive; a target outside it is not considered without a new entry. Counts
are ChEMBL_37-specific (2026-12-15). No model is trained here.

---

## 2026-12-15 — Phase 1.4–1.5 — KPC-2 live retrieval, D-005 CLOSED NEGATIVE, project reframe

(Entry labelled by date and phase rather than a "Session N" number: a Session 7
and Session 8 already exist below, and the 2026-12-11 entry is unnumbered, so a
new number would be ambiguous. This single entry also back-records the Phase
1.4 retrieval, which was merged in PR #30 but not previously logged.)

**Purpose.** Apply the D-005 decision rule to real, audited KPC-2 ChEMBL data:
retrieve IC50 (Phase 1.4) and Ki (Phase 1.5), add a documented mass-unit
upper-bound sensitivity, and close D-005 one way or the other. Then reframe the
project honestly around what the evidence supports, without changing the
research question unilaterally.

**Environment.** Combined pip venv, Python 3.11.18, pandas 2.3.3 (pinned
`>=2.1,<3`: pandas 3.x breaks the frozen standardize/aggregate sentinel
contracts, so the source was NOT changed to suit 3.x), numpy 2.4.6, scipy
1.17.1, scikit-learn 1.9.1, requests 2.34.2, rdkit 2026.09.3. Retrieval reached
`www.ebi.ac.uk` only; all runs under `OMP_NUM_THREADS=1`.

**What was run (real output).**
- `scripts/02_fetch_activities.py --endpoint IC50 --probe-only` then retrieval:
  **17** IC50 records (API `total_count=17`), ChEMBL_37, HTTP 200. The 5
  referenced-plus assays joined; all confidence 9.
- `scripts/03_feasibility_d005.py --endpoint IC50`: 17 → **5** unique usable
  compounds. 11 of 17 dropped at the unit stage (`ug.mL-1` mass units, not
  nM-convertible without an MW assumption). Band **`< 150`**.
- `scripts/03_feasibility_d005.py --endpoint IC50 --mw-sensitivity` (D-044
  upper bound): all 11 mass-unit rows converted via RDKit average MolWt
  (348–466 g/mol) → **15** unique compounds. Still `< 150`. Primary report
  files byte-unchanged.
- `--endpoint Ki` probe + retrieval: **3** Ki records (all nM, relation `=`);
  one ChEMBL-flagged "Outside typical range" dropped at the data-validity
  stage → **2** unique usable compounds. Band `< 150`.
- `scripts/04_endpoint_summary.py`: IC50 ∩ Ki = {CHEMBL404, CHEMBL777} (both Ki
  compounds are already IC50 compounds); distinct compounds across both
  endpoints = **5**. Endpoints are not pooled (D-006).

**Tests actually run** (`python -I -B`, `OMP_NUM_THREADS=1`):
- `scripts/test_feasibility_d005.py` — **33/33** (extended with D-044 checks,
  incl. benzene MW 78.11 → 998.5 nM and byte-identical primary files after a
  sensitivity run).
- `scripts/test_endpoint_summary.py` — **9/9** (new).
- Existing preprocessing/standardize/filter/aggregate and
  `test_fetch_activities` suites re-run green on pandas 2.3.3.

**Decisions.** D-044 (mass-unit → nM, upper bound only), D-045 (**D-005 CLOSED
— NEGATIVE**; supersedes D-005/D-031), D-046 (primary deliverable reframed to
the data-independent circuit methods; KPC-2 insufficiency kept as a documented
negative), D-047 (**OPEN** scope question: repo = small-molecule QSAR
prediction vs. owner's stated goal = QML protein design; left to the owner).

**What was NOT built / NOT established.**
- No processed/model-ready dataset, no features, no training, no model — D-005
  is negative, so none of Phases 2–7/9/10 proceeded on KPC-2.
- No NDM-1 activities retrieved (transfer target held out, D-003); no endpoints
  beyond IC50/Ki.
- D-004 pooling not activated; the research question not changed.
- `environment.yml` (conda) still not built/verified; the combined venv is a
  pip environment. No quantum-advantage claim (D-015 stands).

**Limitations.** Counts are ChEMBL_37-specific (2026-12-15 retrieval,
provenance sidecars committed); a later release could change them. The
mass-unit upper bound carries unmodelled salt-form / purity / assay-format
error (D-044) and is optimistic by construction.

---

## 2026-12-11 — synthetic optimizer-update and trajectory validation archived (D-043)

**Purpose.** To preserve, as adopted evidence, the existing
`scripts/test_pennylane_optimizer_trajectory.py` result. The test drives the
real `qml.GradientDescentOptimizer` with the full-MSE gradients from Session 8
and checks it against independent NumPy gradient descent. It is engineering
validation on abstract numbers only.

**Configuration.**
- Architecture F, n = 4, L = 2; one fixed six-sample synthetic batch.
- Two parameter points, P0 and P2.
- 25 optimized coordinates (20 circuit, 4 readout, 1 bias), with the four
  unused final-ω slots masked out (D-017).
- 8 steps at step size 1e-3.
- Pairs: `backprop` on `default.qubit`, and `adjoint` on `lightning.qubit`.

**Run.**
- Result: **154/154 checks**, exit 0, empty stderr, no warnings under
  `-W error::Warning`.
- Commit `5c284eb`; Python 3.11.18, NumPy 2.4.6, PennyLane 0.45.1,
  PennyLane-Lightning 0.45.0.
- Largest errors: update 2.776e-17, trajectory vs NumPy 2.776e-17,
  gradient 5.551e-16.
- The ω slots were exactly unchanged after 8 steps.
- Evidence: `reports/d043_optimizer_trajectory/` (manifest-verified).
- Compared with the earlier unadopted runs in
  `reports/d042_optimizer_trajectory/`, only adjoint/lightning lines differ,
  and only in float64 last digits.

**Limitations.**
- This is update and trajectory mechanics at two points over 8 steps. It is
  not convergence, training or model quality.
- Not covered: the encoder, Torch or `TorchLayer`, native batching, n = 6,
  depth 4, shots, noise or hardware, and biological data.
- Phase 6 is not started. D-005 remains OPEN, and this is not evidence of
  quantum advantage (D-015).

---

## 2026-12-06 — Session 8 — synthetic full-MSE gradient chain at five parameter points

**Purpose.** Session 7 checked the circuit Jacobian. This session checks the
complete scalar-loss gradient: circuit outputs, linear readout, full-batch
MSE, then the gradient with respect to the circuit parameters, readout
weights and bias. It is engineering validation on abstract numbers only.

**Test.** `scripts/test_pennylane_full_mse_gradient.py`:
- Configuration: architecture F, n = 4, L = 2; one fixed synthetic batch of
  six samples; five fixed parameter points P0–P4.
- P0 keeps the original single-point seeds.
- 25 optimized coordinates (20 circuit, 4 readout, 1 bias). The four unused
  final-ω slots are excluded and checked separately.
- Pairs: `backprop` on `default.qubit` and `adjoint` on `lightning.qubit`,
  each differentiated with `qml.grad` through the whole objective.
- References: a NumPy analytic chain rule, and central finite differences of
  the NumPy loss over all 25 coordinates.

**Audit and corrections.** An independent source audit of the first
five-point version returned PASS WITH CAVEATS with no correctness failure.
Before the archived runs:
- predictions now go through the same PennyLane readout (`pnp.dot`) as the
  objective, instead of a NumPy readout applied to PennyLane outputs;
- the gradient-magnitude (non-degeneracy) floor was raised from 1e-9 to 1e-6,
  ten times the finite-difference tolerance;
- the D-017 and Tracker check labels now state what those checks do and do
  not show.

No error tolerance was changed.

**Runs.** Two runs of the corrected script:
- **144/144 checks** in each, exit 0, empty stderr, runtimes 1.81 s and
  1.88 s.
- Largest error against NumPy: 9.992e-16 (outputs) and 4.718e-16 (gradient).
- NumPy vs finite differences: at most 2.073e-10.
- Smallest gradient coordinate: 2.359e-05.
- Environment: Python 3.11.18, NumPy 2.4.6, PennyLane 0.45.1,
  PennyLane-Lightning 0.45.0.
- Evidence: `reports/d042_full_mse_gradient/`.

**Reproducibility.**
- The NumPy, finite-difference and backprop loss-and-gradient fingerprints
  matched between the runs.
- adjoint/lightning agreed within tolerance, but its fingerprints differed,
  so it was not byte-identical (default threading; D-042 caveat 5).
- Outputs and predictions are not fingerprinted.

**Caveats.**
- The Tracker supports, but cannot prove, which differentiation algorithm ran
  internally.
- For backprop, zero device derivative passes do not by themselves exclude
  parameter shift.
- The D-017 zero-gradient checks are structural consistency checks for F only
  and say nothing new about A–D.

**Limitations.** These are gradient evaluations at five fixed points:
- no optimizer steps, training, optimizer trajectory or loss convergence;
- no Torch or `TorchLayer`, native batching, shots, noise or hardware;
- no other architecture, size, device or method;
- not Phase 6;
- no biological data. D-005 remains OPEN, and this is not evidence of
  quantum advantage (D-015).

---

## 2026-12-04 — Session 7 — data-independent backprop/adjoint verification

**Purpose.** Follow-up validation of D-042 caveat 2, which recorded the
training differentiation methods as untested. Engineering validation on
abstract numbers only.

**Run.** `scripts/test_pennylane_training_diff.py` (commit `478b213`) compared
exactly two device/method pairs with the NumPy reference: `backprop` on
`default.qubit` and `adjoint` on `lightning.qubit`.
- 24 configurations, 48 evaluation points, 96 method evaluations:
  **720/720 checks**, exit 0, empty stderr, runtime 5.19 s.
- Largest output error: 1.221e-15 (backprop), 9.992e-16 (adjoint).
  Largest Jacobian error: 1.443e-15 (both).
- Environment: Python 3.11.18, NumPy 2.4.6, PennyLane 0.45.1,
  PennyLane-Lightning 0.45.0.
- Evidence: `reports/d042_training_diff/` (commit `e671a3c`). D-042 caveat 2
  updated accordingly.

**Limitations.** No full model training, Torch or `TorchLayer`, batching,
shots, noise or hardware. No biological data. Does not resolve D-005, which
remains OPEN, and is not evidence of quantum advantage (D-015).

---

## 2026-12-03 — Session 6 (D-023 evidence integration, local reproduction, closure proposal)

**Scope.** This session moved the D-023 verification evidence into the
project, reproduced the parity test inside the repository and in the owner's
local Windows project, and proposed D-042. It is **not a model-performance
evaluation**. It is **not evidence of quantum advantage**. It **does not
open the molecular-data or modelling gate**.

No training, no ChEMBL retrieval, no feature extraction, no generation, no
hardware job. No source code or test was modified. **D-005 remains OPEN.**

### Attempted
D-041's three remaining conditions:
1. copy the evidence into the project tree;
2. transfer the corrected test to the user's local project;
3. re-run there and record the result.

### Results
- **Integration.** 55 D-023A–D files copied verbatim into
  `reports/phase9b_d023/`, from the archive repository (commit `5069aeb6`)
  and the session's original reports. Every copy was checked byte-for-byte
  (`MANIFEST_SHA256.txt`).
- **In-repository reproduction (Linux, Python 3.11.18).** The unmodified
  canonical test ran twice: **208/208, exit 0**, empty stderr.
  - With `OMP_NUM_THREADS=1`, the output is **byte-identical** to the D-023C
    runs.
  - At default threading it differs only in the last few digits.
  - Artifacts: `reports/phase9b_d023/runs/`.
- **Publication.** 65 files committed and pushed as
  `e4e4df54bec81369441f42011ac505ee37b6ef44`. Nothing outside
  `reports/phase9b_d023/` changed. The remote tree matches the local tree.
- **Closure audit.** D-041 requires a re-run in "the user's local project",
  meaning the owner's own machine (see D-040 and `LOCAL_EXECUTION_GUIDE.md`
  §3). The cloud repository did not satisfy that, so closure was held.
- **Local reproduction (native Windows, Python 3.12.10).** The owner's clone
  was at `e4e4df5`, and the test was the same Git object (`f3aa68d2…`).
  Result: **208/208, exit 0**, empty stderr, largest error 1.97e-15.
  - **Git state after the run.** The operator's script ran
    `git status --short` after the test and recorded the result as
    `STATUS: CLEAN` in `git_state.txt`. The raw output was not kept, so this
    is a summary the script generated, not a verbatim Git-status capture.
  - **Git state before the run:** clean, per the operator's report.
  - **Line endings.** The test's SHA-256 on Windows is `93dd4360…`, against
    `09f2436f…` in the repository. The only difference is CRLF instead of LF
    line endings, which was independently verified.
  - **Artifacts:** `reports/phase9b_d023/windows_local/`, stored
    byte-for-byte. They were not yet committed when this entry was drafted,
    and are published in the same commit as this entry and D-042. The stdout file is UTF-16LE with a byte-order mark and is
    preserved as such.
  - **Provenance of the environment details:** the Windows Python and package
    versions come from the operator's terminal transcript, not from the
    captured files.
- **Agreement across runs.** All runs (D-023B–D, Linux in-repository,
  Windows) agree:
  - same 208 check names and verdicts;
  - same values that depend on the random seed: smallest trainable gradient
    6.796e-04;
  - largest error at most 1.97e-15, against a tolerance of 1e-10.

### Interpretation
- Every condition D-041 set for D-023 now has recorded evidence in the project
  tree.
- **D-042 is proposed:** CONFIRMED, narrow scope (simulator numerical parity
  under the recorded configurations), technical classification PASS WITH
  CAVEATS.
- **Formal status: D-023 remains OPEN** until D-042 is approved and recorded.
- The E/F final-ω slots are unused but remain in the (L, n, 3) weight array.
  The current code excludes them from `trainable_indices()` and every
  parameter count. Phase 6 must preserve this in its model and optimizer
  (D-042 caveat 7).

### Limitations
1. One random point per configuration (24 points).
2. Parameter-shift only. `backprop` and `adjoint`, which are recommended for
   training, are untested against the reference.
3. pip-style environments only. The conda `environment.yml` has still not been
   built.
4. Results are tied to the specific versions. Linux and Windows are separate
   configurations.
5. Not tested:
   - re-uploading switched off;
   - depth 4;
   - shots;
   - noise;
   - `TorchLayer`;
   - batching;
   - training;
   - the hybrid model.
6. The Windows run was single, at default threading. Its environment record
   is transcribed, not captured.
7. The stale BLOCKED / exit-77 wording (D-041 caveat 7) has not yet been
   updated. That is deferred until D-042 is approved.

### Still open
- **D-023:** formally OPEN until D-042 is approved and published in the
  adoption commit. It becomes CONFIRMED and closed only on that
  publication.
- **D-005:** ChEMBL sufficiency. OPEN, unaffected by this session.
- D-022 remains ASSUMPTION; the D-037 encoder-size risk is unresolved.

### Next
1. Review D-042. If it is approved, publish everything below in one reviewed
   commit. Historical records are not edited.
   - the Windows evidence;
   - D-042;
   - this entry;
   - the INTEGRATION_NOTES addendum and manifest;
   - the forward-facing wording updates that D-041 caveat 7 lists.
2. **Next project gate: Phase 1 / D-005** on a networked machine, per
   `docs/LOCAL_EXECUTION_GUIDE.md` §4. No later phase is started.

---

## 2026-12-02 — Session 5 (D-023 verification)

**Scope.** This work is **not a model-performance evaluation**. It is **not
evidence of quantum advantage**. It **does not open the molecular-data or
modelling gate**. It is **only the correction of the PennyLane parity test
harness and its verification on two devices**. **D-005 remains OPEN,
independently.** No training, no ChEMBL retrieval, no feature extraction, no
generation, no Git operation.

### Attempted
Close the environment side of D-023 in an isolated environment. Installed
into a new pip venv `/tmp/claude-0/kpc2-venv-py311`, built from the system
Python 3.11 without system site-packages: NumPy 2.4.6, SciPy 1.17.1,
PennyLane 0.45.1, PennyLane-Lightning 0.45.0 (binary wheels only; 22 packages
in the freeze record). Versions verified against
`scratchpad/kpc2_py311_freeze.txt` and `scratchpad/testlogs/env_verify_py311.log`
(Python 3.11.18). Not conda, not `environment.yml`. Torch and RDKit not
installed: the parity test imports neither.

Then, in order: run the original test; diagnose its failure (D-023A); correct
it in a separate copy (D-023B); transfer the correction to the canonical test
in the session working copy `run_copy` (D-023C); repeat on a second device
(D-023D).

### Results
Technical test results only — no predictive or model result exists.

- **Original test: exit 1.** One measurement check passed (1.11e-16), then
  `IndexError` at the Jacobian. Not exit 77 (PennyLane was installed) and not
  a pass.
- **D-023A diagnosis.** Plain-ndarray weights are not trainable to
  PennyLane's autograd layer → empty `(0,)` Jacobian. With trainable weights
  but the plain `np.array(...)` wrapper → correct shape, **all zeros**.
  Identical on `lightning.qubit` and `default.qubit`.
- **D-023B, corrected copy, `lightning.qubit`:** 24 configurations, 208
  checks, **208/208, exit 0**, two runs.
- **D-023C, canonical test in `run_copy`:** **208/208, exit 0**, three runs
  (one default threading, two with `OMP_NUM_THREADS=1`). Negative control
  with each D-023A defect re-inserted: exit 1 (24/208, 72/208); no
  Jacobian-dependent check passed or was skipped.
- **D-023D, `default.qubit`:** **208/208, exit 0**, two runs, bitwise
  identical to each other.
- Maximum error of each device against its own NumPy reference:
  **1.33e-15**; tolerance **1e-10**. D-017 zero groups, `rz_ry` dead-ω
  (exactly 0) and trainable-non-zero (min 6.796e-04) identical on both
  devices.

### Interpretation
- The D-023 blocker was environmental (no PennyLane) **and** a harness defect
  that would have surfaced on any machine with PennyLane installed. The
  defect also meant the old dead-ω check could have passed on an all-zero
  Jacobian; the new guards make that impossible.
- With the harness corrected, the NumPy reference and PennyLane agree to
  ~1e-15 on two independent statevector devices. **Technical
  classification: PASS WITH CAVEATS.**
- **Formal D-023 status: OPEN** (D-041). The evidence is in the session
  scratchpad, not in the repository, so it does not yet meet the CONFIRMED
  standard.
- Reproducibility note: `lightning.qubit` varies at ULP level under default
  multithreading; **`OMP_NUM_THREADS=1` makes it bitwise reproducible.**
  `default.qubit` is bitwise reproducible with no setting.

### Limitations
1. One random point per configuration; parity at sampled points, not a proof
   of equivalence.
2. Both devices used the same parameter-shift rule.
3. pip venv, not conda; the full `environment.yml` environment has not been
   built or verified.
4. Valid for the tested version set only (Python 3.11.18, NumPy 2.4.6,
   SciPy 1.17.1, PennyLane 0.45.1, PennyLane-Lightning 0.45.0).
5. The corrected test exists only in `run_copy`; the archive and the user's
   local project still have the defective test, which exits 1 with PennyLane
   installed.
6. Evidence not yet in the project tree.
7. `README.md`, `docs/PROJECT_PLAN.md`, `docs/LOCAL_EXECUTION_GUIDE.md` and
   the `src/quantum/pennylane_circuit.py` docstring still describe D-023 as
   BLOCKED / exit 77. Not changed in this session.

### Still open
- **D-023** — formally OPEN pending evidence transfer (D-041).
- **D-005** — ChEMBL sufficiency. OPEN, unaffected by this session; EBI is
  still unreachable from this environment.
- D-022 remains ASSUMPTION; D-037 encoder-size risk unresolved.

### Next
1. Copy the D-023A–D evidence into the project tree and transfer the
   corrected test to the user's local project (separate task, needs
   approval).
2. Update the stale BLOCKED / exit-77 wording in the other documents once
   D-023 is formally closed.
3. D-005 on a networked machine, per `docs/LOCAL_EXECUTION_GUIDE.md` §4.

---

## 2026-12-02 — Session 4 (Phase 9A.1): scope correction, small-data audit

### Attempted
Resolve the Phase 9A multiple-testing scope, audit the bootstrap evidence from
raw samples, reconcile a reported correlation discrepancy, cost the encoder for
a small dataset, and make the execution guide usable on Windows.
**No training, no retrieval, no generation.**

### Repo state — verified, not assumed
0 commits, 0 tracked files, 0 remotes, 57 files on disk. Nothing reset,
deleted, committed or pushed.

### Scope error found and corrected (D-032)
Phase 9A applied BH to the 32 **uniform** contrasts only, because that is where
Phase 8B's headline was made. But the recommended architecture uses
**small-angle** initialization, so that was the wrong family to report.

| family | m | BH sig | >1 | <1 | BY sig |
|---|---|---|---|---|---|
| primary small-angle | 32 | **21** | 17 | 4 | 21 |
| secondary uniform | 32 | 18 | 15 | 3 | 16 |
| sensitivity combined | 64 | 39 | 32 | 7 | 37 |

All three BH results match the independent cross-check values exactly. BY added
because readout heads are shared within a qubit count; it leaves the primary
family unchanged.

### Bootstrap evidence verified from raw samples (D-033)
128 arrays of shape (200,8); every aggregate, both CI endpoints and every
p_boot re-derived with **max difference 0.000e+00**; 4000 replicates confirmed;
0/64 internal inconsistencies. **Pairing verified by regenerating two
conditions from scratch** — weights, features and both arms — reproducing the
stored arrays exactly.

### Correlation discrepancy resolved (D-034)
Same statistic, different subsets: the report quoted the uniform-only median
(0.014) without saying so; the reviewer computed all 64 rows (0.041). Neither
changed. Added a less noisy all-heads version (median +0.028).

### A second error in my own Phase 9A guide (D-036)
It said `PYTHONHASHSEED=0 python -I ...`. Isolated mode implies `-E` and
discards `PYTHON*` variables — demonstrated empirically. Doubly wrong: the
parity test needs no pinned seed anyway. The guide also told the user to
`git clone` a repository with no remote.

### Small-data risk costed (D-037)
At n=6 depth 2, with 150-300 compounds the current encoder `d->256->64->6` is
~592,619 parameters = **~3,951 per compound**. Options B (36,123), C (13,531)
and D (fold-local PCA, **37 total**, quantum block 81.1% of the budget) are
costed. No encoder selected — D-005 is OPEN and the descriptor count is
unmeasured.

### Matched-block correction (D-038)
The proposed 66-parameter control is exact — **but 66 is the depth-4 size.** At
the depth-2 default the quantum block is **30**, so the control must be
`Linear(6,2,bias=False)+Linear(2,6,bias=True)`. Also specified what was missing:
`tanh` hidden activation (without it the block is a rank-h linear map) and
`tanh` output (to match the quantum arm's [-1,1] range).

### Architecture claim narrowed (D-039)
At n=6: depth 1 omission REDUCES variance (all 4 cells), depth 2 INCREASES it
(all 4 cells, both schedules and both inits), depth 4 is schedule- and
init-dependent, depth 8 shows nothing. Depth 2 stays the provisional default —
now supported by both initializations. The final ring must not be described as
something to omit unconditionally.

### Still blocked
D-023 (PennyLane parity, exit 77) and D-005 (no ChEMBL data). Both user-side
environment tasks.

### Next
Not another audit. The user runs the rewritten Windows guide and returns the
parity output plus raw ChEMBL artifacts. (D-040)

---

## 2026-12-01 — Session 3 (Phase 9A): verification, accounting, feasibility

### Attempted
Verify Phase 8B independently, settle parameter accounting before Phase 5,
and re-test both environment gates. **No training, no retrieval, no
generation** — this was a validation phase by design.

### Repository audit — CONFIRMED
0 commits, no remotes, nothing deleted or overwritten. All Phase 8/8B
artifacts present and unmodified. Suites: 10/10, 20/20, 28/28; parity exits 77.

### Phase 8B verification — all seven claims arithmetically correct
Recomputed from the committed CSV/JSON without reading the report prose
(`scripts/11_audit_phase8b.py`). Proxy-vs-full readout, omega inactivity,
72->66, the 14/32 count, init ratios, head variability and the 1.28x band all
reproduce exactly.

### But three real problems found

**1. The Phase 8B experiment is NOT reproducible (D-024).** Its seeds come
from Python's `hash()` of strings, salted per process. Four fresh interpreters
gave 44447 / 88118 / 96325 / 72299 for the same string. The committed CSV
cannot be regenerated. My own defect, from the previous session.

**2. No sample-level data was ever written**, so bootstrap CIs were impossible
from the artifacts. Rather than report a dead end, Phase 9A re-ran the key
contrast with raw per-initialization gradients saved to .npz.

**3. "14/32, all in the same direction" does NOT survive (D-025).** With a
different seed, a paired design, 4000-resample bootstrap CIs and BH-FDR:
18/32 significant, but **15 higher and 3 LOWER**. All three reversals are at
n=6 — the proposed operating point. What survives is the depth tendency
(median 2.46x at depth 1-2 vs 1.07x at depth 4-8); what does not is that
removing the final ring always helps.

Incidental: pairing gained almost nothing (median correlation 0.014), so the
unpaired design was not the main weakness — the seeds were.

### Parameter accounting — the central finding (D-027)
| component | params (n=6, depth 4, D=200) |
|---|---|
| quantum circuit | 66 |
| readout Linear(6,1)+bias | 7 |
| classical encoder | 592,582 |
| **total** | **592,655** |

The quantum block is **0.011%** of the model. "66 parameters" is the quantum
block only and must never be quoted as the model's size. Consequently
end-to-end parameter matching has almost no power to test the project's
hypothesis; **matched-block is adopted as the primary protocol** (D-028), with
an exact 66-parameter classical replacement:
`Linear(6,5,bias=False)+Linear(5,6,bias=True)`.

### Other corrections
- **"Hardware-friendly" withdrawn (D-026).** The emitted gate list shows the
  range-1 ring includes the wraparound (0,5): only 5 of 6 pairs are
  nearest-neighbour on a linear chain. UNVERIFIED until a backend is chosen
  and the circuit transpiled. No backend selected, by design.
- **D-022 amended (D-029):** at n=6, removing the final ring helps at depth 2
  and is null or adverse at depth 4. Depth 2 becomes the default; depth 3-4 is
  an explicitly labelled ablation. D-022 stays ASSUMPTION.

### PennyLane — gate sequence verified, numerics still BLOCKED (D-030)
A recording shim captured the gate list `apply_circuit` emits; replaying it
through the validated NumPy primitives reproduced the reference statevector
with **max error 0.00e+00** across all 6 architectures (6/6 checks). This
establishes control flow, gate order, wire assignment and parameter ordering
— not PennyLane's numerics. **D-023 stays OPEN.**

### Built
`scripts/11_audit_phase8b.py`, `scripts/12_paired_reanalysis.py`,
`scripts/13_architecture_accounting.py`, `scripts/14_pennylane_source_parity.py`,
`reports/phase9a_audit_note.md`, `docs/LOCAL_EXECUTION_GUIDE.md`,
`reports/phase9a/` (paired CSV, raw .npz, provenance, claim audit,
parameter accounting, source-parity JSON).

### Still blocked
- PennyLane numerical parity (D-023) — not installed, pip/conda unavailable.
- ChEMBL (D-031) — `www.ebi.ac.uk` refused by egress policy. `data/` holds
  only `.gitkeep`. D-005 cannot be applied.

### Next
Both blockers are environmental, not scientific. The user runs
`docs/LOCAL_EXECUTION_GUIDE.md` on a networked Python 3.11 machine and returns
the parity output plus raw ChEMBL JSON with provenance. Phase 9B then applies
D-005 to real counts and, only if it passes, begins Phase 2.

---

## 2026-12-01 — Session 2 (Phase 8B): full-readout audit; a Phase 8 finding retracted

### Attempted
Close the gap Phase 8's own report flagged: it measured a single-observable
proxy rather than the architecture's actual full measurement vector and
classical readout.

### Repository audit — CONFIRMED
No commits; nothing deleted or overwritten; historical suites still pass
(10/10 simulator, 20/20 filters). `numpy_sim.py` unchanged.

Verified `numpy_sim` against PennyLane's SOURCE (fetched, not recalled):
`Rot = RZ(omega) RY(theta) RZ(phi)` matches; the CNOT ring matches; the
default range schedule `(l mod (n-1)) + 1` matches. PennyLane's *docstring*
says `r = l mod M`, contradicting its own source — the source is
authoritative.

Two real discrepancies found:
1. The measurement was wrong for the architecture (one scalar vs n values).
2. Phase 8 disabled the final ring with `ranges=[n]`, which **PennyLane
   rejects** (`r % n_wires == 0`). That configuration was never expressible
   in PennyLane.

Also established: every Phase 8 condition used the **cycling** default
schedule, not a fixed range-1 ring. Only depth-1 used range 1. Phase 8B
carries both schedules as separate, labelled arms.

### Main finding — a Phase 8 conclusion is RETRACTED
**The depth-1 "structurally untrainable parameter" does not exist under the
real readout.** Head-averaged variance 1.8e-2 to 1.4e-1 at depth 1, against
~1e-32 for the proxy. Only `<Z_0>` loses dependence on that parameter;
`<Z_1>` carries a gradient of -0.42. The Heisenberg derivation in D-010 was
correct; it described a cost function the architecture does not use. (D-016)

### Second finding — a real dead parameter, found where the brief predicted
**The final layer's `RZ(omega)` is exactly unobservable — in every variant,
with or without a final entangling ring.** Stronger than the brief expected.
CNOT is Clifford, so an all-Z measurement stays diagonal under
back-propagation, and `RZ` is diagonal. Gradients 2.8e-16; strict and soft
thresholds give identical counts, so exactly zero rather than small. Costs
`n` of `3nL` parameters (8-33%). Removing it costs **zero** expressivity
(`max |z_3p - z_2p| = 4.4e-16`). (D-017, D-018)

This matters beyond tidiness: Phase 5's parameter-matched classical control
is only fair if the quantum parameter count is honest.

### Other results
- Removing the final ring still recommended, on **new** grounds: it raises
  gradient variance (14/32 conditions beyond noise, all same direction;
  median 4.5x at depth 2, up to 10.8x). Phase 8's justification was void.
  (D-019)
- Concentration in qubit count reproduced under the full readout: decay
  2.8-5.3x per two qubits (head-averaged) or 1.9-2.9x (readout-independent).
  Stated as "consistent with exponential concentration over 4-10 qubits" —
  four qubit counts establish no universal law. (section 7 of the report)
- Small-angle init: direction confirmed, magnitude corrected from the proxy's
  2-35x to a median near 3x, max ~8x. (D-020)
- **Readout-head sensitivity is large**: variance varies up to 43x across 8
  independently drawn heads at the same condition. Any single-head diagnostic
  is unreliable. (D-021)

### Built
- `src/quantum/reference_circuit.py` — corrected circuit; full `z` vector;
  explicit `entangle_final_layer`; `final_rot` in {full, rz_ry}; schedules
  validated against PennyLane's rule; 6 architectures as a controlled 2x3
  factorial.
- `src/quantum/pennylane_circuit.py` — PennyLane implementation from
  elementary ops, identical ordering. **Never executed.**
- `scripts/08b_full_readout_diagnostics.py` — 192 + 108 conditions, 200/25
  initializations, 8 readout heads. 125 s + 151 s.
- `scripts/test_reference_circuit.py` — 28/28, including the omega
  invariance test and a parameter-disconnection census.
- `scripts/test_pennylane_parity.py` — conditional; exits 77 (BLOCKED).
- `scripts/10_plot_phase8b_figures.py`, `reports/phase8b_architecture_audit.md`.

Two assertions in the new test file were FALSIFIED by their own test and
corrected in place, with the falsification documented in the file: that a
final ring would revive `omega`, and that the corrected architectures would
have zero dead parameters (the 3-param ones retain the final omegas).

### Recommended Phase 9 ansatz
Architecture F: 6 qubits, depth 2-4, RY re-uploading every layer, fixed
range-1 ring omitted after the final rotation layer, full `Rot` earlier,
`RZ(phi)RY(theta)` final, `<Z_q>` on all qubits into `Linear(n,1)`,
`0.01*randn` init. **66 trainable parameters at n=6, depth 4** — the number
Phase 5 must match. (D-022)

### Still blocked / not done
- **PennyLane cross-validation: BLOCKED.** No document may claim it. (D-023)
- ChEMBL retrieval: still blocked; untouched this session, by design.
- Shot noise and hardware noise: NOT IMPLEMENTED.
- Training-time gradient behaviour: NOT IMPLEMENTED (initialization only).
- Whether the range-1 schedule genuinely concentrates more slowly at n >= 8,
  or that is sampling noise across only four qubit counts.

---

## 2026-12-01 — Session 1: Phase 0 complete, Phase 1 blocked, Phase 8 partially done

### Attempted
Phase 0 (environment inspection, project structure, documentation) and
Phase 1 (ChEMBL target identification and data feasibility).

### Environment findings — CONFIRMED
- Python 3.13.18, 2 CPU cores, 7 GiB RAM, 30 GiB free disk, no GPU.
- Present: numpy 2.5.3, pandas 3.0.5, scikit-learn 1.9.1, scipy 1.18.1,
  matplotlib 3.11.2, requests 2.34.2.
- **Missing: rdkit, torch, pennylane**, plus lightgbm/xgboost, qiskit, selfies.
- `www.ebi.ac.uk` → HTTP 403 `connect_rejected` from the egress proxy
  (policy refusal, not transient; not retried).
- `pypi.org` → DNS resolution failure, so nothing could be installed.
- No pre-existing repository or prior work to preserve; structure created clean.

Artifact: `reports/preflight.json`.

### Consequence
**Phase 1 was not executed.** No ChEMBL target ID, record count or dataset
size is asserted anywhere in this repository. The retrieval code is written
and reviewable but unrun. Inventing plausible values was the available
shortcut and was rejected — it would have produced a repository that looks
finished and is scientifically void.

### Built (written, unrun — needs network + RDKit)
- `src/chembl/client.py` — provenance-recording client; immutable timestamped
  raw files; pagination; ChEMBL release capture; retry on transient statuses;
  hard failure on policy refusals.
- `scripts/01_discover_targets.py` — searches 8 terms, writes all candidates
  with organism and UniProt accession, **refuses to auto-select a target**,
  emits a sign-off template.
- `scripts/02_fetch_activities.py` — probes the live activity and assay schema
  and records observed field names **before** any filter is applied; retrieves
  IC50 and Ki into separate files.
- `src/preprocess/standardize.py` — RDKit pipeline preserving stereochemistry
  and provenance; duplicate aggregation that flags rather than drops; scaffold
  folds.

### Built and tested (runs here)
- `src/quantum/numpy_sim.py` — dependency-free statevector simulator.
  **10/10 validation checks** against closed-form values, including
  parameter-shift vs finite differences (max error 2.4e-10).
- `src/preprocess/filters.py` — audited filter chain. **20/20 checks** on
  synthetic fixtures; audit-trail arithmetic and chaining asserted; a missing
  confidence field is verified to be *recorded as skipped*.
- Scaffold splitter — no scaffold spans two folds; balanced (30/25/24/24/24);
  complete coverage; deterministic.
- `scripts/00_preflight.py` — per-phase verdict on any environment.

### Phase 8 executed in full (dataset-independent)
80 conditions × 200 initializations = 16 000 exact parameter-shift gradients,
52 s. Full write-up: `reports/gradient_diagnostics.md`.

1. **Architecture bug found.** At depth 1 with a local readout, the layer-0
   qubit-0 parameters have **exactly zero** gradient (~1e-32) for n = 4, 6, 8,
   10 and both initializations. Cause: a full CNOT ring maps `Z₀ → Z₁…Z_{n−1}`
   in the Heisenberg picture, removing all support on qubit 0. Verified three
   independent ways. **Fix:** omit the final layer's entangling gates —
   restores the gradient to ~3e-1. (D-010, D-011)
2. **The local-observable mitigation does not apply here.** Local/global
   variance ratios 0.3-1.3x with identical decay rates. Cerezo et al.'s result
   concerns observables that stay local after back-propagation; a full ring per
   layer destroys that. The local readout is still fine — but must be justified
   as a richer readout, not as plateau mitigation. (D-010)
3. **Var ∝ 2^−n already at 4-10 qubits** (~4x per two added qubits). Depth
   saturates past 2-4 layers; qubit count drives the decay. 4-6 qubits remain
   workable because the *absolute* variance (~1e-2) is large enough — not
   because concentration is absent. (D-012)
4. **Small-angle init gives 2-35x larger gradient variance**, biggest gain at
   low depth and high qubit count. (D-013)

### What this does not establish
Nothing about predictive accuracy — no molecule was involved. Nothing beyond
10 qubits or depth 16. Nothing about trainability under shot or hardware noise
(exact noiseless simulation). Nothing about the optimization trajectory
(initialization only). The cost used was a single `⟨Z₀⟩` proxy rather than the
architecture's full summed readout.

### Next session, in order
1. Unblock `www.ebi.ac.uk`, or run scripts 01-03 locally and commit the raw
   JSON plus provenance sidecars.
2. Build the environment from `environment.yml`; confirm with the preflight.
3. Run target discovery; verify UniProt accessions **by hand**; write
   `config/targets_confirmed.json`.
4. Probe the activity schema; read it; only then enable the confidence filter.
5. Retrieve IC50 and Ki separately; run the filter chain; publish the audit
   table.
6. Apply the D-005 decision rule to the unique-compound count; record the
   outcome here before proceeding.
7. Re-run Phase 8 with the real summed readout and the no-final-ring ansatz;
   cross-check PennyLane against `numpy_sim.py` to ~1e-10.

### Open questions
- Does KPC-2 have enough usable data for single-target modelling? (D-005)
- Which confidence field actually exists on the ChEMBL activity endpoint? (D-007)
- Do the measurements come from comparable assay series? Unanswerable until
  assay descriptions are retrieved.
- Does the larger initial gradient from small-angle init improve final
  accuracy, or only the first steps? (D-013)
