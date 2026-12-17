# Results

This file states what the project found. Every number is read from a committed
artifact and cited by file and by the decision (`D-0xx`) that governs it; see
`docs/SCIENTIFIC_DECISIONS.md` for the decisions and `docs/RESEARCH_LOG.md` for
the chronology. Nothing here is estimated or recalled from memory.

The project asked **one** comparative, pre-registered question (D-064):

> On a single fixed test set, trained under one frozen protocol, does a compact
> hybrid quantum–classical model achieve a lower prediction error than a
> **parameter-matched** classical control in the **low-data** regime?

It is a *methods* question, decided by a pre-registered statistical criterion,
not a claim about quantum chemistry, about the original disease target, or about
quantum advantage. The scope constraints (D-053 comparative-only, D-065
conditional-on-the-fixed-test-set, D-015 no quantum-advantage claim, D-073
estimand caveats) are stated inline wherever a number is reported and are not
optional readings of the result.

There are three findings, reported separately because they are independent.

---

## Finding 1 — Two pre-registered negative feasibility results

Both are genuine results. A pre-registered go/no-go rule was written before the
counts were known, the counts failed the rule, and the project stopped the line
of work the rule governed. Reporting a negative is the point of pre-registering.

### 1a. The original target (KPC-2) has too little usable data for single-target modelling

KPC-2 β-lactamase (CHEMBL6132) was retrieved from ChEMBL_37. An audited
12-stage count gives **5 unique usable IC50 compounds** (and 2 usable Ki),
far below any defensible single-target modelling threshold.

- Source: `docs/PROJECT_PLAN.md` (§ "the audited 12-stage count gives **5**
  unique usable"); decision **D-045** (`docs/SCIENTIFIC_DECISIONS.md`), which
  closes data feasibility (D-005) **NEGATIVE**.
- Consequence: single-target KPC-2 modelling is **not defensible** and was not
  attempted. No `kpc2_*` model artifact was ever produced (D-045).

### 1b. A pre-registered benchmark search over 28 serine-β-lactamase targets found no qualifier

To obtain a *data-rich* target on which to run the methods comparison honestly,
a selection rule was pre-registered (**D-049**): a benchmark target must have
**≥ 300** unique usable IC50 compounds. The rule was applied twice:

- Original 7-enzyme pool → **0 qualifiers** (D-049 application, 2026-12-15).
- Expanded **28-target** serine-β-lactamase pool (**D-051**) → still
  **0 qualifiers** at the ≥ 300 threshold (D-051 application, 2026-12-15).
- The best-populated candidate was **AmpC β-lactamase (E. coli)** with
  **199 unique usable IC50 compounds** (412 raw records; 45 multi-measurement;
  8 flagged high-spread), in the `150–299` feasibility band.
  Source: `reports/d005_feasibility_benchmark_AmpC_Ecoli.json`,
  `reports/d005_benchmark_selection.json` (`n_candidates = 28`,
  `n_qualifiers = 0`, `escalate_to_owner = true`).

Because no β-lactamase target qualified, the project did **not** force a
comparison on an under-powered β-lactamase dataset. The methods question was
instead carried out on an unrelated **data-rich** target used purely as a
methods testbed (BACE-1, human, CHEMBL4822): 8066 compounds split into a
training pool of 6452 and a fixed test set of 1614 (D-056 selection; D-064
fixed test = fold 0). **This is a methods benchmark, not a KPC-2 result, not an
antibacterial result, and not a claim about BACE-1 pharmacology** (D-053).

---

## Finding 2 — Method and diagnostic contribution (ansatz gradients, honest parameter counting, numerical parity)

These results are dataset-independent: they concern the ansatz, the observable,
and the initialization, and were validated to machine precision. They also
include a deliberately recorded **self-correction**, which is part of the
contribution.

### 2a. A verified gradient mechanism, and the proxy-artifact lesson

Measuring `⟨Z₀⟩` after a **full** range-1 CNOT ring makes a layer-0/qubit-0
parameter have *exactly zero* gradient (variance ~1e-32, i.e. floating-point
zero). The mechanism is Heisenberg-picture propagation: the ring maps
`Z₀ → Z₁Z₂…Z_{n−1}` (because `Z₀² = I`, qubit 0 cancels), so the measured
operator has no support on qubit 0. Verified three independent ways
(redrawing `w[0,0,:]` leaves `⟨Z₀⟩` fixed to 2.2e-16; `⟨Z₀⟩` after the ring
equals `⟨Z₁Z₂Z₃⟩` to 6.9e-17 at n=4). Source: `reports/gradient_diagnostics.md`
Finding 1; decision **D-010**.

**Self-correction (D-016).** This was then shown to be a *proxy artifact*: the
architecture does **not** measure `⟨Z₀⟩` alone — it measures every qubit and
combines them with `Linear(n_qubits, 1)`. Under that full readout the parameter
is alive (head-averaged gradient variance 1.8e-2–1.4e-1 at depth 1, n=4–10).
What survives from D-010 is the Heisenberg derivation; what does **not** is the
claim that the architecture has an untrainable parameter. The recorded lesson:
*a diagnostic measured on a proxy for the real objective can produce a
confident, mechanistically explained, entirely real finding about something the
model does not do* (`reports/phase8b_architecture_audit.md` §4; **D-016**).

### 2b. An exactly inert final parameter → an honest two-parameter final layer

The final layer's `RZ(ω)` is **exactly** unobservable, with or without a
trailing entangling ring: CNOT is Clifford and keeps an all-Z measurement
diagonal under back-propagation, `RZ(ω)` is diagonal, and diagonal operators
commute, so the derivative vanishes identically. Evidence: full measurement
vector invariant to 5.6e-16 under perturbation; parameter-shift gradient
2.8e-16 (2.2e-16 across architectures A–D and depths 1–4); strict (1e-13) and
soft (1e-8) inactivity thresholds give identical counts (so these parameters
are exactly zero, not small). Source: `reports/phase8b_architecture_audit.md`
§C, `scripts/test_reference_circuit.py` (28/28); decision **D-017**.

The two-parameter final layer (`RZ(φ)` then `RY(θ)`, no trailing `RZ(ω)`;
architecture `F_corr_range1_2p`) therefore realizes the **same function class**
— verified `max|z_3param − z_2param| = 4.4e-16` — at `n` fewer parameters out
of `3nL`. The decisive reason to remove it is **bookkeeping, not performance**:
the central comparison is only fair if the quantum parameter count is honest;
counting `n` inert parameters would hand the hybrid a free capacity advantage
(**D-018**). Removing the final entangling ring is kept on independent grounds
— it *raises* gradient variance (median 2.8× at depth 1, up to 10.8×) — not on
the (voided) dead-parameter grounds (**D-019**).

### 2c. Concentration is already measurable at 4–10 qubits; small-angle init helps

- Gradient variance decays **~2^−n** in the tested range (a factor ~4 per two
  added qubits at depth 4); qubit count, not depth, drives the decay, and depth
  saturates beyond 2–4 layers. The absolute variance at n=4–6 (~1e-2) is still
  optimizable — the project's small-qubit choice is supported by magnitude, not
  by an absence of scaling (`reports/gradient_diagnostics.md` Finding 3).
- Small-angle (`0.01·randn`) initialization increases initial gradient variance
  **2×–35×** over `U(0,2π)`, largest for shallow circuits with more qubits
  (Finding 4). This is why the frozen protocol uses small-angle init (D-071).
- The local-observable "mitigation" (Cerezo et al. 2021) does **not** apply to
  this ansatz at these sizes: after even one full entangling ring the single-Z
  measurement is no longer local in the Heisenberg sense (Finding 2). The local
  readout is justified by richer readout capacity, **not** as plateau
  mitigation.

**Not claimed:** that barren plateaus are "prevented" or "solved" (measurements
are at initialization only), anything beyond 10 qubits or depth 16, or any
statement under shot/hardware noise (`reports/gradient_diagnostics.md`,
"What these results do and do not license").

### 2d. Numerical parity to machine precision

The dependency-free NumPy simulator matches PennyLane element-by-element
(`Rot`, entangler, default ranges, qubit ordering), verified against
PennyLane's source rather than its (self-contradicting) docstring
(`reports/phase8b_architecture_audit.md` §1.2). Validation suites:
`numpy_sim` 10/10 (parameter-shift vs finite differences, max err 2.4e-10),
`reference_circuit` 28/28 (max err 6.1e-10). The numerical-parity decision
**D-042** confirms this with a narrow, explicitly scoped claim. The batch
vectorized fast path used for training is parity-checked to machine precision
against the reference circuit **and** PennyLane at both n=4 and n=8
(`scripts/test_hybrid_vectorized_parity.py`,
`scripts/test_hybrid_vectorized_parity_n8.py`): e.g. at n=8, forward vs
reference 3.3e-16, adjoint VJP vs parameter-shift 6.7e-16, full-MSE gradient vs
finite differences 1.9e-10.

---

## Finding 3 — The pre-registered hybrid-vs-classical comparison

### Setup (frozen before any arm was trained)

- **Both arms, `3nL + 1` vs `2nh + 2n + 1` trainable parameters, matched.** The
  hybrid is AngleEmbedding(RY) → architecture F (range-1 ring, L=2, 2-parameter
  final layer) → `⟨Z_q⟩` for all qubits → shared `Linear(n,1)` readout. The
  classical control is `Linear(n→h)` → tanh → `Linear(h→n)` → tanh → the same
  readout, with hidden width `h = (3L−2)/2 = 2` for L=2, chosen **to equate the
  parameter counts**, not for performance. At n=4 both arms have **25 == 25**
  parameters; at n=8 both have **49 == 49** (D-071; re-derived from source for
  n=8 in D-074).
- **One frozen training protocol** for both arms: full-batch Adam, LR 1e-2,
  20% seeded inner-validation early stopping (patience 200, restore best),
  per-subsample median-impute + standardize (D-067b), small-angle quantum init
  / Glorot classical block (D-071).
- **One frozen success criterion** (D-064): per subsample size `n`, the paired
  difference `diff = RMSE_classical − RMSE_hybrid` (diff > 0 ⇒ hybrid better)
  over R=45 matched repeats (D-066), two-sided Wilcoxon, Benjamini–Hochberg at
  α=0.05, with `dz` and bootstrap CIs. Verdicts: SUPPORTS / FAVORS_CLASSICAL /
  INCONCLUSIVE_NULL / MIXED.
- **The estimand is conditional on one fixed test set** (fold 0, 1614
  compounds; D-065). It does **not** generalize to new molecules; a test-set
  bootstrap (B=1000) accompanies every point.

### 3a. Primary result (n=4): verdict **MIXED**

Both arms pass the validity gate (classical gate RMSE 1.1419, hybrid 1.1477,
floor 1.2142; `reports/d064_paired_test.json`). The per-`n` paired test:

| n | median diff [95% CI] | dz | q(BH) | direction |
|---:|---|---:|---:|:--|
| 25 | −0.8339 [−0.9465, −0.6357] | −1.53 | 5.1e-13 | classical better |
| 50 | −0.4264 [−0.5425, −0.3646] | −1.62 | 3.4e-13 | classical better |
| 100 | −0.2071 [−0.3551, −0.1504] | −1.16 | 2.8e-12 | classical better |
| 200 | −0.0770 [−0.1006, −0.0538] | −0.74 | 9.6e-08 | classical better |
| 400 | −0.0295 [−0.0425, −0.0184] | −0.90 | 9.6e-08 | classical better |
| 6452 | +0.0057 [+0.0047, +0.0078] | +0.90 | 2.1e-08 | hybrid better (tiny) |

Source: `reports/d064_paired_test.json` (`primary.verdict_bh = MIXED`).
The verdict is **MIXED** because the classical control is better at **every
low-data point** (n = 25…400, all significant), while the hybrid is better by a
**hair** only at the whole-pool point n = 6452 (median diff +0.0057 pIC50
units). **In the low-data regime the comparison favours the classical
control.**

**Estimand caveats (D-073), stated as required:** at n = 25 the inner
validation fold is only ~5 compounds; at n = 6452 the "subsample" **is** the
entire training pool, so that row carries no subsample-draw variance and is a
different estimand from the low-data rows. The n = 6452 advantage is inside
test-set noise: its D-065 test-set bootstrap (B=1000) 95% CI for the median
difference is **[−0.0085, +0.0204]** (bootstrap mean +0.0060), which **includes
zero** — i.e. resampling the fixed test set can move the sign of the only point
where the hybrid leads (`reports/d064_paired_test.json`,
`d065_test_set_bootstrap.per_n` n=6452). It must not be read as a low-data
advantage, and on this test set it is not a robust advantage at all.

### 3b. Sensitivities — all consistent with the primary

Five pre-registered one-knob retraining sensitivities on the low grid, plus two
exclusion sensitivities, do not overturn the picture
(`reports/d064_sensitivities.json/.md`, `reports/d064_paired_test.json`):

| sensitivity | low-grid verdict |
|---|---|
| epochs = 5000 (confound-relieved, see 3c) | FAVORS_CLASSICAL |
| quantum init 0.005 | FAVORS_CLASSICAL |
| quantum init 0.02 | FAVORS_CLASSICAL |
| LR 1e-3 | FAVORS_CLASSICAL |
| LR 3e-3 | FAVORS_CLASSICAL |
| D-059 exclude flagged compounds | MIXED (unchanged) |
| D-061 exclude cross-assay compounds | MIXED (unchanged) |
| D-072 classical small-angle init | MIXED (unchanged) |

These inform interpretation only; the D-064 **primary verdict stays MIXED** and
nothing is re-interpreted (D-064, D-073(c)).

### 3c. The epoch-ceiling confound was identified and relieved

A post-hoc observation (D-073(c), not pre-registered and labelled as such): at
the original 3000-epoch ceiling many hybrid runs had not converged, confounding
"classical wins" with "hybrid under-trained". Re-running the low grid at
**5000 epochs** relieves it — the ceiling-hit rate falls and the verdict is
still **FAVORS_CLASSICAL** (`reports/d064_sensitivities.md`, `epochs5000`). So
the low-data disadvantage is not merely an artifact of stopping too early.

### 3d. Extension (n=8, D-074): verdict **FAVORS_CLASSICAL** — a separate, additive result

To address the objection that *the hybrid lost only because 4 descriptors were
a bottleneck*, a **new, owner-approved, pre-registered** decision (D-074 — not a
triggered D-070; the D-068 gate passed comfortably) re-ran the entire frozen
protocol at **n = 8 qubits / 8 a-priori descriptors**, with the parameter match
re-derived from source (**49 == 49**), the D-068 representation gate re-applied
to the 8-descriptor representation (PASS, 16.66% reduction), and everything else
in D-071/D-064/D-065/D-066 held exactly. The low grid only (n = 25…400) was run;
**n = 6452 was deliberately not run** (D-074 pre-registration,
`reports/d074_prereg.json`).

Both arms pass the n=8 validity gate (floor = a-priori-8 ridge RMSE 1.1659):
hybrid gate 1.1200 (ran the full 5000 epochs, no early stop), classical gate
1.1045. The paired test (`reports/d074_n8_extension.json`,
`success_criterion_verdict = FAVORS_CLASSICAL`):

| n | median diff [95% CI] | dz | q(BH) | hyb ceiling-hit |
|---:|---|---:|---:|---:|
| 25 | −1.0993 [−1.1871, −0.8923] | −1.95 | 2.8e-13 | 0/45 |
| 50 | −0.7791 [−0.9110, −0.6992] | −1.97 | 2.8e-13 | 0/45 |
| 100 | −0.3175 [−0.4744, −0.2617] | −1.29 | 6.2e-12 | 1/45 |
| 200 | −0.1687 [−0.2170, −0.1583] | −1.15 | 2.8e-13 | 1/45 |
| 400 | −0.0646 [−0.0763, −0.0443] | −0.79 | 6.2e-12 | 2/45 |

The classical control has lower fixed-test-set RMSE at **every** n; the gap
narrows with n but never reverses; ceiling-hit rates are low (hybrid 0–2/45,
classical 0/45), so non-convergence does not explain it — the barren-plateau
expectation (Var ~ 2^−n, so n=8 gradients ~16× smaller than n=4) did not
prevent the hybrid from meeting the validity floor, it simply did not yield an
advantage. **Giving the hybrid 8 descriptors and 8 qubits at a 49-vs-49
parameter match does not reverse the low-data result; the "feature bottleneck"
objection is closed.**

**The n=4 primary verdict (MIXED) is unchanged.** The n=8 extension is reported
separately and is not mixed back into the primary (D-074). The two verdicts
differ only because n = 6452 — the single point where the n=4 hybrid edged
ahead — was not run at n=8; on the shared low grid both n=4 and n=8 favour the
classical control.

### 3e. The parameter-matched control is a strong baseline, not a strawman

The comparison is only meaningful if the classical control the hybrid loses to
is itself a good model. It is. Phase 5 ran, on the same fixed test set, the same
D-050 grid and the same representation, three references alongside the 25-param
matched control: an unconstrained Ridge (α=1.0), an unconstrained Random Forest
(100 trees) — neither of which is parameter-limited — and the mean predictor.
Mean fixed-test-set RMSE over R=45 (read from `reports/d071_classical_baselines.json`
`aggregates`; reproduced here from the raw per-repeat `rows` to a max difference
of 4.9e-05):

| n | control (25p) | ridge (unconstrained) | random forest (unconstrained) | mean |
|---:|---|---|---|---|
| 25 | 1.4575 | 1.3650 | 1.2769 | 1.2368 |
| 50 | 1.3087 | 1.2729 | 1.2563 | 1.2357 |
| 100 | 1.2284 | 1.2233 | 1.2187 | 1.2286 |
| 200 | **1.1926** | 1.2074 | 1.2006 | 1.2261 |
| 400 | **1.1559** | 1.1962 | 1.1827 | 1.2242 |
| 6452 | 1.1267 | 1.1847 | **1.0864** | 1.2223 |

At **n = 200 and n = 400 the 25-parameter matched control has the lowest RMSE of
all four models** — it beats the unconstrained Random Forest and Ridge, not just
the mean. So in exactly the low-data regime where the hybrid loses, it is losing
to the strongest classical model tested, not to a deliberately weak one; the
"the classical baseline was inadequate" objection does not hold there.

Stated without selective quotation: at **n = 25 and n = 50 the control is worse
than the mean predictor** (extreme scarcity — it over-fits 20–40 training points
and is reported as-is, not hidden), and at the **whole pool n = 6452 the Random
Forest is better than the control** (1.0864 vs 1.1267), as expected when data is
abundant and the 25-parameter capacity limit bites. The control's advantage is
specific to the intermediate low-data band; the picture is reported in full.
This is a re-presentation of the frozen Phase-5 baselines (D-071), not a new
result, and changes no verdict.

---

## What this does and does not mean

**Supported (narrow, per the frozen criterion):** Under *this* protocol (D-071),
*this* deliberately compact a-priori representation, *this* ansatz
(architecture F), *this* target and *this* single fixed test set (D-065), the
compact hybrid quantum–classical model showed **no per-trainable-parameter
advantage** over a parameter-matched classical control in the low-data regime,
across n=4 and n=8, in the primary and in every retraining sensitivity; at the
whole-pool point (n=4 only) it was better by a margin inside test-set noise.

**Not supported, and not claimed:**
- *Not* "QML does not work in QSAR," nor any general statement about quantum
  machine learning, quantum chemistry, or this chemical domain. The claim is
  conditional on everything listed above (D-053, D-065).
- *Not* a test of quantum advantage: the question was always comparative at a
  matched parameter budget on a classical simulator; a null is a valid,
  informative result (D-015).
- *Not* an absolute-performance or generalization claim: the estimand is
  conditional on one fixed test set and does not transfer to new molecules
  (D-065), and the low-data rows carry the estimand caveats of D-073.

**Explicit limitation — the representation is deliberately weak, equally for
both arms.** The a-priori descriptor representation is a small, interpretable
subset, far weaker than the full feature set: on the gate's validation fold the
Random-Forest reference RMSE is **1.1015** for the a-priori-4 and **1.0278** for
the a-priori-8 representation, versus **0.8406** for the full 2265-dimensional
representation (ECFP4 2048 + 217 descriptors) (`reports/d068_representation_gate.json`
`upper_reference_full2265.rf`; `reports/d074_representation_gate.json`). Both
arms receive the identical reduced representation, so the comparison stays fair,
but neither arm is a state-of-the-art QSAR model and no absolute-accuracy claim
is made (D-067a, D-053).

---

## Figures

Learning-curve figures (D-048 category "simulation figures = real results";
generated by `scripts/62_results_figures.py`, every value read from the
artifacts cited, provenance + SHA-256 manifest alongside). Bands on Figures 1/2/4
are mean ± 1.96·SEM over R=45; Figure 3 uses the artifacts' own 95% bootstrap CI
of the median difference. Each figure's caption states what it is and is **not**
(D-053 comparative-only, D-065 conditional on the fixed test set, D-015 null
valid).

- **Figure 1** — `reports/figures/d074_fig1_learning_curve_n4.png`: n=4 primary
  learning curves, hybrid vs matched classical control (full grid). Illustrates
  §3a (verdict MIXED): classical below hybrid across the low grid, converging at
  n=6452.
- **Figure 2** — `reports/figures/d074_fig2_learning_curve_n8.png`: n=8 extension
  learning curves (low grid). Illustrates §3d (FAVORS_CLASSICAL).
- **Figure 3** — `reports/figures/d074_fig3_paired_diff.png`: the pre-registered
  paired difference (classical − hybrid) with 95% bootstrap CI and a zero line,
  for n=4 and n=8. Both curves sit below zero across the low grid; only the n=4
  / n=6452 point reaches zero and its CI includes it (§3a).
- **Figure 4** — `reports/figures/d074_fig4_baselines_n4.png`: n=4 matched
  control vs unconstrained ridge / random forest / mean predictor. Illustrates
  §3e (the control is best of all four at n=200 and n=400).

---

## Provenance

Every result above is reproducible under `OMP_NUM_THREADS=1` with the project
interpreter (`python -I -B`). Each run writes a SHA-256 manifest over its
outputs and inputs; the comparison runs additionally assert that stored
per-compound predictions reproduce their stored scalar RMSE (integrity guard
0.0). Key artifacts: `reports/d064_paired_test.*`, `reports/d064_sensitivities.*`,
`reports/d074_prereg.json`, `reports/d074_representation_gate.*`,
`reports/d074_n8_extension.*`, `reports/gradient_diagnostics.md`,
`reports/phase8b_architecture_audit.md`, `reports/d005_*` (feasibility).
