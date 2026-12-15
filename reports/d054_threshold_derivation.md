# D-054 — corrected design-derived benchmark threshold (supersedes D-052)

Computed by the corrected `scripts/06_design_threshold.py` (tested by `scripts/test_design_threshold.py`, 70/70). The derivation uses **only** the D-050 protocol parameters + pre-specified conventional statistics and is **blind to every real count** (a regression test asserts the source contains no real count/target id). The comparison against the real count is done here, outside the script.

## The bug this corrects (self-verified by reading the code)

In the superseded D-052 version of the script:

- `n_test = paired_sample_size(mdes_dz, alpha_eff, power)` assigned the **number of paired observations** (that function's own docstring: "Minimum number of **pairs**") to the **test-set compound count**, and summed it into `threshold = n_pool + n_test`. Two different quantities (repeats vs compounds) were conflated — so 42 (a repeats count) was mislabelled as 42 test compounds.
- `n_repeats` was accepted, validated, and echoed to the output, but **never used in any formula**; D-050's actual pairing unit (its repeats) never entered the power calculation.

## Corrected derivation — three separate quantities

**Pre-specified (UNCHANGED from D-052):** power 0.8, dz 0.5 (Cohen medium), k_min 3 → curve [25, 50, 100], ρ 0.5, BH α 0.05 (sizing α/k = 0.016667).

**(a) Required repeats R = 42** — from the paired-power formula `ceil(((z₁₋α/2k + z_power)/dz)²)`. This is where 42 actually belongs: a count of **paired observations / D-050 repeats**, a **compute** cost, **not** part of the threshold.

**(b) Minimum test set n_test = 97** — newly pre-specified **precision** criterion (NOT the paired-pair formula): a 95% CI on a [0,1]-normalized test metric must have half-width ≤ 0.10, using the worst-case per-compound variance 0.25 (Bernoulli bound, distribution-free). `n_test = ceil(z²·maxvar/halfwidth²)`. *Why this criterion:* a benchmark whose test metric is known only to ±0.10 (95% CI) cannot support per-curve-point comparisons; a CI half-width target is the standard, distribution-free way to size a held-out evaluation set, and the worst-case variance makes it conservative. The margin and confidence are fixed here a priori, with no reference to any real count.

**(c) Minimum training pool n_pool = 200** — `ceil(n_max/ρ)` = ceil(100/0.5) (unchanged; ρ < 1 keeps the repeats non-degenerate).

**Threshold = n_pool + n_test = 200 + 97 = `297`** unique usable compounds. **R = 42 is reported separately and is NOT in the threshold.**

## Sensitivity (disclosure only; decision uses the pre-specified values)

| vary | value | threshold |
|---|---|---:|
| ρ | 0.25 | 497 |
| ρ | 0.5 | 297 |
| ρ | 0.75 | 231 |
| k_min | 3 | 297 |
| k_min | 4 | 497 |
| k_min | 5 | 897 |
| CI half-width | 0.05 | 585 |
| CI half-width | 0.1 | 297 |
| CI half-width | 0.15 | 243 |

**The training pool alone (200) already exceeds the best available count, so the STOP below does not depend on the test-set criterion at all** — even n_test = 0 gives a threshold (200) above it. ρ is kept at the pre-registered **0.50** and is not adjusted: under the earlier buggy arithmetic, lowering ρ toward 0.75 approached the best observed count (the owner flagged that as exactly the result-targeting to avoid); under the corrected arithmetic every ρ in the plausible range (0.25–0.75) still yields a threshold above the best available count.

## Comparison and decision (STOP)

- Corrected threshold: **297** usable compounds (training pool 200 + test set 97; R = 42 repeats separate).
- Best available candidate (D-051 expanded pool): **199** (`CHEMBL2026`, AmpC *E. coli*).

**297 > 199, and even the training pool alone (200) > 199.** Fixing the bug did **not** rescue the result. Per the owner's rule the candidate is **not** used and no parameter is bent; **no β-lactamase target is selected**, and the benchmark is pursued elsewhere (D-056). D-045 (KPC-2) and D-051 (28-target pool) negatives stand.

## D-055 — D-050 repeat-count flaw (dataset-independent)

D-050 specifies **10 repeats**, but the corrected power analysis needs **R = 42** to detect dz = 0.5. With only 10 repeats the smallest detectable effect is **dz ≈ 1.02** (a *large* effect only). This is a **design flaw independent of the dataset** — it holds for whatever benchmark target is chosen — and is recorded, not worked around.

Scope guards hold: IC50 only, not pooled (D-006); methods benchmark, not KPC-2 (D-045); no quantum-advantage claim (D-015).

