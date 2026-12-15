# D-052 — design-derived benchmark feasibility threshold

Computed by `scripts/06_design_threshold.py` (reused rule; tested by `scripts/test_design_threshold.py`, 53/53). The derivation uses **only** the D-050 protocol parameters and pre-specified conventional statistics — it does **not** reference any observed candidate count (a regression test enforces that the script source contains no real count or target id). This report then performs the comparison the script deliberately does not.

## Contamination disclosure (required, not hidden)

The best observed count in the expanded pool (199, `CHEMBL2026`) **was already known** when this threshold was derived. Because of that, the derivation was deliberately confined to protocol parameters + conventional pre-specified statistics, and the computation is isolated in an auditable script that is provably blind to the real counts. This disclosure records the contamination risk rather than concealing it.

## Inputs

**Fixed by the D-050 protocol:** learning-curve grid [25, 50, 100, 200, 400]; 10 repeats per point; Benjamini–Hochberg α = 0.05.

**Pre-specified (a priori, conventional; fixed before computing):**
- target power = **0.8** (Cohen convention);
- minimum detectable effect = **dz = 0.5** (Cohen "medium" paired effect — the default when no prior effect is known);
- minimum curve points = **3** (fewest to define a trend and make BH multiple-testing non-degenerate) → curve sizes [25, 50, 100];
- max per-repeat subsample fraction = **ρ = 0.5** (each of the 10 repeats is a random half of the training pool; ρ = 1 would make every repeat identical and the paired test degenerate).

## Derivation

- Sizing α (conservative BH bound α/k) = 0.016667
- **Minimum test set** n_test = ⌈((z₁₋α/2 + z_power)/dz)²⌉ = **42**
- Largest required curve point = 100
- **Minimum training pool** = ⌈n_max / ρ⌉ = **200**
- **Threshold = training pool + test set = 200 + 42 = `242` unique usable compounds**

## Sensitivity (disclosure only — NOT used to pick the threshold)

| vary | value | threshold |
|---|---|---:|
| dz | 0.3 | 317 |
| dz | 0.4 | 266 |
| dz | 0.5 | 242 |
| dz | 0.8 | 217 |
| ρ | 0.25 | 442 |
| ρ | 0.5 | 242 |
| ρ | 0.75 | 176 |
| k_min | 3 | 242 |
| k_min | 4 | 445 |
| k_min | 5 | 847 |

Every defensible setting lands **above ~175**; only the *degenerate* ρ = 1 (identical repeats) or the weakly-varying ρ = 0.75 approach the best observed count. The pre-specified design gives **242**.

## Comparison and decision

- Derived minimum threshold: **242** usable compounds.
- Best available candidate (expanded pool): **199** (`CHEMBL2026`, AmpC *E. coli*).

**The derived threshold (242) is ABOVE the best available count (199).** Per the pre-registered rule (and the owner's step-2 instruction), when the design-derived threshold exceeds the best candidate, the candidate is **not** used and the parameters are **not** adjusted to rescue it. Therefore **no benchmark target is selected**, Phase 2+ stays gated, and the decision is **escalated to the owner**. AmpC *E. coli* (199) is **not** used.

Scope guards hold: methods benchmark, not KPC-2 (D-045); IC50 only, not pooled (D-006); no quantum-advantage claim (D-015).

