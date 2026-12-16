# D-064 — paired comparison (classical control vs hybrid)

_diff = RMSE_classical − RMSE_hybrid (diff > 0 ⇒ hybrid better). Two-sided Wilcoxon signed-rank per n; BH FDR α=0.05 (BY as sensitivity); Cohen's dz and median diff with 95% bootstrap CIs. **Result is CONDITIONAL on the fixed test set (D-065); comparative, per-parameter, low-data only (D-053, D-015).**_

- Validity gates: classical 1.1419 (PASS), hybrid 1.1477 (PASS); threshold ≤ 1.2142.

## Primary — success criterion verdict: **MIXED**

| n | median diff [95% CI] | dz [95% CI] | Wilcoxon p | q(BH) | q(BY) |
|---:|---|---|---|---|---|
| 25 | -0.8339 [-0.9465, -0.6357] | -1.531 [-1.934, -1.287] | 1.71e-13 | 5.12e-13 | 1.25e-12 |
| 50 | -0.4264 [-0.5425, -0.3646] | -1.618 [-2.040, -1.363] | 5.68e-14 | 3.41e-13 | 8.36e-13 |
| 100 | -0.2071 [-0.3551, -0.1504] | -1.160 [-1.450, -0.971] | 1.42e-12 | 2.84e-12 | 6.96e-12 |
| 200 | -0.0770 [-0.1006, -0.0538] | -0.743 [-1.050, -0.550] | 9.62e-08 | 9.62e-08 | 2.36e-07 |
| 400 | -0.0295 [-0.0425, -0.0184] | -0.905 [-1.292, -0.648] | 8.78e-08 | 9.62e-08 | 2.36e-07 |
| 6452 | +0.0057 [+0.0047, +0.0078] | +0.895 [+0.676, +1.248] | 1.37e-08 | 2.05e-08 | 5.03e-08 |

## D-065 test-set bootstrap (B=1000) — median diff 95% CI

| n | median-diff test-boot 95% CI |
|---:|---|
| 25 | [-0.8942, -0.7553] |
| 50 | [-0.4903, -0.3843] |
| 100 | [-0.2449, -0.1678] |
| 200 | [-0.1036, -0.0563] |
| 400 | [-0.0485, -0.0118] |
| 6452 | [-0.0085, +0.0204] |

## Sensitivities (verdicts)

- paired t-test: q(BH) per n in the JSON.
- D-059 (exclude 142 high-spread flagged): **MIXED**.
- D-061 (exclude 124 cross-assay > 1 log): **MIXED**.
- D-072 (classical small-angle init control): **MIXED**. Per D-072: compare the primary (Glorot) verdict with this small-angle control. Any small-n hybrid advantage that vanishes here is attributed to initialization scale, not the quantum map.
- Retraining sensitivities (LR, epochs, quantum init) require full hybrid re-runs and are produced separately (budget-gated).

_No number is hand-tuned; the success criterion is applied verbatim and the verdict is not re-interpreted (D-064)._
