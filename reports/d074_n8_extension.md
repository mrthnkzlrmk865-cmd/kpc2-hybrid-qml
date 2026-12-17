# D-074 — n=8 extension (hybrid 49p vs matched classical 49p)

_NEW owner-approved decision (not a triggered D-070). Rest of D-071 applied EXACTLY; max_epochs=5000 (D-073(c) confound-relieved). D-064 metric/test/criterion verbatim. **The n=4 primary verdict (MIXED) is UNCHANGED; this is a separate extension.**_

- Representation: D-074 a-priori 8 descriptors (0 trainable encoder params); parameter match 49 == 49 (circuit 40 + readout 9).
- Low grid n = [25, 50, 100, 200, 400]; R = 45; same D-066 (k,r) seeds as the primary; fixed test set = fold 0 (1614); n=6452 NOT run.
- Validity floor = a-priori-8 ridge RMSE 1.1659 (same construction as D-071's 1.2142). Hybrid gate RMSE 1.1200 (PASS); classical gate RMSE 1.1045 (PASS).

## Fixed-test-set RMSE (mean ± sd over repeats)

| n | hybrid (49p) | classical (49p) |
|---:|---|---|
| 25 | 2.6502 ± 0.4098 | 1.5800 ± 0.3016 |
| 50 | 2.2234 ± 0.3947 | 1.4065 ± 0.2362 |
| 100 | 1.6727 ± 0.3007 | 1.2516 ± 0.1167 |
| 200 | 1.3950 ± 0.2194 | 1.1529 ± 0.0424 |
| 400 | 1.1858 ± 0.0994 | 1.1049 ± 0.0248 |

## Paired test — success criterion verdict: **FAVORS_CLASSICAL**

diff = RMSE_classical − RMSE_hybrid (diff > 0 ⇒ hybrid better).

| n | median diff [95% CI] | dz [95% CI] | q(BH) | hyb ceil-hit | clf ceil-hit |
|---:|---|---|---|---|---|
| 25 | -1.0993 [-1.1871, -0.8923] | -1.948 [-2.553, -1.579] | 2.84e-13 | 0/45 | 0/45 |
| 50 | -0.7791 [-0.9110, -0.6992] | -1.970 [-2.643, -1.622] | 2.84e-13 | 0/45 | 0/45 |
| 100 | -0.3175 [-0.4744, -0.2617] | -1.294 [-1.629, -1.049] | 6.25e-12 | 1/45 | 0/45 |
| 200 | -0.1687 [-0.2170, -0.1583] | -1.145 [-1.526, -0.989] | 2.84e-13 | 1/45 | 0/45 |
| 400 | -0.0646 [-0.0763, -0.0443] | -0.792 [-1.601, -0.686] | 6.25e-12 | 2/45 | 0/45 |

## D-065 test-set bootstrap (B=1000) — median diff 95% CI

| n | test-boot 95% CI |
|---:|---|
| 25 | [-1.1763, -1.0429] |
| 50 | [-0.8431, -0.7081] |
| 100 | [-0.3753, -0.2861] |
| 200 | [-0.2021, -0.1494] |
| 400 | [-0.0808, -0.0405] |

## Ceiling-hit rates (barren-plateau check, Var~2^-n)

| n | hybrid mean epochs | hybrid ceil-hit | classical mean epochs | classical ceil-hit |
|---:|---:|---:|---:|---:|
| 25 | 790 | 0/45 | 395 | 0/45 |
| 50 | 1068 | 0/45 | 444 | 0/45 |
| 100 | 1812 | 1/45 | 540 | 0/45 |
| 200 | 2284 | 1/45 | 451 | 0/45 |
| 400 | 3056 | 2/45 | 671 | 0/45 |

_D-064 criterion applied verbatim; the n=4 primary verdict (MIXED) is unchanged. Claim is narrow (D-053 comparative, D-065 conditional, D-015 null valid)._
