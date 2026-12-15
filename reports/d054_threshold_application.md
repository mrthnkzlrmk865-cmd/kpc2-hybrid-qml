# D-054 corrected threshold applied to the 28-target pool

Generated (UTC): `2026-12-15T21:01:53Z`

The D-052 derivation bug is corrected in D-054 (see `reports/d054_threshold_derivation.md`). This note applies the **corrected threshold (297 unique usable IC50 compounds)** to the same 28-target expanded serine β-lactamase pool resolved under D-051, using the **unmodified** pre-registered selection mechanism (`scripts/05_benchmark_select.py`). The historical D-049 selection artifact is left untouched.

- Endpoint (not pooled, D-006): **IC50**
- Corrected qualifying threshold: **≥ 297** (= training pool 200 + test set 97; required repeats R=42 is a compute cost, **not** in the threshold)
- Candidates evaluated: **28**; qualifiers: **0**

## Ranking (deterministic: highest count, tie-break lowest CHEMBL id)

| rank | target | unique usable IC50 compounds | qualifies (≥ 297) |
|---:|---|---:|:---:|
| 1 | `CHEMBL2026` | 199 | no |
| 2 | `CHEMBL2725` | 123 | no |
| 3 | `CHEMBL2065` | 89 | no |
| 4 | `CHEMBL5031` | 68 | no |
| 5 | `CHEMBL4114` | 46 | no |
| 6 | `CHEMBL5956` | 42 | no |
| 7 | `CHEMBL4314` | 13 | no |
| 8 | `CHEMBL1255130` | 8 | no |
| 9 | `CHEMBL5633` | 7 | no |
| 10 | `CHEMBL4951` | 6 | no |
| 11 | `CHEMBL1075174` | 4 | no |
| 12 | `CHEMBL5094` | 2 | no |
| 13 | `CHEMBL5482` | 2 | no |
| 14 | `CHEMBL5732` | 2 | no |
| 15 | `CHEMBL3885669` | 2 | no |
| 16 | `CHEMBL5764` | 1 | no |
| 17 | `CHEMBL1287604` | 1 | no |
| 18 | `CHEMBL1744485` | 1 | no |
| 19 | `CHEMBL4782` | 0 | no |
| 20 | `CHEMBL5153` | 0 | no |
| 21 | `CHEMBL5693` | 0 | no |
| 22 | `CHEMBL5744` | 0 | no |
| 23 | `CHEMBL5895` | 0 | no |
| 24 | `CHEMBL1255135` | 0 | no |
| 25 | `CHEMBL1697675` | 0 | no |
| 26 | `CHEMBL1744486` | 0 | no |
| 27 | `CHEMBL1744489` | 0 | no |
| 28 | `CHEMBL1744491` | 0 | no |

## Decision: STOP

- **No candidate reaches 297.** The highest is `CHEMBL2026` at **199** (AmpC *E. coli*, the D-051 carry-over maximum).
- The correction does **not** rescue the result: the corrected threshold (297) is *higher* than the buggy D-052 value (242), and the **training pool alone (200) already exceeds the pool maximum (199)**, so STOP is independent of the test-set precision criterion.
- Per D-054/D-049 no sub-threshold target is substituted and the rule is not loosened. The serine β-lactamase benchmark search is exhausted under the pre-registered statistics; the mechanism-neutral benchmark-scope decision (D-056) follows.
- D-045 (KPC-2) and D-051 (28-pool) negatives stand and remain reportable. D-003/D-006/D-015 hold.
