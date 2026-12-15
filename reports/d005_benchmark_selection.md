# D-049 benchmark target selection (pre-registered rule applied)

Rule fixed in `docs/SCIENTIFIC_DECISIONS.md` (D-049) **before** any count was queried. Applied here mechanically. This selects a **methods benchmark** target; it is **not** a KPC-2 result and does not affect D-045.

- Endpoint (not pooled, D-006): **IC50**
- Qualifying threshold: **>= 300** unique usable compounds (D-005 band)
- Selection: highest count; tie-break lowest CHEMBL id
- Candidates evaluated: 6; qualifiers: 0

## Ranking (deterministic)

| rank | target | unique usable compounds | qualifies (>= 300) | ChEMBL release | source |
|---:|---|---:|:---:|---|---|
| 1 | `CHEMBL2026` | 199 | no | ChEMBL_37 | d005_feasibility_benchmark_AmpC_Ecoli.json |
| 2 | `CHEMBL2065` | 89 | no | ChEMBL_37 | d005_feasibility_benchmark_TEM1_Ecoli.json |
| 3 | `CHEMBL5031` | 68 | no | ChEMBL_37 | d005_feasibility_benchmark_AmpC_PDC_Paer.json |
| 4 | `CHEMBL5094` | 2 | no | ChEMBL_37 | d005_feasibility_benchmark_SHV1_Kpneu.json |
| 5 | `CHEMBL3885669` | 2 | no | ChEMBL_37 | d005_feasibility_benchmark_OXA23_Abau.json |
| 6 | `CHEMBL1287604` | 1 | no | ChEMBL_37 | d005_feasibility_benchmark_OXA48_Kpneu.json |

## Decision

- **No candidate reached the threshold.** Per D-049, no sub-threshold target is used and the rule is not loosened here; the choice is escalated to the owner.
