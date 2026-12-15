# D-049 benchmark target selection (pre-registered rule applied)

Rule fixed in `docs/SCIENTIFIC_DECISIONS.md` (D-049) **before** any count was queried. Applied here mechanically. This selects a **methods benchmark** target; it is **not** a KPC-2 result and does not affect D-045.

- Endpoint (not pooled, D-006): **IC50**
- Qualifying threshold: **>= 300** unique usable compounds (D-005 band)
- Selection: highest count; tie-break lowest CHEMBL id
- Candidates evaluated: 28; qualifiers: 0

## Ranking (deterministic)

| rank | target | unique usable compounds | qualifies (>= 300) | ChEMBL release | source |
|---:|---|---:|:---:|---|---|
| 1 | `CHEMBL2026` | 199 | no | ChEMBL_37 | d005_feasibility_benchmark_AmpC_Ecoli.json |
| 2 | `CHEMBL2725` | 123 | no | ChEMBL_37 | d005_feasibility_benchmark_BLA_Ecloac.json |
| 3 | `CHEMBL2065` | 89 | no | ChEMBL_37 | d005_feasibility_benchmark_TEM1_Ecoli.json |
| 4 | `CHEMBL5031` | 68 | no | ChEMBL_37 | d005_feasibility_benchmark_AmpC_PDC_Paer.json |
| 5 | `CHEMBL4114` | 46 | no | ChEMBL_37 | d005_feasibility_benchmark_BLA_Saureu.json |
| 6 | `CHEMBL5956` | 42 | no | ChEMBL_37 | d005_feasibility_benchmark_SHV1_Ecoli.json |
| 7 | `CHEMBL4314` | 13 | no | ChEMBL_37 | d005_feasibility_benchmark_IMI_Ecloac.json |
| 8 | `CHEMBL1255130` | 8 | no | ChEMBL_37 | d005_feasibility_benchmark_BLA_Cfreun.json |
| 9 | `CHEMBL5633` | 7 | no | ChEMBL_37 | d005_feasibility_benchmark_BLA_Bliche.json |
| 10 | `CHEMBL4951` | 6 | no | ChEMBL_37 | d005_feasibility_benchmark_OXA1_Ecoli.json |
| 11 | `CHEMBL1075174` | 4 | no | ChEMBL_37 | d005_feasibility_benchmark_SHV5_Kpneum.json |
| 12 | `CHEMBL5094` | 2 | no | ChEMBL_37 | d005_feasibility_benchmark_SHV1_Kpneu.json |
| 13 | `CHEMBL5482` | 2 | no | ChEMBL_37 | d005_feasibility_benchmark_OXA10_Paerug.json |
| 14 | `CHEMBL5732` | 2 | no | ChEMBL_37 | d005_feasibility_benchmark_BLA_Bcereu.json |
| 15 | `CHEMBL3885669` | 2 | no | ChEMBL_37 | d005_feasibility_benchmark_OXA23_Abau.json |
| 16 | `CHEMBL5764` | 1 | no | ChEMBL_37 | d005_feasibility_benchmark_BLA_Mmorga.json |
| 17 | `CHEMBL1287604` | 1 | no | ChEMBL_37 | d005_feasibility_benchmark_OXA48_Kpneu.json |
| 18 | `CHEMBL1744485` | 1 | no | ChEMBL_37 | d005_feasibility_benchmark_OXA2_Ecoli.json |
| 19 | `CHEMBL4782` | 0 | no | ChEMBL_37 | d005_feasibility_benchmark_BLA_Pvulga.json |
| 20 | `CHEMBL5153` | 0 | no | ChEMBL_37 | d005_feasibility_benchmark_OXA58_Abauma.json |
| 21 | `CHEMBL5693` | 0 | no | ChEMBL_37 | d005_feasibility_benchmark_BLA_Smarce.json |
| 22 | `CHEMBL5744` | 0 | no | ChEMBL_37 | d005_feasibility_benchmark_BLA_Pmirab.json |
| 23 | `CHEMBL5895` | 0 | no | ChEMBL_37 | d005_feasibility_benchmark_BLA_Pstuar.json |
| 24 | `CHEMBL1255135` | 0 | no | ChEMBL_37 | d005_feasibility_benchmark_OXA7_Ecoli.json |
| 25 | `CHEMBL1697675` | 0 | no | ChEMBL_37 | d005_feasibility_benchmark_Toho1_Ecoli.json |
| 26 | `CHEMBL1744486` | 0 | no | ChEMBL_37 | d005_feasibility_benchmark_OXA9_Kaerog.json |
| 27 | `CHEMBL1744489` | 0 | no | ChEMBL_37 | d005_feasibility_benchmark_PSE4_Paerug.json |
| 28 | `CHEMBL1744491` | 0 | no | ChEMBL_37 | d005_feasibility_benchmark_BRO1_Mcatar.json |

## Decision

- **No candidate reached the threshold.** Per D-049, no sub-threshold target is used and the rule is not loosened here; the choice is escalated to the owner.
