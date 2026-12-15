# D-051 application — expanded benchmark pool IC50 counts

Applies the **pre-registered** D-051 pool (committed & pushed in `b228a73` **before** any count was queried) through the **same** 12-stage audited count (`scripts/03_feasibility_d005.py`, reused) and the tested selection rule (`scripts/05_benchmark_select.py`, reused). Methods benchmark only; **not** a KPC-2 result (D-045 stands).

- Endpoint (not pooled, D-006): **IC50**
- Threshold (unchanged): **≥ 300** unique usable compounds
- Candidates evaluated: **28** (22 new + 6 carried over); qualifiers: **0**
- Raw retrievals + provenance sidecars: `data/raw/.../BENCH_*`; per-target audited counts: `reports/d005_feasibility_benchmark_*.json`

## Full ranking (deterministic: highest count, then lowest ChEMBL id)

| rank | target | enzyme | organism | pool | raw IC50 | unique usable | ≥ 300 |
|---:|---|---|---|---|---:|---:|:---:|
| 1 | `CHEMBL2026` | AmpC | *Escherichia coli K-12* | carried (Phase 1.6) | 412 | 199 | no |
| 2 | `CHEMBL2725` | Beta-lactamase | *Enterobacter cloacae* | new | 315 | 123 | no |
| 3 | `CHEMBL2065` | TEM-1 | *Escherichia coli* | carried (Phase 1.6) | 200 | 89 | no |
| 4 | `CHEMBL5031` | AmpC/PDC | *Pseudomonas aeruginosa PAO1* | carried (Phase 1.6) | 102 | 68 | no |
| 5 | `CHEMBL4114` | Beta-lactamase | *Staphylococcus aureus* | new | 148 | 46 | no |
| 6 | `CHEMBL5956` | Beta-lactamase SHV-1 | *Escherichia coli* | new | 68 | 42 | no |
| 7 | `CHEMBL4314` | Imipenem-hydrolyzing beta-lactamase | *Enterobacter cloacae* | new | 15 | 13 | no |
| 8 | `CHEMBL1255130` | Beta-lactamase | *Citrobacter freundii* | new | 25 | 8 | no |
| 9 | `CHEMBL5633` | Beta-lactamase | *Bacillus licheniformis* | new | 7 | 7 | no |
| 10 | `CHEMBL4951` | Beta-lactamase OXA-1 | *Escherichia coli* | new | 38 | 6 | no |
| 11 | `CHEMBL1075174` | Beta-lactamase SHV-5 | *Klebsiella pneumoniae* | new | 12 | 4 | no |
| 12 | `CHEMBL5094` | SHV-1 | *Klebsiella pneumoniae* | carried (Phase 1.6) | 3 | 2 | no |
| 13 | `CHEMBL5482` | Beta-lactamase OXA-10 | *Pseudomonas aeruginosa* | new | 2 | 2 | no |
| 14 | `CHEMBL5732` | Beta-lactamase 1 | *Bacillus cereus* | new | 24 | 2 | no |
| 15 | `CHEMBL3885669` | OXA-23 | *Acinetobacter baumannii* | carried (Phase 1.6) | 2 | 2 | no |
| 16 | `CHEMBL5764` | Beta-lactamase | *Morganella morganii* | new | 1 | 1 | no |
| 17 | `CHEMBL1287604` | OXA-48 | *Klebsiella pneumoniae* | carried (Phase 1.6) | 17 | 1 | no |
| 18 | `CHEMBL1744485` | Beta-lactamase OXA-2 | *Escherichia coli* | new | 1 | 1 | no |
| 19 | `CHEMBL4782` | Beta-lactamase | *Proteus vulgaris* | new | 0 | 0 | no |
| 20 | `CHEMBL5153` | Beta-lactamase OXA-58 | *Acinetobacter baumannii* | new | 0 | 0 | no |
| 21 | `CHEMBL5693` | Beta-lactamase | *Serratia marcescens* | new | 11 | 0 | no |
| 22 | `CHEMBL5744` | Beta-lactamase | *Proteus mirabilis* | new | 44 | 0 | no |
| 23 | `CHEMBL5895` | Beta-lactamase | *Providencia stuartii* | new | 0 | 0 | no |
| 24 | `CHEMBL1255135` | Beta-lactamase OXA-7 | *Escherichia coli* | new | 0 | 0 | no |
| 25 | `CHEMBL1697675` | Beta-lactamase Toho-1 | *Escherichia coli* | new | 0 | 0 | no |
| 26 | `CHEMBL1744486` | Beta-lactamase OXA-9 | *Klebsiella aerogenes* | new | 0 | 0 | no |
| 27 | `CHEMBL1744489` | Beta-lactamase PSE-4 | *Pseudomonas aeruginosa* | new | 0 | 0 | no |
| 28 | `CHEMBL1744491` | Beta-lactamase BRO-1 | *Moraxella catarrhalis* | new | 16 | 0 | no |

## Outcome

**0 of 28 candidates reach the pre-registered ≥ 300 threshold.** The highest remains AmpC *E. coli* (`CHEMBL2026`, 199); the best **new** candidate is *Enterobacter cloacae* AmpC (`CHEMBL2725`, 123). Per D-051/D-049 the threshold is **not** loosened here and no sub-threshold target is selected.

Because the **expanded** pool still yields **0 qualifiers**, the owner's pre-registered **step 2** is triggered: re-derive the benchmark threshold from the **D-050 protocol parameters** (D-052), never from any observed candidate count. See `docs/SCIENTIFIC_DECISIONS.md` D-052.

Scope guards hold: IC50 only, not pooled (D-006); KPC-2/NDM-1 and class B excluded; methods benchmark, not KPC-2 (D-045); no quantum-advantage claim (D-015).

