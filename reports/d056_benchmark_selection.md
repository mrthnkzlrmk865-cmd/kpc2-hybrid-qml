# D-056 application — primary benchmark selection

Generated (UTC): `2026-12-15T21:23:48Z` · threshold (D-054): **≥ 297** unique usable IC50 compounds · endpoint **IC50** (not pooled, D-006)

Candidate set and rule were pre-registered in `reports/d056_benchmark_scope_prereg.md` **before** these counts were queried (that commit was pushed first). The 12-stage feasibility audit (`scripts/03_feasibility_d005.py`) and the selection mechanism (`scripts/05_benchmark_select.py`) are **unmodified**.

## Ranking (deterministic: highest count, tie-break lowest CHEMBL id)

| rank | target | protein | unique usable IC50 compounds | qualifies (≥ 297) |
|---:|---|---|---:|:---:|
| 1 | `CHEMBL4822` | BACE1 | 8066 | yes |
| 2 | `CHEMBL220` | AChE | 5712 | yes |
| 3 | `CHEMBL230` | COX-2 (PTGS2) | 4359 | yes |
| 4 | `CHEMBL202` | DHFR | 933 | yes |

## Decision

- **Selected primary benchmark: `CHEMBL4822`** (BACE1, 8066 unique usable IC50 compounds).
- This is a **methods** benchmark for the D-050 low-data protocol (curve 25..400, R=42 repeats, D-055). It is **not** a KPC-2 result and does not affect D-045. No quantum-advantage claim (D-015).
- Secondary/domain replication (AmpC E. coli, 199) stays exploratory and low-power (D-053). KPC-2/28-pool negatives stand (D-045/D-051).
