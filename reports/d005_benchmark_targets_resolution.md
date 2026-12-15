# D-049 benchmark candidate resolution and counts

Applies the **pre-registered** D-049 rule (committed before any count was
queried). This is a **methods benchmark** selection; it is **not** a KPC-2
result and does not affect D-045.

## Method / provenance

- Candidate identification: ChEMBL target search (`/target/search.json`),
  ChEMBL_37, over `www.ebi.ac.uk` only.
- Reviewed (Swiss-Prot) status: EBI Proteins API
  (`www.ebi.ac.uk/proteins/api/proteins/{accession}`), field `info.type`.
- Each kept target: IC50 retrieved and run through the **same** 12-stage
  audited count (`scripts/03_feasibility_d005.py`, reused), confidence filter
  applied via the assay join. Raw retrievals + provenance sidecars are under
  `data/raw/` (`BENCH_*`); per-target counts in
  `reports/d005_feasibility_benchmark_*.json`.
- Endpoint: IC50 only (D-006, not pooled).

## Candidate resolution (reviewed single-protein, correct organism, β-lactamase)

| enzyme (Ambler class) | ChEMBL target | UniProt | organism | Swiss-Prot? | resolution |
|---|---|---|---|:---:|---|
| AmpC (C) | `CHEMBL2026` | P00811 | *E. coli* K-12 | yes | kept |
| AmpC / PDC (C) | `CHEMBL5031` | P24735 | *P. aeruginosa* PAO1 | yes | kept |
| TEM-1 (A) | `CHEMBL2065` | P62593 | *E. coli* | yes | kept (the generic-organism duplicate `CHEMBL2364670`, same accession, is excluded by the "correct organism" criterion) |
| SHV-1 (A) | `CHEMBL5094` | P0AD64 | *K. pneumoniae* | yes | kept |
| OXA-48 (D) | `CHEMBL1287604` | Q6XEC0 | *K. pneumoniae* | yes | kept |
| OXA-23 (D) | `CHEMBL3885669` | Q9L4P2 | *A. baumannii* | yes | kept |
| CTX-M-15 (A) | `CHEMBL1667694` | Q2PUH3 | *K. pneumoniae* | **no (TrEMBL)** | **DROPPED** — no reviewed single-protein target found; no substitution (D-049) |

Excluded by the pre-registered rule and not resolved: KPC-2 (`CHEMBL6132`,
the primary target) and NDM-1 (`CHEMBL1667695`) / all class B metallo-β-
lactamases (transfer-eval only, D-003; wrong mechanism, D-006).

## Audited IC50 counts (12-stage, reproducible)

| rank | target | enzyme | unique usable IC50 compounds | ≥ 300? |
|---:|---|---|---:|:---:|
| 1 | `CHEMBL2026` | AmpC *E. coli* | 199 | no |
| 2 | `CHEMBL2065` | TEM-1 *E. coli* | 89 | no |
| 3 | `CHEMBL5031` | AmpC/PDC *P. aeruginosa* | 68 | no |
| 4 | `CHEMBL5094` | SHV-1 *K. pneumoniae* | 2 | no |
| 5 | `CHEMBL3885669` | OXA-23 *A. baumannii* | 2 | no |
| 6 | `CHEMBL1287604` | OXA-48 *K. pneumoniae* | 1 | no |

## Outcome

**No candidate reaches the pre-registered ≥ 300 threshold** (highest: AmpC
*E. coli*, 199). Per D-049, **no sub-threshold target is selected and the
threshold is not loosened here**; the decision is **escalated to the owner**
(`reports/d005_benchmark_selection.md`).

For context only (not a decision): AmpC *E. coli* (199) falls in the D-005
`150–299` "reduced-capacity, with caveats" band. Whether to proceed on it at
reduced capacity, lower the benchmark threshold, broaden the candidate pool, or
use a different endpoint is an **owner** decision; it is deliberately not taken
here, to keep the pre-registration honest.
