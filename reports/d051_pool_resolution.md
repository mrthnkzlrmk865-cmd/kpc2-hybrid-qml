# D-051 expanded benchmark candidate pool — identity resolution

Applies the **pre-registered** D-051 pool-expansion rule (see `docs/SCIENTIFIC_DECISIONS.md` D-051). This fixes the candidate pool **before any compound count is queried**. It is a **methods benchmark** selection, **not** a KPC-2 result, and does not affect D-045. Identity only — **no activity/count endpoint was queried to build this list**.

## Provenance

- Generated (UTC): `2026-12-15T19:57:51Z`
- ChEMBL release: **ChEMBL_37**
- ChEMBL target metadata: `https://www.ebi.ac.uk/chembl/api/data/target.json` (filter `pref_name__icontains` ∈ {lactamase, cephalosporinase}, `target_type=SINGLE PROTEIN`), over `www.ebi.ac.uk` only
- Reviewed (Swiss-Prot) status + protein name + organism lineage: EBI Proteins API `https://www.ebi.ac.uk/proteins/api/proteins` (field `info.type`, `organism.lineage`)
- ChEMBL target calls: 2 (all HTTP 200); EBI Proteins calls: 3 (all HTTP 200)
- Enumeration totals: `pref_name~lactamase` total_count=122; `pref_name~cephalosporinase` total_count=0
- Unique SINGLE PROTEIN targets enumerated: **122**

## Fixed inclusion criteria (mechanical, pre-registered)

A target is a **new candidate (KEEP)** iff all hold; otherwise it is dropped and logged (no substitution, D-049):

1. `target_type = SINGLE PROTEIN` (enumeration filter).
2. exactly one UniProt accession (single-protein identity).
3. accession resolves in the EBI Proteins API.
4. reviewed = **Swiss-Prot** (D-049 discipline).
5. UniProt organism is in domain **Bacteria** (a bacterial enzyme).
6. **serine** mechanism — class A/C/D; class B metallo-β-lactamases excluded (D-006, wrong mechanism).
7. **not** a KPC-family carbapenemase (protein name contains "KPC") — the benchmark must be a **distinct** enzyme from the research target; this extends D-049's `CHEMBL6132`-only exclusion to the KPC family in any organism (circularity guard).
8. target id ∉ {`CHEMBL6132` KPC-2, `CHEMBL1667695` NDM-1}.
9. target id ∉ the Phase 1.6 six (carried over with existing counts).
10. accession not already used by a carried-over or kept candidate (dedup; on collision the lowest ChEMBL id is kept).

Threshold is **unchanged**: ≥ 300 unique usable IC50 compounds. Selection = highest count; tie-break = lowest ChEMBL id (D-049).

## New candidates to count (commit B): 22

| # | ChEMBL target | UniProt | protein name | organism | Ambler |
|---:|---|---|---|---|:---:|
| 1 | `CHEMBL2725` | P05364 | Beta-lactamase | *Enterobacter cloacae* | — |
| 2 | `CHEMBL4114` | P00807 | Beta-lactamase | *Staphylococcus aureus* | — |
| 3 | `CHEMBL4314` | P52663 | Imipenem-hydrolyzing beta-lactamase | *Enterobacter cloacae* | — |
| 4 | `CHEMBL4782` | P80298 | Beta-lactamase | *Proteus vulgaris* | — |
| 5 | `CHEMBL4951` | P13661 | Beta-lactamase OXA-1 | *Escherichia coli* | — |
| 6 | `CHEMBL5153` | Q2TR58 | Beta-lactamase OXA-58 | *Acinetobacter baumannii* | — |
| 7 | `CHEMBL5482` | P14489 | Beta-lactamase OXA-10 | *Pseudomonas aeruginosa* | — |
| 8 | `CHEMBL5633` | P00808 | Beta-lactamase | *Bacillus licheniformis* | — |
| 9 | `CHEMBL5693` | P18539 | Beta-lactamase | *Serratia marcescens* | — |
| 10 | `CHEMBL5732` | P00809 | Beta-lactamase 1 | *Bacillus cereus* | — |
| 11 | `CHEMBL5744` | P30897 | Beta-lactamase | *Proteus mirabilis* | — |
| 12 | `CHEMBL5764` | P94958 | Beta-lactamase | *Morganella morganii* | — |
| 13 | `CHEMBL5895` | O69773 | Beta-lactamase | *Providencia stuartii* | — |
| 14 | `CHEMBL5956` | P0AD63 | Beta-lactamase SHV-1 | *Escherichia coli* | — |
| 15 | `CHEMBL1075174` | P0A3M1 | Beta-lactamase SHV-5 | *Klebsiella pneumoniae* | — |
| 16 | `CHEMBL1255130` | P05193 | Beta-lactamase | *Citrobacter freundii* | — |
| 17 | `CHEMBL1255135` | P35695 | Beta-lactamase OXA-7 | *Escherichia coli* | — |
| 18 | `CHEMBL1697675` | Q47066 | Beta-lactamase Toho-1 | *Escherichia coli* | — |
| 19 | `CHEMBL1744485` | P0A1V9 | Beta-lactamase OXA-2 | *Escherichia coli* | — |
| 20 | `CHEMBL1744486` | P0A3M4 | Beta-lactamase OXA-9 | *Klebsiella aerogenes* | — |
| 21 | `CHEMBL1744489` | P16897 | Beta-lactamase PSE-4 | *Pseudomonas aeruginosa* | — |
| 22 | `CHEMBL1744491` | Q59514 | Beta-lactamase BRO-1 | *Moraxella catarrhalis* | — |

(Ambler class per enzyme is recorded in the enumeration; serine class A/C/D confirmed by excluding class B metallo names. The exact class is not used by the selection rule — only the serine-vs-metallo split is — so it is left unlabelled here to avoid asserting a class beyond the UniProt name.)

## Carried over from Phase 1.6 (already counted): 6

These keep their Phase 1.6 audited counts; they are **not** re-queried. They remain in the selection pool.

| ChEMBL target | UniProt | note |
|---|---|---|
| `CHEMBL2026` | P00811 | counted in Phase 1.6 (AmpC, n=199) |
| `CHEMBL2065` | P62593 | counted in Phase 1.6 (TEM-1, n=89) |
| `CHEMBL5031` | P24735 | counted in Phase 1.6 (AmpC/PDC, n=68) |
| `CHEMBL5094` | P0AD64 | counted in Phase 1.6 (SHV-1, n=2) |
| `CHEMBL1287604` | Q6XEC0 | counted in Phase 1.6 (OXA-48, n=1) |
| `CHEMBL3885669` | Q9L4P2 | counted in Phase 1.6 (OXA-23, n=2) |

**Total selection pool = 22 new + 6 carried = 28 targets.**

## Dropped: 94 (logged, no substitution)

| count | reason |
|---:|---|
| 73 | not reviewed (TrEMBL); no substitution (D-049) |
| 11 | class B metallo-beta-lactamase; wrong mechanism (D-006) |
| 2 | excluded by rule: KPC-2 (CHEMBL6132) primary target / NDM-1 (CHEMBL1667695) |
| 1 | accession Q6REX6 not resolved by EBI Proteins API |
| 1 | accession A4GRB7 not resolved by EBI Proteins API |
| 1 | accession Q5J463 not resolved by EBI Proteins API |
| 1 | accession B2ZTR6 not resolved by EBI Proteins API |
| 1 | accession Q83YP9 not resolved by EBI Proteins API |
| 1 | accession P62593 already in pool (dedup; lowest ChEMBL id kept) |
| 1 | not a bacterial enzyme (UniProt domain: Eukaryota) |
| 1 | KPC-family carbapenemase = the research enzyme; benchmark must be a DISTINCT enzyme (extends D-049 exclusion) |

### Notable individual drops (identity-level, pre-count)

| ChEMBL target | UniProt | name / organism | why dropped |
|---|---|---|---|
| `CHEMBL2364670` | P62593 | Beta-lactamase TEM / *Escherichia coli* | accession P62593 already in pool (dedup; lowest ChEMBL id kept) |
| `CHEMBL3562180` | Q848S6 | Carbapenem-hydrolyzing beta-lactamase KPC / *Klebsiella oxytoca* | KPC-family carbapenemase = the research enzyme; benchmark must be a DISTINCT enzyme (extends D-049 exclusion) |
| `CHEMBL3259498` | Q9EP89 | Serine beta-lactamase-like protein LACTB, mitochondrial / *Mus musculus* | not a bacterial enzyme (UniProt domain: Eukaryota) |
| `CHEMBL6132` | Q9F663 | Carbapenem-hydrolyzing beta-lactamase KPC / *Klebsiella pneumoniae* | excluded by rule: KPC-2 (CHEMBL6132) primary target / NDM-1 (CHEMBL1667695) |
| `CHEMBL1667695` | C7C422 | Metallo-beta-lactamase type 2 / *Klebsiella pneumoniae* | excluded by rule: KPC-2 (CHEMBL6132) primary target / NDM-1 (CHEMBL1667695) |

Also dropped: 5 targets whose ChEMBL-listed accession did not resolve in the EBI Proteins API (stale/secondary accession) — dropped per D-049 with no substitution; 73 unreviewed (TrEMBL) targets (the bulk are CTX-M and other variants without a reviewed single-protein entry); 11 class B metallo-β-lactamases. Full per-target rows are in `reports/d051_pool_resolution.json`.

