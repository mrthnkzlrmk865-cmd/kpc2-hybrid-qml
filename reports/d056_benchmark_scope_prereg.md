# D-056 — benchmark scope (PRE-REGISTRATION; count-blind)

Generated (UTC): `2026-12-15T21:08:00Z` · ChEMBL release: `ChEMBL_37`

**This is a pre-registration.** The candidate set and the selection rule below are fixed **before any compound count is queried**. Identity was resolved count-blind via the ChEMBL target-detail endpoint and the EBI Proteins API (reviewed status); **no activity, assay, compound or count request was made** (HTTP log in the JSON sidecar). This commit is pushed **before** the application commit that queries counts.

## Why mechanism-neutral

The hypothesis concerns the METHOD (hybrid-QML low-data learning behaviour, D-050), not any particular biology. The primary benchmark therefore need not be a beta-lactamase; it must be an established single-protein IC50 QSAR/ML benchmark large enough for the D-050 curve (25..400) plus corrected repeats (R=42, D-055).

## Primary-benchmark selection rule (fixed a priori)

- **Inclusion:** human, reviewed (Swiss-Prot) SINGLE PROTEIN, recognized small-molecule IC50 QSAR/ML benchmark.
- **Endpoint:** IC50 only, not pooled (D-006).
- **Qualify:** unique usable IC50 compounds >= 297 (D-054 corrected threshold).
- **Select:** highest unique usable IC50 count among qualifiers; **tie-break:** lowest ChEMBL target id (integer after CHEMBL).
- **No substitution:** if none qualifies, STOP and report; the rule is not loosened and no sub-threshold target is used.
- **Blindness:** counts are queried only in the APPLICATION commit (D-056 application), which is pushed AFTER this pre-registration.

## Candidate set (fixed; identity confirmed count-blind)

| ChEMBL | label | ChEMBL pref_name | type | organism | UniProt | reviewed | reviewed single-protein human? | recognized as |
|---|---|---|---|---|---|---|:---:|---|
| `CHEMBL4822` | BACE1 | Beta-secretase 1 | SINGLE PROTEIN | Homo sapiens | `P56817` | Swiss-Prot | yes | MoleculeNet 'BACE' dataset (Wu et al., Chem. Sci. 2018) — the canonical single-protein small-molecule binding ML benchmark; IC50 is its native potency readout. |
| `CHEMBL230` | COX-2 (PTGS2) | Prostaglandin G/H synthase 2 | SINGLE PROTEIN | Homo sapiens | `P35354` | Swiss-Prot | yes | Classic medicinal-chemistry QSAR benchmark enzyme (cyclooxygenase-2); IC50 inhibition is the standard readout. |
| `CHEMBL202` | DHFR | Dihydrofolate reductase | SINGLE PROTEIN | Homo sapiens | `P00374` | Swiss-Prot | yes | Classic QSAR benchmark enzyme (dihydrofolate reductase), incl. the Sutherland-Weaver benchmark family; IC50 readout. |
| `CHEMBL220` | AChE | Acetylcholinesterase | SINGLE PROTEIN | Homo sapiens | `P22303` | Swiss-Prot | yes | Classic QSAR benchmark enzyme (acetylcholinesterase, Ellman IC50 assay). |

## A-priori exclusions (recorded, not count-driven)

- **hERG (KCNH2, CHEMBL240)** — ion-channel cardiotox/anti-target screen; patch-clamp blockade IC50 has different assay semantics from ligand-binding potency QSAR. Excluded on assay-type grounds, a priori (not by count).
- **Carbonic anhydrase II (CHEMBL205)** — the canonical CA-II inhibition benchmark is a Ki (binding) dataset; under D-006 (IC50 only, not pooled) it is endpoint-incoherent. Excluded on endpoint grounds, a priori (not by count).

## Secondary / domain replication

- **AmpC E. coli (CHEMBL2026), 199 unique usable IC50 compounds** — EXPLORATORY, low-power only; NOT the primary test; D-053 applies (any result is hypothesis-generating, not confirmatory).

## Preserved negatives (not erased)

- KPC-2 insufficiency (D-045) stands and remains reportable
- 28-target serine beta-lactamase pool 0/28 >= threshold (D-051, D-054 application) stands and remains reportable

Standing decisions in force: D-003 (no pooling), D-006 (IC50 only), D-015 (no quantum-advantage claim).

## Provenance

- ChEMBL target endpoint: `https://www.ebi.ac.uk/chembl/api/data/target/{id}.json`
- EBI Proteins endpoint: `https://www.ebi.ac.uk/proteins/api/proteins`
- HTTP statuses: 200, 200, 200, 200, 200 (all 200)
- No activity/assay/compound/count request was made; identity resolution only.
