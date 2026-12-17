# Phase 1.3 — Target selection decision package

**PROPOSAL — NOT CONFIRMED.** This document recommends a configuration for the
researcher to review. It selects nothing. It creates and edits no target file.
Every "default" and "recommended" entry below is a proposal awaiting an
explicit human decision (§9).

| | |
|---|---|
| Date (UTC) | 2026-12-13 |
| Repository HEAD at write time | `cd2c9864c0e9e48f35c436c4a9726c7440c1f45f` (branch `fix/chembl-target-search-endpoint`) |
| Latest `origin/main` | `ddfdff9481c0bdc0b4c89e115a8bf6a315a43793` (PR #29 merge) |
| ChEMBL release | `ChEMBL_37` (release date 2026-05-01) |
| Identity evidence | `reports/target_identity_review.md` (Phase 1.2) |
| Discovery evidence | `reports/target_discovery_review_20261212.zip` |
| D-005 | remains **OPEN** (not addressed here) |

This package depends entirely on the Phase 1.2 identity review, which verified
each accession against its authoritative UniProt record and ChEMBL target
detail (fetched 2026-12-13, all HTTP 200). No new data was retrieved for this
package; no activity, compound or assay record was fetched.

---

## 1. Executive summary

**Three distinct concepts, kept separate throughout:**

1. **Protein identity** — does the ChEMBL target's protein sequence correspond
   to the intended protein? (Established in Phase 1.2.)
2. **Target-record selection** — should a given ChEMBL target *record* be used
   as the modelling target? A confirmed identity is necessary but **not
   sufficient**: the record's curation level, organism annotation and
   aggregation level all matter.
3. **Pooling** — should several target records be merged into one dataset?
   Identical protein sequence does **not** justify this on its own, because
   each ChEMBL target carries its own, separately curated activity population.

**Proposed default (NOT CONFIRMED):**
- Primary target: **CHEMBL6132** (Q9F663) — reviewed, exact KPC-2.
- Transfer-evaluation target: **CHEMBL1667695** (C7C422) — reviewed, exact
  NDM-1.
- **No automatic pooling.**
- **No NDM-4** (CHEMBL4295642 is a different variant).
- **No fragment** (CHEMBL6053).

**What is strong:** the identity evidence for both proposed defaults is the
highest available (reviewed Swiss-Prot, protein-level evidence, exact
sequence, rich structural data). Choosing a single reviewed record per protein
is the most conservative, most reproducible starting point.

**What is unresolved and must be decided by a human:** whether one record per
protein yields enough activity data (the D-005 question, still OPEN, because no
activity counts were retrieved), and therefore whether any pooling is needed.
The proposal deliberately does not pre-empt that decision.

---

## 2. KPC-2 candidate comparison

All four records carry the same 293-aa mature KPC-2 sequence lineage (the three
full-length entries are byte-identical: MD5 `736AD144…`, CRC64
`13EB2FC28005EE5F`). They differ in curation, organism annotation, evidence
level and completeness.

| ChEMBL | UniProt | Curation | Protein evidence | Organism (tax) | Length | Structures | ChEMBL pref_name | Phase 1.2 class |
|---|---|---|---|---|---|---|---|---|
| **CHEMBL6132** | Q9F663 | **Reviewed (Swiss-Prot)** | PE 1 (protein level) | *K. pneumoniae* (573) | 293, precursor | 86 PDB (e.g. 2OV5) | "Carbapenem-hydrolyzing beta-lactamase KPC" | CONFIRMED (KPC-2) |
| CHEMBL3562180 | Q848S6 | **Reviewed (Swiss-Prot)** | PE 1 | *K. oxytoca* (571) | 293, precursor | 1 PDB (5MGI) | "Carbapenem-hydrolyzing beta-lactamase KPC" | CONFIRMED (KPC-2 sequence) |
| CHEMBL5437 | A8DS27 | Unreviewed (TrEMBL) | PE 1 | *E. coli* (562) | 293 | 2 PDB (3C5A, 3DW0) | "Class A carbapenemase KPC-2" | CONFIRMED (KPC-2 sequence) |
| CHEMBL6053 | A9LM97 | Unreviewed (TrEMBL) | PE 3 (homology) | *K. pneumoniae* (573) | 282, **Fragment** | none | "Class A carbapenemase" | PLAUSIBLE |

**Assessment and keep/exclude reasoning for single-target analysis:**

- **CHEMBL6132 (Q9F663) — strongest; propose as primary.** Reviewed,
  protein-level evidence, exact KPC-2 (the historical "KPC-1" name is the same
  protein per UniProt), and by far the richest structural data (86 PDB). The
  only caveat is that the ChEMBL `pref_name` is the generic "…KPC"; identity
  rests on the component (Q9F663, described "…KPC-2"), not the pref_name.
- **CHEMBL3562180 (Q848S6) — keep as alternative / pooling candidate.**
  Equally well curated (reviewed, PE 1), sequence-identical, but annotated to a
  *different source organism* (*K. oxytoca*). As a **distinct ChEMBL target**
  it has its own activity population; it is not a substitute for CHEMBL6132.
- **CHEMBL5437 (A8DS27) — keep as alternative / pooling candidate.**
  Sequence-identical and gene-named blaKPC-2, but unreviewed and annotated to
  *E. coli*. Good sequence evidence, automatic annotation.
- **CHEMBL6053 (A9LM97) — propose to exclude from the default.** It is a
  *fragment* (282 aa, missing 11 N-terminal residues) with only homology-level
  evidence and a generic ChEMBL name. The mature chain is covered and
  identical, so it is not wrong — but it is the weakest record and adds
  fragment-level uncertainty for no identity benefit.

---

## 3. NDM-1 candidate comparison

The reviewed NDM-1 record and the unreviewed *E. coli* record share one
270-aa sequence (MD5 `285ED34D…`). NDM-4 is a **different variant**.

| ChEMBL | UniProt | Curation | Organism (tax) | Aggregation | Length | Structures | Sequence vs NDM-1 | Phase 1.2 class |
|---|---|---|---|---|---|---|---|---|
| **CHEMBL1667695** | C7C422 | **Reviewed (Swiss-Prot)** | *K. pneumoniae* (573) | single organism | 270, precursor | 115 PDB | reference | CONFIRMED (NDM-1) |
| CHEMBL4295540 | E5KIY2 | Unreviewed (TrEMBL) | *E. coli* (562) | single organism | 270 | 11 PDB | **identical** | CONFIRMED (NDM-1 sequence) |
| CHEMBL5465386 | C7C422 | (same reviewed protein) | **Bacteria (2)**, `species_group_flag=True` | **species group** | 270 | 115 PDB | reference | AMBIGUOUS target record |
| CHEMBL4295642 | H6WZS9 | Unreviewed (TrEMBL) | *E. coli* (562) | single organism | 270 | 1 PDB (4TYF) | **M154L (NDM-4)** | REJECTED as NDM-1 |

**Assessment:**

- **CHEMBL1667695 (C7C422) — strongest; propose as transfer-evaluation
  target.** Reviewed, exact NDM-1, 115 PDB entries, single-organism record.
  Note: it was **not in the original Phase 1 shortlist** — it surfaced in
  Phase 1.2 only because the reviewed NDM-1 accession maps to it. Its ChEMBL
  pref_name is "Metallo-beta-lactamase type 2", with NDM-1 appearing in the
  UniProt alternative names; identity rests on the accession, not the name.
- **CHEMBL4295540 (E5KIY2) — keep as alternative.** Sequence-identical NDM-1,
  gene blaNDM-1, and its ChEMBL pref_name literally says "Beta-lactamase
  NDM-1". It is unreviewed and annotated to *E. coli*. This is the only
  shortlisted NDM record whose sequence is exactly NDM-1.
- **CHEMBL5465386 (C7C422) — do NOT treat as interchangeable with
  CHEMBL1667695.** Same protein sequence, but it is a **species-group** target
  (organism "Bacteria", `species_group_flag=True`). Its activity population is
  aggregated across organisms, which mixes isolate and assay contexts. The
  protein identity is NDM-1; the *target record* is a different, pooled object.
- **CHEMBL4295642 (H6WZS9) — exclude as NDM-1.** It is NDM-4 (single
  substitution M154L; both UniProt and ChEMBL name it NDM-4). It belongs in the
  dataset only under a deliberate NDM-variant-pooling design, not as NDM-1.

---

## 4. Sequence identity versus target-record distinction

This is the central methodological point of the package.

- **Identical sequence ≠ same target record.** Three KPC-2 ChEMBL targets
  (CHEMBL6132, CHEMBL3562180, CHEMBL5437) carry a byte-identical protein, yet
  they are three separate ChEMBL targets with three separately curated activity
  populations, registered under three source organisms. The same holds for
  NDM-1 (CHEMBL1667695 single-organism vs CHEMBL5465386 species-group, same
  C7C422 sequence).
- **A ChEMBL target is an assay-aggregation unit, not just a protein.** Each
  target gathers the activities that ChEMBL curators assigned to it. Two
  records with the same sequence can hold different measurements, different
  assay types, different publications and different isolates.
- **Organism annotation describes the record, not the assay host.** Phase 1.2
  found no `organismHosts` in any UniProt entry and no expression host in any
  ChEMBL target; the recombinant expression/assay host can only be read from
  individual assay records (out of scope here). So "E. coli" on a KPC-2 target
  does not mean the enzyme is an *E. coli* enzyme — the gene is plasmid-borne
  and horizontally transferred, and the label reflects the isolate.
- **Consequence for selection:** choosing a target record is choosing an
  activity population, not just a protein. Identity confirmation (Phase 1.2) is
  a prerequisite; it does not by itself pick the record.

---

## 5. Pooling risks and methodological considerations

Pooling means merging the activity records of two or more ChEMBL targets into
one training/evaluation set. The risks below are why this package does **not**
pool anything automatically.

- **Mixed assay populations.** Even for an identical sequence, different
  targets aggregate different assays (different substrates, readouts, labs,
  dates). Pooling can merge non-comparable measurements, inflating apparent
  data volume while adding heterogeneity the model cannot see.
- **Duplicate and near-duplicate compounds across records.** The same compound
  may be measured against several of the sequence-identical targets. Pooling
  without dedup (and without a defined value-reconciliation rule) biases the
  set and can leak duplicates across any future train/test split.
- **Single-organism vs species-group double counting.** CHEMBL5465386
  (species-group, same C7C422 sequence as CHEMBL1667695) may already aggregate
  what the single-organism record contains, or overlap it. Pooling the two
  risks double-counting.
- **Fragment inclusion.** CHEMBL6053 (fragment, homology-level) adds a record
  whose evidence is weaker; pooling it buys little and dilutes provenance
  quality.
- **Variant inclusion.** Pooling NDM-4 (CHEMBL4295642) with NDM-1 changes the
  scientific question from "model NDM-1" to "model NDM-family", and the M154L
  difference is functionally relevant (the NDM-4 reference reports increased
  carbapenemase activity). This must be an explicit design choice, not a
  silent merge.
- **Reproducibility and provenance.** A single reviewed record per protein is
  the most transparent, most citable, most reproducible configuration.
  Pooling multiplies the provenance that must be tracked and justified.

**Choices that require an explicit researcher decision (not made here):**
1. One KPC-2 record vs a defined pool of the sequence-identical KPC-2 records.
2. One NDM-1 record vs a pool including the unreviewed/sequence-identical one.
3. Single-organism vs species-group target for NDM-1.
4. Whether to include the KPC-2 fragment (CHEMBL6053).
5. Whether to include NDM variants (NDM-4, and any others) at all.

---

## 6. Recommended default configuration for human review

**PROPOSAL — NOT CONFIRMED. No file has been written.**

| Role | ChEMBL target | UniProt | Why |
|---|---|---|---|
| Primary (KPC-2) | **CHEMBL6132** | Q9F663 | Reviewed, exact KPC-2, PE 1, 86 PDB; strongest single record |
| Transfer evaluation (NDM-1) | **CHEMBL1667695** | C7C422 | Reviewed, exact NDM-1, PE 1, 115 PDB; strongest single record |
| Pooling | **none** | — | No automatic merge; activity populations differ per record |
| NDM-4 | **excluded** | — | CHEMBL4295642 is a different variant (M154L) |
| Fragment | **excluded** | — | CHEMBL6053 is a fragment with homology-level evidence |

Rationale: this is the most conservative, most reproducible starting point —
one reviewed, structurally well-supported record per protein, with every
aggregation decision deferred until activity volume is known.

**This default is contingent on the still-unknown activity counts (D-005).** If
a single KPC-2 target proves to have too few usable measurements, the
researcher may need one of the alternatives in §7. That is a human decision,
informed by data this package did not retrieve.

---

## 7. Alternative configurations and trade-offs

- **A. Single reviewed record per protein (the proposed default).**
  - Pros: cleanest provenance, reviewed curation, best structures, fully
    reproducible, no cross-record contamination.
  - Cons: smallest activity set; may not satisfy D-005 for KPC-2.
- **B. KPC-2 pool of the sequence-identical records** (CHEMBL6132 +
  CHEMBL3562180 + CHEMBL5437), NDM-1 single.
  - Pros: largest KPC-2 activity set from an identical sequence.
  - Cons: mixes three assay populations and source organisms; requires a
    defined cross-record dedup and value-reconciliation rule; harder to
    reproduce and justify.
- **C. Primary + unreviewed sequence-identical partner** (e.g. KPC-2:
  CHEMBL6132 + CHEMBL5437; NDM-1: CHEMBL1667695 + CHEMBL4295540).
  - Pros: moderate data increase while staying sequence-exact.
  - Cons: adds unreviewed annotation; still mixes assay populations; dedup
    still required.
- **D. NDM species-group target** (CHEMBL5465386 instead of/with
  CHEMBL1667695).
  - Pros: potentially larger NDM-1 activity set.
  - Cons: organism-aggregated ("Bacteria"); mixes isolates/assay contexts;
    possible overlap/double-count with the single-organism record.
- **E. NDM-variant pool** (add NDM-4 CHEMBL4295642, etc.).
  - Pros: more metallo-beta-lactamase data; a legitimate "NDM-family" question.
  - Cons: changes the scientific question away from NDM-1; functional
    differences (M154L) confound a strict NDM-1 model.

Every option beyond A requires a dedup/value-reconciliation rule before any
split, and an explicit statement of the scientific question being modelled.

---

## 8. Explicit unresolved questions

1. **Activity volume per target is unknown.** No activity/compound counts were
   retrieved (out of scope). This is the core of D-005 and is unresolved. The
   default in §6 cannot be validated as "sufficient" without it.
2. **Whether pooling is needed at all** depends on (1).
3. **Assay comparability** across records (and within the species-group record)
   cannot be judged from target metadata and was not examined.
4. **Overlap** between CHEMBL1667695 and CHEMBL5465386 (same C7C422 sequence)
   is unquantified.
5. **Shortlist completeness.** 7 of 8 discovery searches hit the 200-record
   cap; only `carbapenemase` was complete (7/7). Additional relevant KPC/NDM
   targets below the cap may exist and were not enumerated. `search_terms` is
   not evidence of identity.
6. **Scientific question for NDM** (strict NDM-1 vs NDM-family) is a design
   choice not yet made.

---

## 9. Final human decision checklist

The researcher must decide, and record, each of the following before any target
file is created or any activity data is retrieved:

- [ ] **Primary KPC-2 target:** accept CHEMBL6132 (Q9F663), or choose another
      record / a defined KPC-2 pool.
- [ ] **Transfer-evaluation NDM-1 target:** accept CHEMBL1667695 (C7C422), or
      choose CHEMBL4295540 / a defined NDM-1 pool.
- [ ] **Pooling KPC-2:** no (default) or yes — and if yes, which records and
      under what dedup/value-reconciliation rule.
- [ ] **Pooling NDM-1:** no (default) or yes — and the same rule.
- [ ] **Single-organism vs species-group** for NDM-1 (CHEMBL1667695 vs
      CHEMBL5465386).
- [ ] **Fragment inclusion** (CHEMBL6053): exclude (default) or include.
- [ ] **NDM-variant inclusion** (NDM-4 CHEMBL4295642, others): exclude
      (default) or include — and state the resulting scientific question.
- [ ] **Confirm against live activity counts** before finalizing (addresses
      D-005).

Only after these decisions, and only by the researcher, should any ChEMBL ID or
UniProt accession be written into `config/targets_confirmed.json`. This package
does not create or modify that file, does not select a target, does not pool any
record, and does not open the next project gate. D-005 remains **OPEN**.
