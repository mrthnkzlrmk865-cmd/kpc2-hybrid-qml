# Phase 1.2 — Target identity review: KPC and NDM candidates

**Status of this document:** read-only identity and metadata verification. It
selects no target. It confirms no entry in `config/targets_confirmed.json`, and
it fills nothing into `targets_confirmed.template.json`. The researcher must
review the evidence and decide explicitly.

| | |
|---|---|
| Review date (UTC) | 2026-12-13 |
| Repository `main` | `ddfdff9481c0bdc0b4c89e115a8bf6a315a43793` |
| Discovery archive | `target_discovery_review_20261212.zip` (SHA-256 `cbc16e84a6be3e99…49fca09`) |
| ChEMBL release | `ChEMBL_37`, release date 2026-05-01. Taken from the archive sidecars; the live `status.json` reported the same on 2026-12-13. |
| UniProt source | UniProtKB REST, `https://rest.uniprot.org/uniprotkb/{ACC}.json`, fetched 2026-12-13 11:04 UTC |
| ChEMBL source | target detail endpoint, `https://www.ebi.ac.uk/chembl/api/data/target/{ID}.json`, fetched 2026-12-13 11:04 UTC |

All 16 requests (7 UniProt, 8 ChEMBL, 1 ChEMBL status) returned HTTP 200 with
no redirect. Response hashes are in Appendix A. No activity, assay, schema or
search request was made.

---

## 1. Summary

- **KPC-2: three ChEMBL targets carry the exact full-length KPC-2 sequence.**
  - **CHEMBL6132** (Q9F663, Swiss-Prot reviewed): the strongest record.
  - **CHEMBL3562180** (Q848S6, Swiss-Prot reviewed).
  - **CHEMBL5437** (A8DS27, unreviewed).
  - All three share one 293-aa sequence: identical MD5 `736AD144…` and
    CRC64 `13EB2FC28005EE5F`.
  - **CHEMBL6053** (A9LM97) is an N-terminal *fragment* of the same
    sequence.
- **NDM-1: the shortlist misses the reviewed NDM-1 record.**
  - CHEMBL4295540 (E5KIY2, unreviewed) is sequence-identical to NDM-1.
  - The UniProt Swiss-Prot NDM-1 entry, **C7C422**, maps to two further
    ChEMBL targets that are not in the six-candidate shortlist:
    **CHEMBL1667695** (*K. pneumoniae*) and **CHEMBL5465386** (species-group
    record, organism "Bacteria").
  - All three carry an identical 270-aa sequence (MD5 `285ED34D…`).
- **NDM-4 (CHEMBL4295642, H6WZS9) is not NDM-1.** It differs from NDM-1 by one
  substitution, **M154L**.
- **The activity data for one protein are split across ChEMBL targets.** KPC-2
  is spread over at least four targets, and NDM-1 over at least three.
  Whether to use one target or pool several is a scientific decision for
  the researcher (§6). This review does not make it.

---

## 2. Comparison table

`=` means the ChEMBL component accession equals the UniProt primary accession
exactly. "Seq. = ref" compares the full UniProt sequences directly. The
reference is Q9F663 for KPC and C7C422 for NDM.

| # | ChEMBL target | ChEMBL pref_name | ChEMBL type / organism (tax) | Component acc. | UniProt entry | Status | UniProt recommended name | Gene | UniProt organism (tax) | Length | Seq. = ref | Classification |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | CHEMBL6132 | Carbapenem-hydrolyzing beta-lactamase KPC | SINGLE PROTEIN / *Klebsiella pneumoniae* (573) | Q9F663 `=` | BLKPC_KLEPN | **Reviewed** (Swiss-Prot), PE 1 | Carbapenem-hydrolyzing beta-lactamase KPC-2 | KPC-2 | *K. pneumoniae* (573) | 293, precursor | reference | **CONFIRMED IDENTITY (KPC-2)** |
| 2 | CHEMBL5437 | Class A carbapenemase KPC-2 | SINGLE PROTEIN / *Escherichia coli* (562) | A8DS27 `=` | A8DS27_ECOLX | Unreviewed (TrEMBL), PE 1 | beta-lactamase | blaKPC-2 | *E. coli* (562) | 293 | **identical** | **CONFIRMED IDENTITY (KPC-2 sequence)**, unreviewed entry |
| 3 | CHEMBL3562180 | Carbapenem-hydrolyzing beta-lactamase KPC | SINGLE PROTEIN / *Klebsiella oxytoca* (571) | Q848S6 `=` | BLKPC_KLEOX | **Reviewed** (Swiss-Prot), PE 1 | Carbapenem-hydrolyzing beta-lactamase KPC (alt.: …KPC-2) | bla (syn. kpc, kpc2) | *K. oxytoca* (571) | 293, precursor | **identical** | **CONFIRMED IDENTITY (KPC-2 sequence)** |
| 4 | CHEMBL6053 | Class A carbapenemase | SINGLE PROTEIN / *K. pneumoniae* (573) | A9LM97 `=` | A9LM97_KLEPN | Unreviewed (TrEMBL), PE 3 (homology) | beta-lactamase, **Fragment** | blaKPC-2 | *K. pneumoniae* (573) | 282, fragment | identical to ref. residues 12–293; residues 1–11 absent | **PLAUSIBLE** |
| 5 | CHEMBL4295540 | Beta-lactamase NDM-1 | SINGLE PROTEIN / *E. coli* (562) | E5KIY2 `=` | E5KIY2_ECOLX | Unreviewed (TrEMBL), PE 1 | beta-lactamase | blaNDM-1 | *E. coli* (562) | 270 | **identical** | **CONFIRMED IDENTITY (NDM-1 sequence)**, unreviewed entry |
| 6 | CHEMBL4295642 | Metallo-beta-lactamase NDM-4 | SINGLE PROTEIN / *E. coli* (562) | H6WZS9 `=` | H6WZS9_ECOLX | Unreviewed (TrEMBL), PE 1 | beta-lactamase | bla(NDM-4) | *E. coli* (562) | 270 | 269/270, **M154L** | **REJECTED as NDM-1** (it is NDM-4) |
| A | CHEMBL1667695 *(not in shortlist)* | Metallo-beta-lactamase type 2 | SINGLE PROTEIN / *K. pneumoniae* (573) | C7C422 `=` | BLAN1_KLEPN | **Reviewed** (Swiss-Prot), PE 1 | Metallo-beta-lactamase type 2 (alt.: Metallo-beta-lactamase NDM-1; New Delhi metallo-beta-lactamase-1 [NDM-1]) | blaNDM-1 | *K. pneumoniae* (573) | 270, precursor | reference | **CONFIRMED IDENTITY (NDM-1)** |
| B | CHEMBL5465386 *(not in shortlist)* | Metallo-beta-lactamase type 2 | SINGLE PROTEIN / **Bacteria (2)**, `species_group_flag = True` | C7C422 `=` | BLAN1_KLEPN | as row A | as row A | blaNDM-1 | *K. pneumoniae* (573) | 270 | reference | **AMBIGUOUS as a target record**; the protein is NDM-1 |

**Sequence availability.** The full sequence is present in every UniProt
record. Pairs with identical sequences are shown by identical MD5 and CRC64
checksums, and were also compared residue by residue:
- **Identical:** Q9F663 = Q848S6 = A8DS27 (KPC-2), and C7C422 = E5KIY2 (NDM-1).
- **Global alignment, A9LM97 vs Q9F663:** 282/282 identical, with 11 leading
  reference residues unmatched; A9LM97 is an exact substring.
- **Global alignment, H6WZS9 vs C7C422:** 269/270 identical, single
  substitution M154L.

**Reciprocal cross-references.**
- UniProt → ChEMBL: Q9F663 → CHEMBL6132; Q848S6 → CHEMBL3562180;
  A8DS27 → CHEMBL5437; A9LM97 → CHEMBL6053; E5KIY2 → CHEMBL4295540;
  H6WZS9 → CHEMBL4295642; C7C422 → CHEMBL1667695 *and* CHEMBL5465386.
- These agree with every ChEMBL component accession.
- ChEMBL detail and archived search records:
  - For the six shortlisted targets, the live detail record is identical to
    the archived ChEMBL_37 search record, apart from the search `score`.
  - For CHEMBL1667695 and CHEMBL5465386, only the order of the 242 component
    xrefs differs; the content is the same.

---

## 3. Evidence per candidate

### 1. CHEMBL6132 → Q9F663 — CONFIRMED IDENTITY (exact KPC-2)
- UniProt Swiss-Prot entry `BLKPC_KLEPN`, protein evidence at protein level:
  - recommended name **Carbapenem-hydrolyzing beta-lactamase KPC-2**;
  - gene name **KPC-2**, with synonyms bla, kpc, KPC-1, kpc1;
  - *Klebsiella pneumoniae* (taxon 573), on a plasmid (nonconjugative,
    50 kb).
- Sequence: 293 aa precursor, signal peptide 1–24, chain 25–293. Sequence
  version 2, revised in 2008 at position 174.
- **KPC-1 vs KPC-2.** The alternative name KPC-1 is historical. UniProt's
  MISCELLANEOUS note says KPC-1 and KPC-2 "were later shown to be identical".
  The KPC-1 name refers to the original sequence; the 2008 revision is what
  makes it KPC-2.
- **Structural support:** 86 PDB cross-references, e.g. 2OV5.
- **ChEMBL:** SINGLE PROTEIN, *K. pneumoniae* 573, one component, accession
  Q9F663, component description "Carbapenem-hydrolyzing beta-lactamase KPC-2".
- **Caveat:** the ChEMBL `pref_name` is the generic "…KPC". Identity rests
  on the component, not on the pref_name.
- Links: [UniProt Q9F663](https://www.uniprot.org/uniprotkb/Q9F663/entry) ·
  [JSON](https://rest.uniprot.org/uniprotkb/Q9F663.json) ·
  [ChEMBL CHEMBL6132](https://www.ebi.ac.uk/chembl/explore/target/CHEMBL6132) ·
  [API](https://www.ebi.ac.uk/chembl/api/data/target/CHEMBL6132.json)

### 2. CHEMBL5437 → A8DS27 — CONFIRMED IDENTITY (KPC-2 sequence; unreviewed entry)
- UniProt TrEMBL, unreviewed; protein evidence at protein level, with PDB
  3C5A and 3DW0.
- Name only "beta-lactamase"; gene **blaKPC-2**; *Escherichia coli* (562).
- The entry is plasmid-encoded and merges 21 EMBL submissions from *E. coli*
  isolates carrying KPC-2 plasmids.
- Sequence: 293 aa, **identical to Q9F663**.
- Signal peptide annotated 1–21 by automatic annotation, vs 1–24 in the
  reviewed entry. This is an annotation difference, not a sequence difference.
- **ChEMBL:** pref_name "Class A carbapenemase KPC-2"; organism *E. coli*,
  same as UniProt.
- **Why CONFIRMED despite being unreviewed:** the full-length sequence is
  identical to the reviewed KPC-2 record, and the gene name agrees.
- **Caveat:** the UniProt entry is not manually curated.
- Links: [UniProt A8DS27](https://www.uniprot.org/uniprotkb/A8DS27/entry) ·
  [ChEMBL CHEMBL5437](https://www.ebi.ac.uk/chembl/explore/target/CHEMBL5437)

### 3. CHEMBL3562180 → Q848S6 — CONFIRMED IDENTITY (KPC-2 sequence from a *K. oxytoca* isolate)
- UniProt Swiss-Prot entry `BLKPC_KLEOX`, protein evidence at protein level.
- Recommended name is the generic **Carbapenem-hydrolyzing beta-lactamase
  KPC**, with alternative name **…KPC-2**; gene bla (synonyms kpc, kpc2).
- *Klebsiella oxytoca* (571); plasmid (conjugative, 70 kb).
- Sequence: 293 aa, **identical to Q9F663**.
- The MISCELLANEOUS note repeats KPC-1 = KPC-2. Structure: PDB 5MGI.
- **ChEMBL:** pref_name generic "…KPC"; organism *K. oxytoca*, same as
  UniProt.
- **Generic vs exact KPC-2:** the *names* here are generic KPC, but the
  *sequence* is exactly KPC-2. This is a separate ChEMBL target from
  CHEMBL6132, distinguished only by the source-organism annotation.
- Links: [UniProt Q848S6](https://www.uniprot.org/uniprotkb/Q848S6/entry) ·
  [ChEMBL CHEMBL3562180](https://www.ebi.ac.uk/chembl/explore/target/CHEMBL3562180)

### 4. CHEMBL6053 → A9LM97 — PLAUSIBLE
- UniProt TrEMBL, unreviewed, PE 3 (inferred from homology). Flagged
  **Fragment**, 282 aa; gene **blaKPC-2**; *K. pneumoniae* (573).
- Two EMBL entries: EU244644 and EU594576.
- **Sequence:** identical to KPC-2 residues 12–293. The whole mature chain
  (25–293) is covered and identical.
- **Not observed:** residues 1–11, inside the signal peptide.
- **ChEMBL:** generic pref_name "Class A carbapenemase", which on its own
  does not say KPC-2.
- **Why not CONFIRMED:**
  - the entry is a fragment with only homology-level protein evidence;
  - there is no curated name;
  - the ChEMBL name is generic;
  - the sequence evidence is strong but not full-length.
- Links: [UniProt A9LM97](https://www.uniprot.org/uniprotkb/A9LM97/entry) ·
  [ChEMBL CHEMBL6053](https://www.ebi.ac.uk/chembl/explore/target/CHEMBL6053)

### 5. CHEMBL4295540 → E5KIY2 — CONFIRMED IDENTITY (NDM-1 sequence; unreviewed entry)
- UniProt TrEMBL, unreviewed; protein evidence at protein level; 11 PDB
  entries.
- Name "beta-lactamase"; gene **blaNDM-1**; *E. coli* (562).
- Plasmid-encoded; merges 43 EMBL submissions from *E. coli* isolates.
- Sequence: 270 aa, **identical to the reviewed NDM-1 entry C7C422**.
- **ChEMBL:** pref_name "Beta-lactamase NDM-1"; organism *E. coli*, same as
  UniProt.
- Links: [UniProt E5KIY2](https://www.uniprot.org/uniprotkb/E5KIY2/entry) ·
  [ChEMBL CHEMBL4295540](https://www.ebi.ac.uk/chembl/explore/target/CHEMBL4295540)

### 6. CHEMBL4295642 → H6WZS9 — REJECTED as NDM-1 (identity is NDM-4)
- UniProt TrEMBL, unreviewed; gene **bla(NDM-4)** (synonyms blaNDM-4,
  NDM-4); *E. coli* (562).
- First reference title identifies the entry as the NDM-4 variant (2012).
- **Sequence:** 270 aa, differing from the NDM-1 reference (C7C422) at a
  single position: **M154L** (269/270 identical).
- **ChEMBL:** pref_name "Metallo-beta-lactamase NDM-4"; organism *E. coli*.
- **Why REJECTED as NDM-1:** both UniProt and ChEMBL name it NDM-4, and the
  sequence carries the NDM-4-defining M154L substitution. It is a related but
  distinct variant. It would only belong in the dataset if the researcher
  deliberately pools NDM variants (a scientific choice, not an identity match).
- Links: [UniProt H6WZS9](https://www.uniprot.org/uniprotkb/H6WZS9/entry) ·
  [ChEMBL CHEMBL4295642](https://www.ebi.ac.uk/chembl/explore/target/CHEMBL4295642)

### A. CHEMBL1667695 → C7C422 — CONFIRMED IDENTITY (NDM-1); not in the shortlist
- UniProt Swiss-Prot entry `BLAN1_KLEPN`, protein evidence at protein level.
- Recommended name "Metallo-beta-lactamase type 2"; alternative names include
  **Metallo-beta-lactamase NDM-1** and **New Delhi metallo-beta-lactamase-1
  (NDM-1)**; gene **blaNDM-1**; *Klebsiella pneumoniae* (573); plasmid
  pKpANDM-1; periplasm; 115 PDB entries.
- This is the reviewed, curated NDM-1 record. It is the NDM counterpart of
  KPC's Q9F663.
- **ChEMBL:** SINGLE PROTEIN, *K. pneumoniae* 573, component C7C422.
- **Why it matters:** the supplied shortlist's NDM entries are both
  unreviewed (E5KIY2) or a different variant (H6WZS9). The reviewed NDM-1
  record maps to this target, which was not in the six-candidate list.
- Links: [UniProt C7C422](https://www.uniprot.org/uniprotkb/C7C422/entry) ·
  [ChEMBL CHEMBL1667695](https://www.ebi.ac.uk/chembl/explore/target/CHEMBL1667695)

### B. CHEMBL5465386 → C7C422 — AMBIGUOUS target record (protein is NDM-1); not in the shortlist
- Same UniProt accession and sequence as row A (the reviewed NDM-1 entry).
- **ChEMBL difference:** organism is "Bacteria" (taxon 2) with
  `species_group_flag = True`. This is a species-group (pooled) target, not a
  single-organism record.
- **Why AMBIGUOUS:** the protein identity is NDM-1, but the ChEMBL *target*
  aggregates across organisms. Using it mixes isolates and assay contexts, so
  it is not interchangeable with the single-organism record in row A. The
  choice between A and B is a data-aggregation decision for the researcher.
- Links: [ChEMBL CHEMBL5465386](https://www.ebi.ac.uk/chembl/explore/target/CHEMBL5465386)

---

## 4. Accession / organism discrepancies

- **Every component accession matches its UniProt primary accession exactly.**
  No accession discrepancy was found for any of the eight records.
- **ChEMBL organism vs sequence source organism.** ChEMBL's organism is the
  organism of the isolate the target was registered for, not a statement about
  where the protein "comes from". The same KPC-2 protein sequence appears
  under *K. pneumoniae* (CHEMBL6132), *K. oxytoca* (CHEMBL3562180) and
  *E. coli* (CHEMBL5437). The same NDM-1 sequence appears under
  *K. pneumoniae* (CHEMBL1667695) and *E. coli* (CHEMBL4295540). These are
  genuine horizontal-transfer observations (the genes are plasmid-borne), not
  errors.
- **Expression / assay host:** none of the UniProt records lists an
  `organismHosts` field, and none of the ChEMBL target records states an
  expression host. So the host organism for any assay is **not** determined by
  this metadata. It can only be read from the individual assay records, which
  are explicitly out of scope here. Do not assume the ChEMBL organism is the
  assay host.
- **Name vs identity mismatch inside ChEMBL.** CHEMBL6132's `pref_name` is the
  generic "…KPC" even though its component is annotated KPC-2; CHEMBL6053 and
  CHEMBL5437 are named only "beta-lactamase"/"Class A carbapenemase" at the
  component level. Identity was therefore established from the UniProt record
  and sequence, never from the ChEMBL pref_name alone.
- **KPC-1 naming.** Q9F663 lists "KPC-1" as an alternative name. Per UniProt,
  KPC-1 and KPC-2 were shown to be the same protein; the name is historical
  and does not indicate a different variant.

---

## 5. Recommended candidates for human review

These are recommendations for the researcher to examine. **None is a confirmed
project target.** No target file has been written.

**KPC-2 (primary target):**
- **Best single reviewed record: CHEMBL6132 (Q9F663).** Reviewed, exact KPC-2,
  rich structural data.
- Sequence-identical alternatives, if a larger activity set is wanted:
  **CHEMBL3562180 (Q848S6)** and **CHEMBL5437 (A8DS27)**.
- **CHEMBL6053 (A9LM97)** only if fragment-level evidence is acceptable.
- The researcher must decide whether to use one target or pool several
  KPC-2 targets. Pooling mixes isolates and assays.

**NDM-1 (transfer-evaluation target):**
- **Reviewed record: CHEMBL1667695 (C7C422).** This is the curated NDM-1
  target and was **absent from the supplied shortlist**.
- Sequence-identical unreviewed alternative: **CHEMBL4295540 (E5KIY2)**, which
  is the only reviewed-grade-sequence NDM-1 record that was in the shortlist.
- **Do not use CHEMBL4295642 (H6WZS9) as NDM-1** — it is NDM-4.
- **CHEMBL5465386** is NDM-1 by sequence but is a pooled species-group target;
  prefer the single-organism record unless pooling is intended.

---

## 6. Unresolved uncertainties

1. **Shortlist completeness.** Seven of the eight discovery searches hit the
   200-record cap, so the candidate table is not exhaustive. Only the
   `carbapenemase` search (7/7) was complete. The reviewed NDM-1 target
   (CHEMBL1667695) was found here only because it also appeared via other
   queries — there may be further relevant KPC/NDM targets below the cap that
   this review has not seen.
2. **`search_terms` is not identity.** ChEMBL full-text search matches broad
   metadata. The KPC/NDM candidates were returned by unrelated queries such as
   "TEM-1 beta-lactamase" and "SHV-1 beta-lactamase", and the candidate table
   also contains many unrelated metallo-beta-lactamases (VIM, IMP, IND, GOB,
   L1, SFC-1, SME-3). The query that returned a record says nothing about its
   identity.
3. **Activity volume is unknown.** This review did not retrieve any activity,
   assay or compound data (out of scope). How many measurements each target
   has, and whether any single KPC-2 target has enough data for modelling,
   is exactly the D-005 question and is unanswered here.
4. **Assay host and assay comparability** cannot be judged from target
   metadata and were not examined.
5. **Pooling decisions** (several KPC-2 targets; NDM-1 single vs species-group;
   whether to include NDM-4 or other variants) are scientific choices left to
   the researcher.
6. **Unreviewed entries.** A8DS27 and E5KIY2 are TrEMBL (not manually curated).
   Their sequences are identical to the reviewed references, but their
   annotations are automatic.

---

## 7. Appendix A — source provenance (fetched 2026-12-13, all HTTP 200)

UniProt (`https://rest.uniprot.org/uniprotkb/{ACC}.json`):

| Accession | SHA-256 of response |
|---|---|
| Q9F663 | `2381e91673441333a60649ca090becf56b0ddcfcb212bd128ecc9bc3ea85417c` |
| A8DS27 | `fd44886af716792ab4bcb37a851aa4bed7e8162e3fe248b5d73fc3262cf647a8` |
| Q848S6 | `d42bbb953d52599350bfe17271f23238003943953f91c62dd623cc4862dba915` |
| A9LM97 | `fab9d8b6a938f668d868b2a42e558cbd0a5bd0d419e79c07036dd53af3cbf3ac` |
| E5KIY2 | `b26c1225dbab67f81aa961fcb61bb8936811b884a7955902b86943aaac226488` |
| H6WZS9 | `7452c0630f74333e289b4084e863b3a9cb263741db908fe531db333ddd0d0fed` |
| C7C422 | `58c922e4540acbdd510b962b63f7d24a4a9f66270d3a76b9ddea8dd8b69c7658` |

ChEMBL target detail (`https://www.ebi.ac.uk/chembl/api/data/target/{ID}.json`):

| Target | SHA-256 of response |
|---|---|
| CHEMBL6132 | `a12c2e23815835e2a48e2996b5df22d0369f76f459bfd3a29655f690f0e5225d` |
| CHEMBL5437 | `3718c21d284f5a732b34120fe23c8f930f796bde54bea6b8ebce3e53494715f8` |
| CHEMBL3562180 | `0d4a381ed18128566420df9063ba60069360ac90266a3323c2a96e00d103e463` |
| CHEMBL6053 | `b64ff736cabec47d71b5e762da599bd7dd71ebd16584d9be4e10242cf66c1e29` |
| CHEMBL4295540 | `034783b86aab173bac0bff79786314cd36ab45016799083a381ea0047f17e376` |
| CHEMBL4295642 | `bcebfc61e4033a061319951b5a3ea87cca3d5cd8cc293b1b975aabbf7e5296d5` |
| CHEMBL1667695 | `a8d266446a0df71aa61bb5688a7bb33c397edd6dcacd405c9b143a8cd0928e97` |
| CHEMBL5465386 | `7893824157bb1c3cb7fd7cf6123331925ff65077350e736314117f772bbe88b1` |
| status.json | `29dc1fb09487a8d2962253a4d0d92c4ded0aa0d831effab42445d0c3483d4740` |

Checksums are of the raw HTTP response bodies captured during this review. They
are a provenance record, not committed to the repository.

---

## 8. Phase 1.2 status and the next human decision

**Phase 1.2 is complete as an identity-verification step.** Every shortlisted
accession was checked against its authoritative UniProt record and its ChEMBL
target detail, and classified with evidence.

**Required human decision before the next gate:**
1. Choose the KPC-2 target(s): a single reviewed record (CHEMBL6132 is
   recommended) or a defined pool of the sequence-identical KPC-2 targets.
2. Choose the NDM-1 target(s), considering that the reviewed NDM-1 record
   (CHEMBL1667695) was not in the original shortlist, and that CHEMBL4295642
   is NDM-4, not NDM-1.
3. Decide explicitly whether any pooling (across KPC-2 targets, across NDM-1
   records, or across NDM variants) is intended.

Only after that decision, and only by the researcher, should any ChEMBL ID or
UniProt accession be written into `config/targets_confirmed.json`. This review
does not create or modify that file, does not select a target, and does not
open the next gate. D-005 (sufficiency of KPC-2 activity data) remains **OPEN**
and is not addressed here.
