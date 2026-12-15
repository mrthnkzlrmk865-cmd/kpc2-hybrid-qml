# D-005 sensitivity (D-044 mass-unit UPPER BOUND) — KPC-2 IC50

**This is an UPPER BOUND, not a corrected count.** It is the primary D-005 IC50 accounting re-run with one documented assumption added (D-044): `ug.mL-1` measurements are converted to nM using the RDKit average molecular weight of the parent ChEMBL structure. Salt / free-base form, purity and assay-format differences are unmodelled, so the converted values are optimistic. The primary count (`reports/d005_feasibility_IC50.md`) is unchanged and remains the count of record.

## Provenance

- Activity file: `data/raw/activities/KPC-2_IC50__20261213T113236Z.json`
- Assay file: `data/raw/assays/KPC-2_assays__20261213T113444Z.json`
- ChEMBL release (activities): ChEMBL_37
- ChEMBL release (assays): ChEMBL_37
- Retrieval params: `{'target_chembl_id': 'CHEMBL6132', 'standard_type': 'IC50'}`
- Mass-unit rows converted: 11

## Stage-by-stage accounting (with D-044 pre-conversion)

| # | step | records before | removed | % removed | remaining | reason |
|---|------|---------------:|--------:|----------:|----------:|--------|
| 1 | raw records loaded | 17 | 0 | 0.0% | 17 | verbatim ChEMBL IC50 retrieval, no interpretation (file KPC-2_IC50__20261213T113236Z.json) |
| 2 | D-044 mass-unit -> nM pre-conversion (UPPER BOUND) | 17 | 0 | 0.0% | 17 | ug.mL-1 rewritten to nM using RDKit average MolWt; a documented assumption (D-044), NOT a corrected count (11 mass-unit row(s) converted to nM via RDKit MolWt (MW range 348.4-466.4 g/mol)) |
| 3 | standard_type matches endpoint | 17 | 0 | 0.0% | 17 | keep only IC50 measurements; endpoints are not pooled |
| 4 | exact standard_relation | 17 | 0 | 0.0% | 17 | censored values ('>', '<') are not usable as regression targets |
| 5 | non-null standard_value | 17 | 0 | 0.0% | 17 | a missing value cannot be modelled |
| 6 | convertible concentration unit | 17 | 0 | 0.0% | 17 | mass-based or unknown units need molecular weight to convert, which is an added assumption |
| 7 | no adverse data_validity_comment | 17 | 0 | 0.0% | 17 | ChEMBL flags outside-typical-range and potential transcription errors here |
| 8 | confidence_score >= 8 | 17 | 0 | 0.0% | 17 | low-confidence target assignment weakens the target-activity link |
| 9 | canonical SMILES present | 17 | 0 | 0.0% | 17 | no structure means no features |
| 10 | finite pIC50 | 17 | 0 | 0.0% | 17 | guards against non-positive or non-finite values |
| 11 | RDKit standardization success | 17 | 0 | 0.0% | 17 | a structure that will not standardize cannot be featurized; failures are kept in the audit, not silently dropped (no failures) |
| 12 | unique compounds (stereo-preserving canonical SMILES) | 17 | 2 | 11.8% | 15 | duplicate measurements of one standardized structure collapse to one compound; stereoisomers are kept distinct (D-008) |
| 13 | median aggregation of duplicate measurements | 15 | 0 | 0.0% | 15 | 2 compound(s) had more than one measurement; the median pIC50 is taken (D-009) |
| 14 | flag > 1 log-unit spreads (NOT auto-dropped) | 1 | 0 | 0.0% | 1 | 1 compound(s) disagree by more than 1 log unit across replicate measurements; flagged (D-009), retained |

## Result (upper bound)

- **Unique usable compounds (UPPER BOUND): 15**
- Mass-unit rows converted and admitted: 11
- D-005 band at the upper bound: **<150**

Interpret this as: *even if* every mass-unit measurement were a usable molar potency (which is not established), the count would be at most this. Compare it to the threshold, not to the primary count.
