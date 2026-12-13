# D-005 feasibility — KPC-2 IC50

**This report does not close D-005.** It records the audited count of unique, usable KPC-2 compounds produced by the real ChEMBL retrieval, and applies the documented decision rule to that count. D-005 stays OPEN as a decision; this is the evidence it will be closed against.

## Provenance

- Activity file: `data/raw/activities/KPC-2_IC50__20261213T113236Z.json`
- Assay file: `data/raw/assays/KPC-2_assays__20261213T113444Z.json`
- ChEMBL release (activities): ChEMBL_37
- ChEMBL release (assays): ChEMBL_37
- Retrieval params: `{'target_chembl_id': 'CHEMBL6132', 'standard_type': 'IC50'}`
- API total_count: 17; records retrieved: 17

## Stage-by-stage accounting

The table below contains all 12 D-005 stages (raw rows, the IC50 type, exact `=` relation, non-null value, nM-convertible unit, data-validity comment, confidence, canonical SMILES, RDKit standardization, unique compounds, median aggregation, and the >1-log-unit spread flag) in order. It also shows one extra row from the tested filter chain, a `finite p` guard applied after unit conversion, which only makes the audit more conservative.

| # | step | records before | removed | % removed | remaining | reason |
|---|------|---------------:|--------:|----------:|----------:|--------|
| 1 | raw records loaded | 17 | 0 | 0.0% | 17 | verbatim ChEMBL IC50 retrieval, no interpretation (file KPC-2_IC50__20261213T113236Z.json) |
| 2 | standard_type matches endpoint | 17 | 0 | 0.0% | 17 | keep only IC50 measurements; endpoints are not pooled |
| 3 | exact standard_relation | 17 | 0 | 0.0% | 17 | censored values ('>', '<') are not usable as regression targets |
| 4 | non-null standard_value | 17 | 0 | 0.0% | 17 | a missing value cannot be modelled |
| 5 | convertible concentration unit | 17 | 11 | 64.7% | 6 | mass-based or unknown units need molecular weight to convert, which is an added assumption (unsupported units: ['ug.mL-1'] (11 row(s))) |
| 6 | no adverse data_validity_comment | 6 | 0 | 0.0% | 6 | ChEMBL flags outside-typical-range and potential transcription errors here |
| 7 | confidence_score >= 8 | 6 | 0 | 0.0% | 6 | low-confidence target assignment weakens the target-activity link |
| 8 | canonical SMILES present | 6 | 0 | 0.0% | 6 | no structure means no features |
| 9 | finite pIC50 | 6 | 0 | 0.0% | 6 | guards against non-positive or non-finite values |
| 10 | RDKit standardization success | 6 | 0 | 0.0% | 6 | a structure that will not standardize cannot be featurized; failures are kept in the audit, not silently dropped (no failures) |
| 11 | unique compounds (stereo-preserving canonical SMILES) | 6 | 1 | 16.7% | 5 | duplicate measurements of one standardized structure collapse to one compound; stereoisomers are kept distinct (D-008) |
| 12 | median aggregation of duplicate measurements | 5 | 0 | 0.0% | 5 | 1 compound(s) had more than one measurement; the median pIC50 is taken (D-009). Single-measurement compounds are unchanged |
| 13 | flag > 1 log-unit spreads (NOT auto-dropped) | 0 | 0 | 0.0% | 0 | 0 compound(s) disagree by more than 1 log unit across replicate measurements; flagged for assay-context review (D-009), retained in the count |

## Where the records went

The single largest reduction is the **convertible concentration unit** stage (11 of 17 records removed): mass-based or unknown units need molecular weight to convert, which is an added assumption (unsupported units: ['ug.mL-1'] (11 row(s))).

Records removed for a *measurement-format* reason (censored relation, mass-based units, missing/non-finite value) are not evidence that the compound is inactive or irrelevant; they are simply not usable as a numeric regression target without an added assumption (e.g. a molecular-weight conversion for mass units, which is a separate, documented decision and is NOT applied here). They are reported, not silently converted.

## Result

- **Unique usable compounds: 5**
- Compounds with >1 measurement (median-aggregated): 1
- Compounds flagged for >1 log-unit spread (retained): 0
- Confidence filter applied: True (>= 8)

- **D-005 band: <150**
- Documented action: Single-target modelling is not defensible. Take D-004 or reframe the project around the Phase 8 diagnostics, which do not need the dataset.
