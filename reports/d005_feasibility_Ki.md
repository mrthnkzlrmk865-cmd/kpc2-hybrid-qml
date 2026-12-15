# D-005 feasibility — KPC-2 Ki

**This report does not close D-005.** It records the audited count of unique, usable KPC-2 compounds produced by the real ChEMBL retrieval, and applies the documented decision rule to that count. D-005 stays OPEN as a decision; this is the evidence it will be closed against.

## Provenance

- Activity file: `data/raw/activities/KPC-2_Ki__20261215T170128Z.json`
- Assay file: `data/raw/assays/KPC-2_Ki_assays__20261215T170231Z.json`
- ChEMBL release (activities): ChEMBL_37
- ChEMBL release (assays): ChEMBL_37
- Retrieval params: `{'target_chembl_id': 'CHEMBL6132', 'standard_type': 'Ki'}`
- API total_count: 3; records retrieved: 3

## Stage-by-stage accounting

The table below contains all 12 D-005 stages (raw rows, the IC50 type, exact `=` relation, non-null value, nM-convertible unit, data-validity comment, confidence, canonical SMILES, RDKit standardization, unique compounds, median aggregation, and the >1-log-unit spread flag) in order. It also shows one extra row from the tested filter chain, a `finite p` guard applied after unit conversion, which only makes the audit more conservative.

| # | step | records before | removed | % removed | remaining | reason |
|---|------|---------------:|--------:|----------:|----------:|--------|
| 1 | raw records loaded | 3 | 0 | 0.0% | 3 | verbatim ChEMBL Ki retrieval, no interpretation (file KPC-2_Ki__20261215T170128Z.json) |
| 2 | standard_type matches endpoint | 3 | 0 | 0.0% | 3 | keep only Ki measurements; endpoints are not pooled |
| 3 | exact standard_relation | 3 | 0 | 0.0% | 3 | censored values ('>', '<') are not usable as regression targets |
| 4 | non-null standard_value | 3 | 0 | 0.0% | 3 | a missing value cannot be modelled |
| 5 | convertible concentration unit | 3 | 0 | 0.0% | 3 | mass-based or unknown units need molecular weight to convert, which is an added assumption |
| 6 | no adverse data_validity_comment | 3 | 1 | 33.3% | 2 | ChEMBL flags outside-typical-range and potential transcription errors here |
| 7 | confidence_score >= 8 | 2 | 0 | 0.0% | 2 | low-confidence target assignment weakens the target-activity link |
| 8 | canonical SMILES present | 2 | 0 | 0.0% | 2 | no structure means no features |
| 9 | finite pKi | 2 | 0 | 0.0% | 2 | guards against non-positive or non-finite values |
| 10 | RDKit standardization success | 2 | 0 | 0.0% | 2 | a structure that will not standardize cannot be featurized; failures are kept in the audit, not silently dropped (no failures) |
| 11 | unique compounds (stereo-preserving canonical SMILES) | 2 | 0 | 0.0% | 2 | duplicate measurements of one standardized structure collapse to one compound; stereoisomers are kept distinct (D-008) |
| 12 | median aggregation of duplicate measurements | 2 | 0 | 0.0% | 2 | 0 compound(s) had more than one measurement; the median pKi is taken (D-009). Single-measurement compounds are unchanged |
| 13 | flag > 1 log-unit spreads (NOT auto-dropped) | 0 | 0 | 0.0% | 0 | 0 compound(s) disagree by more than 1 log unit across replicate measurements; flagged for assay-context review (D-009), retained in the count |

## Where the records went

The single largest reduction is the **no adverse data_validity_comment** stage (1 of 3 records removed): ChEMBL flags outside-typical-range and potential transcription errors here.

Records removed for a *measurement-format* reason (censored relation, mass-based units, missing/non-finite value) are not evidence that the compound is inactive or irrelevant; they are simply not usable as a numeric regression target without an added assumption (e.g. a molecular-weight conversion for mass units, which is a separate, documented decision and is NOT applied here). They are reported, not silently converted.

## Result

- **Unique usable compounds: 2**
- Compounds with >1 measurement (median-aggregated): 0
- Compounds flagged for >1 log-unit spread (retained): 0
- Confidence filter applied: True (>= 8)

- **D-005 band: <150**
- Documented action: Single-target modelling is not defensible. Take D-004 or reframe the project around the Phase 8 diagnostics, which do not need the dataset.
