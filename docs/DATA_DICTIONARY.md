# Data dictionary

**Important:** the schemas below are the *intended* outputs of the pipeline.
Phase 1 has not run (D-001), so no file described here exists yet with real
data. Field names taken from the ChEMBL API are marked **(to verify)** — they
must be confirmed against `reports/activity_schema_*.json` before being relied
on. This file is updated once the schema probe runs.

---

## `data/raw/**` — immutable retrieved records

Verbatim JSON arrays as returned by ChEMBL, named
`<label>__<UTC timestamp>.json`. **Never edited, never overwritten.** Each has
a sibling `<label>__<timestamp>.provenance.json`:

| Field | Type | Meaning |
|---|---|---|
| `endpoint` | str | ChEMBL endpoint queried |
| `params` | object | Query parameters sent |
| `urls` | list[str] | Every URL fetched, including pagination |
| `started_utc` / `finished_utc` | str | ISO-8601 UTC |
| `http_statuses` | list[int] | Status per request |
| `n_records` | int | Records written |
| `total_count_reported` | int \| null | API's own `page_meta.total_count` |
| `chembl_release` | str \| null | **Critical for reproducibility** — activity records change between releases |
| `client_version` | str | Client version that produced the file |
| `total_count_observations` | list[object] | One entry per successfully parsed page, in page order. Each entry has: `page` (int, 1-based page number); `url` (str, that page's entry in `urls`); `total_count_present` (bool, whether that page's `page_meta` had a `total_count` key); `total_count` (that page's raw value, with its JSON type kept, uncoerced and unvalidated). An absent key is recorded as `total_count_present: false, total_count: null`. An explicit `null` is recorded as `total_count_present: true, total_count: null`. The list is empty when no page was requested. This field is additive and comes last (PR #27); `total_count_reported` keeps its meaning (first non-null value) |

A raw file whose `chembl_release` is null is not fully reproducible; re-retrieve
it once the status endpoint is reachable.

## `config/targets_confirmed.json` — human-verified targets

Written by a person, never by a script.

| Field | Meaning |
|---|---|
| `chembl_release_verified` | Release the IDs were checked against |
| `verified_by`, `verified_date` | Who confirmed, when |
| `targets.primary` | KPC-2: `target_chembl_id`, `uniprot_accession`, `notes` |
| `targets.transfer_eval` | NDM-1, same fields |
| `targets.optional_classA_pool` | Only if D-004 is invoked |

Verification means: `target_type == "SINGLE PROTEIN"`, correct organism, and
the UniProt accession checked on uniprot.org to be the intended protein.

## `reports/target_candidates.csv`

`search_term`, `target_chembl_id`, `pref_name`, `target_type`, `organism`,
`tax_id`, `species_group_flag`, `n_components`, `component_accessions`,
`component_descriptions`.

## `data/processed/kpc2_ic50_clean.csv`

One row per unique standardized structure. **`pIC50` only** — never mixed
with pKi (D-006).

### Identity and provenance
| Column | Type | Meaning |
|---|---|---|
| `std_smiles` | str | Isomeric canonical SMILES after standardization. **Primary key.** Stereochemistry preserved (D-008) |
| `std_smiles_no_stereo` | str | Stereo-stripped key, for a documented ablation only |
| `canonical_smiles` | str | Original SMILES as retrieved, unmodified |
| `molecule_chembl_id` | str | **(to verify)** Original molecule ID, taken from the representative row (see below) |
| `contributing_molecule_ids` | str | `\|`-joined distinct molecule IDs of the **used** rows only (see below) |
| `representative_row_position` | int | 0-based position, in the frame passed to `aggregate_duplicates`, of the row the representative fields come from (see below) |
| `scaffold` | str | Bemis-Murcko scaffold SMILES (`includeChirality=False`). Scaffold-label semantics for the splitter are documented under "Scaffold labels and the splitter" below |

Rules applied by `aggregate_duplicates` (`src/preprocess/standardize.py`;
checked with synthetic tests only, not yet on real pipeline output):

- A row is **used** when its measurement entered the group's statistics;
  rows with a missing key, a missing measurement or an invalid measurement
  are **excluded** (see `return_accounting=True`). With the default
  arguments a group is one (`std_smiles`, `standard_type`) pair.
- **Representative row:** the group's first used row in input order (by
  position, not index label). `molecule_chembl_id`, `canonical_smiles`,
  `scaffold`, `std_mw` and `std_smiles_no_stereo` are copied from that row
  as stored; a missing value there stays missing and is not filled from
  other rows. `representative_row_position` is its position in the frame
  given to the function, not a position in any raw file.
- **Provenance lists** (`assay_ids`, `document_ids`,
  `contributing_molecule_ids`) hold the distinct IDs of the used rows only,
  sorted and `|`-joined; excluded rows never contribute. Missing IDs are
  not listed; if no used row has an ID the list is empty (`""`).
- **ID format:** in the assay, document and `molecule_chembl_id` input
  columns, null values (None/NaN/NA/NaT) are ignored; every other value
  must be a string that is not empty or whitespace-only and does not
  contain `|`. Anything else (e.g. the number `7`) raises `ValueError`; this
  is checked on every input row, excluded rows included. IDs are not
  converted or normalised (case and surrounding whitespace are kept).

### Activity
| Column | Type | Meaning |
|---|---|---|
| `pIC50` | float | `9 − log10(IC50 in nM)`; **median** across contributing records |
| `pIC50_mean` / `_min` / `_max` | float | Distribution of contributing values |
| `pIC50_spread` | float | `max − min`. `> 1.0` ⇒ flagged for inspection (D-009) |
| `value_nM` | float | IC50 in nM before the log transform |
| `n_records` | int | Measurements contributing |
| `aggregation` | str | `single` or `median` |

### Assay context (required for comparability judgements)
| Column | Type | Meaning |
|---|---|---|
| `n_assays`, `assay_ids` | int, str | Distinct assay IDs of the used rows; `n_assays` = number of IDs in `assay_ids` |
| `n_documents`, `document_ids` | int, str | Distinct document (publication) IDs of the used rows; `n_documents` = number of IDs in `document_ids` |

### Computed properties
| Column | Type | Meaning |
|---|---|---|
| `std_mw` | float | MW after standardization (filter range 150-700 Da) |
| `std_n_fragments` | int | Fragments in the *original* structure (>1 ⇒ salt) |
| `std_had_charge` | bool | Original carried a formal charge |
| `std_tautomer_changed` | bool | Canonicalization altered the tautomer |

`data/processed/kpc2_ki_clean.csv` is identical with `pKi` in place of `pIC50`.

## `reports/standardization_audit.csv`

Every input record, including failures: `canonical_smiles`, `std_ok`,
`std_failure_reason` (`empty_smiles`, `parse_failed`,
`fragment_choice_failed`, `no_carbon`, `exception:<Type>`). Failures are
recorded, never silently dropped.

## Filter audit table

Produced by `FilterLog.to_dataframe()`: `step`, `reason`, `detail`,
`n_before`, `n_removed`, `pct_removed`, `n_after`. Steps chain — each row's
`n_after` equals the next row's `n_before`, which is asserted in
`scripts/test_filters.py`.

A step named `... SKIPPED` means a filter the roadmap proposed could **not**
be applied because the field was absent. Those rows must be read before
describing the dataset as quality-filtered.

The step `convertible concentration unit` gives every rejected row exactly
one category, the first that applies:

1. **missing unit** — `None`, NaN, `pd.NA`, or an empty / whitespace-only
   string. The text `"None"` is a real (unsupported) unit, not a missing one.
2. **unsupported unit** — a unit `to_nM` does not know (for example
   `ug.mL-1`). The unit is named exactly as given.
3. **invalid value with a supported unit** — the unit is known, but the value
   is not numeric, not finite, zero or negative.

A row with a bad unit and a bad value is counted once, under its unit
category. `n_removed` is the number of distinct rejected rows and equals the
sum of the category counts. The `detail` lists only the categories that
occur, always in this order and format:

`unsupported units: [<names, sorted>] (N row(s)); missing units: N row(s); invalid values with a supported unit: N row(s)`

and is empty when the step removes nothing. The detail does not depend on the
row order. The earlier format `unconvertible units seen: [...]` is no longer
produced; read old audit tables with that in mind.

This behaviour is verified only by synthetic tests (`scripts/test_filters.py`,
`scripts/audit_synthetic_data_pipeline.py`); it does not imply that the
pipeline has been run on real records.

## `reports/gradient_variance.csv` — exists, with real data

| Column | Meaning |
|---|---|
| `n_qubits`, `n_layers` | Circuit size |
| `observable` | `local` (⟨Z₀⟩) or `global` (⟨Z₀…Z_{n−1}⟩) |
| `init` | `small_angle_0.01` or `uniform_0_2pi` |
| `n_params` | `n_layers × n_qubits × 3` |
| `n_repeats` | Random initializations (200) |
| `grad_var`, `grad_std` | Variance / SD of ∂C/∂θ₀ across initializations |
| `grad_abs_mean`, `grad_abs_max`, `grad_mean` | Magnitude summaries |

Settings recorded in `reports/gradient_variance_provenance.json` (seed, ranges,
param index, simulator, library versions).

## Units and conventions

- Activities stored in **nM** before the log transform; `pX = 9 − log10(X in nM)`.
- Accepted concentration units: `nM`, `uM`, `mM`, `M`, `pM`, `fM`, and
  micromolar written with either micro character, U+00B5 MICRO SIGN (`µM`)
  or U+03BC GREEK SMALL LETTER MU (`μM`). These are explicit aliases; no
  Unicode normalisation is applied, matching is case-sensitive, and other
  look-alike characters are rejected as unsupported units.
- Mass-based units (`ug.mL-1`) are **rejected, not converted** — conversion
  needs molecular weight and adds an assumption. Rejections are counted.
- Censored relations (`>`, `<`) are rejected: unusable as regression targets.
- Angles in radians. Bottleneck output range `(−π/2, π/2)` via `tanh × π/2`.
- Qubit 0 is the most significant bit of the state index (PennyLane convention).

## Metadata propagation (`DataFrame.attrs`)

Policy: **`DataFrame.attrs` is not a supported carrier of critical metadata.**
pandas may or may not copy `attrs` across an operation, and the behaviour is
version-dependent; in particular `aggregate_duplicates` builds a fresh frame
and does not carry `attrs` over, and `attrs` is not written to CSV. Therefore:

- Critical metadata (identity, provenance, units, target, split assignment)
  must travel in **explicit columns** or in an **explicitly managed sidecar
  file**, never only in `attrs`.
- Losing `attrs` at any stage is **not** a contract violation, and no
  production code may depend on `attrs` being preserved.
- The pipeline neither promises to keep `attrs` nor forcibly clears it; the
  value is left to pandas and must not be relied upon.

This is a decision (option B); it is verified by the synthetic audit
(`T1c`), which also checks that no production module reads or writes `.attrs`.

## Scaffold labels and the splitter

`scaffold_split_indices` (`src/preprocess/standardize.py`) expects every label
to be a **non-empty string**. `None`, NaN, `pd.NA`, `NaT`, an empty or
whitespace-only string, and any non-string value are **rejected** with a
`ValueError` naming their positions; they are never merged into one group or
given a generated label.

Open question (unverified, tracked as `T7f` SPEC_ONLY): RDKit's
`MurckoScaffoldSmiles` can return an **empty string** for a molecule with no
ring system (an acyclic molecule). It has **not** been verified here (RDKit is
not run in these sessions) whether an empty `scaffold` value in real pipeline
output means "acyclic" or "scaffold generation failed / missing". Until the
upstream generation behaviour is confirmed, the splitter treats an empty
string as invalid, and **no sentinel** (for example `__ACYCLIC__`) is
introduced. The choice of a sentinel for genuinely acyclic molecules, and
whether all acyclic records share one group or are split, is deferred to that
confirmation. This is a decision pending upstream verification, not a bug.

**Resolved for the BACE-1 dataset (2026-12-16, Phase 4).** RDKit is now run in
this session, so T7f was checked directly against the real pipeline output: the
`bace1_dataset.csv` has **20** compounds with an empty (`NaN`) `scaffold`, and
**all 20 have `RingCount == 0`** (and all parse). An empty Bemis-Murcko scaffold
here therefore means **acyclic** (no ring system), not "generation failed". The
original note above is kept unchanged. For the Phase-4 split only,
`scripts/40_split.py` maps the empty / missing scaffold to the single non-blank
sentinel `__NO_SCAFFOLD__` so the frozen splitter (which still rejects blank
labels) places all ring-less compounds in **one** scaffold group — matching the
frozen characterization's empty-string group (D-058's 2953 = 2952 ring + 1
empty). The sentinel lives in the split script, not in the splitter or the
dataset CSV; the splitter's blank-label contract is unchanged.

## `data/processed/bace1_dataset.csv` — Phase-2 benchmark dataset

One row per usable BACE-1 (`CHEMBL4822`) compound, built by
`scripts/20_build_dataset.py` from the committed raw records via the frozen
preprocessing contracts (no new retrieval). 8066 rows. Columns:

| Column | Type | Meaning |
|---|---|---|
| `std_smiles` | str | standardized isomeric canonical SMILES (D-008, stereo kept); the compound key |
| `canonical_smiles` | str | representative original ChEMBL canonical SMILES |
| `molecule_chembl_id` | str | representative ChEMBL molecule id (unique per row) |
| `scaffold` | str | Bemis-Murcko scaffold SMILES; empty/`NaN` = acyclic (see T7f resolution above) |
| `pIC50` | float | **primary target**: median pIC50 over the compound's records (D-009 median aggregation) |
| `pIC50_mean/min/max/spread` | float | aggregation descriptive stats; `spread` = max − min (log units) |
| `n_records` | int | number of usable IC50 records aggregated into this row |
| `n_assays` | int | number of distinct assays contributing |
| `assay_ids` | str | `;`-joined contributing assay ids |
| `n_documents` | int | number of distinct source documents |
| `flag_high_spread` | bool | `n_records > 1 & spread > 1.0 log` (583 True) — **kept in primary** (D-009/D-059); marks the D-059 exclude-flagged sensitivity subset |
| `cross_assay_disagree_gt1log` | bool | per-assay median pIC50 range > 1 log across ≥2 assays (517 True) — **kept in primary** (D-061); marks the D-061 cross-assay exclusion sensitivity subset |
| `year_min/year_max` | int/float | first/last document year for the compound (`NaN` if unknown) |

Provenance + SHA-256 in `bace1_dataset.manifest.json`. The 583 and 517 flagged
subsets stay in the primary set and are only *marked*, never dropped; the
sensitivity re-runs (D-059, D-061) use these columns in the training phases.

## `data/processed/bace1_features_*` — Phase-3 features

Built by `scripts/30_featurize.py`, row-aligned to `bace1_dataset.csv`
(`row_order_sha256` in the manifest). `bace1_features_ecfp4.npz` is a scipy CSR
`uint8` matrix 8066×2048 (ECFP4 = Morgan radius 2, 2048 bits, binary).
`bace1_features_descriptors.npy` is a `float32` matrix 8066×**217** (the full
RDKit descriptor set; **D measured, not assumed 200**). Missing values are
`NaN` (86 cells across 13 descriptors) — a descriptor that errors, is non-finite
in float64, or is finite in float64 but overflows float32 (e.g. `Ipc`) and is
mapped to `NaN` on the cast; the stored array holds **0** inf. No scaling or
imputation is applied here (fitted per training fold in Phase 5 to avoid
leakage). Dimensions, descriptor names, NaN counts and per-file SHA-256 are in
`bace1_features.manifest.json`.

## `data/processed/bace1_split.json` — Phase-4 fixed scaffold split

Built by `scripts/40_split.py` (D-064 materialization). A 5-fold Bemis-Murcko
scaffold split via the frozen `scaffold_split_indices`. Keys: `report` (per-fold
compound and scaffold counts), `fixed_test_set` (fold 0 — **1614**
`molecule_chembl_ids` plus `ordered_ids_sha256`, the frozen membership hash),
`training_pool` (folds 1–4, 6452 compounds), `fold_id_lists` (all five folds'
id lists), and `scaffold_leakage_check` (asserts no scaffold spans >1 fold —
`leaked: false`). Per D-064/D-050 the test set is constant across all n and all
R=42 repeats; subsamples are drawn only from the training pool. SHA-256 of the
file in `bace1_split.manifest.json`. (Per D-066 the operative repeat count is
now R=45; the split artifact itself is independent of R.)

## `data/processed/bace1_projection_2265to4.npz` — Phase-3 fixed projection (D-067)

Built by `scripts/31_reduce_representation.py`. A single array `R` of shape
`(2265, 4)`, `float64`: the **fixed, data-independent** Gaussian random
projection that reduces the 2265-dim feature vector (ECFP4 2048 + 217
descriptors) to **d = 4** — the number of qubits in architecture F, which
angle-embeds one feature per qubit. Entries are iid `N(0,1)` scaled by
`1/√2265` (Johnson–Lindenstrauss), drawn from `numpy.random.default_rng(20260118)`.
It has **0 trainable parameters** and is fit to **no data**: a fixed
featurization shared identically by the quantum and the classical arm, not a
learned encoder (this is how D-067 resolves the D-037 encoder-size risk). The
per-training-subsample scaling/imputation that precedes it (D-067b) is fit only
on the n training compounds in Phase 5 and is **not** part of this artifact.
`bace1_projection.manifest.json` carries provenance, the SHA-256, and a
diagnostic summary (reduced dimension, sparsity, and a pairwise-distance
information-loss indicator — for d = 4 the loss is large and reported honestly,
shared by both arms). **Superseded by D-069 (2026-12-16):** this random
projection failed the D-068 representation signal gate (no better than the mean
predictor), so it is NOT the representation Phase 5/6 uses. It is kept only as a
historical record of the rejected method; see
`bace1_representation_apriori4.npy` below.

## `data/processed/bace1_representation_apriori4.npy` — Phase-4 frozen representation (D-069)

Built by `scripts/32_representation_gate.py`. A `float32` matrix of shape
`(8066, 4)`: the four **a-priori, convention-chosen** RDKit descriptors that
replace the rejected random projection — in frozen order **MolWt, MolLogP, TPSA,
NumHDonors** (Lipinski Rule of Five + Veber). Row i aligns with row i of
`bace1_dataset.csv`. Values are the **raw** descriptor values (with `NaN` where a
descriptor was non-finite); **no scaling or imputation is applied in this file** —
median imputation + StandardScaler are fit **within each training subsample** in
Phase 5 (D-067b). The selection has **0 trainable parameters** and **no data
dependence** (it comes from convention, not a performance search), and it
**passes** the D-068 gate (better model ≥ 5% validation-RMSE reduction over the
mean predictor; see `reports/d068_representation_gate.{md,json}`). d = 4 matches
architecture F's n = 4 qubits (one feature per qubit). Provenance, descriptor
indices and SHA-256 in `bace1_representation_apriori4.manifest.json`.
