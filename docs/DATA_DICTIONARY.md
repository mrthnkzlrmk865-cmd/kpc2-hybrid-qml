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
| `molecule_chembl_id` | str | **(to verify)** Original molecule ID |
| `contributing_molecule_ids` | str | `\|`-joined IDs that collapsed into this row |
| `scaffold` | str | Bemis-Murcko scaffold SMILES (`includeChirality=False`) |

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
| `n_assays`, `assay_ids` | int, str | Distinct assays contributing |
| `n_documents`, `document_ids` | int, str | Distinct source publications |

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
- Mass-based units (`ug.mL-1`) are **rejected, not converted** — conversion
  needs molecular weight and adds an assumption. Rejections are counted.
- Censored relations (`>`, `<`) are rejected: unusable as regression targets.
- Angles in radians. Bottleneck output range `(−π/2, π/2)` via `tanh × π/2`.
- Qubit 0 is the most significant bit of the state index (PennyLane convention).
