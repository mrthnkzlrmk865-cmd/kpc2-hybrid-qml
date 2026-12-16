# D-058 — BACE-1 benchmark characterization

Target: **CHEMBL4822 (human BACE-1)** · generated (UTC) `2026-12-16T04:27:05Z` · ChEMBL release `ChEMBL_37`

Metrics computed from the already-committed raw BACE-1 files (no new retrieval). Decision rules were pre-registered in `reports/d058_characterization_prereg.json` **before** any value was observed and are applied here mechanically.

Usable unique compounds: **8066** · multi-measurement: **3338** · flagged (>1 log): **583**.

## (a) Scaffold diversity
- Unique Bemis–Murcko scaffolds: **2953**
- Largest family share: **0.015** (size 121)
- Top-10 cumulative share: **0.102**
- Singleton fraction: **0.234**
- **R1 → subsampling mode: `random_within_scaffold_split`**; R2 diversity label: MODERATE_OR_LOW

## (b) Assay heterogeneity
- Assays per compound (median/p90/max): 1.000 / 2.000 / 27.000
- Compounds per assay (median/p90/max): 7.000 / 35.000 / 501.000
- Cross-assay |ΔpIC50| for compounds in ≥2 assays (n=3214): median **0.198**, p90 1.246, frac>1log 0.161
- Coarse assay groups: {'biochemical/enzyme': 12721}
- **R3 → assay policy: `documented_limitation`**

## (c) Label noise
- Replicate spread of multi-measurement compounds (median/p90/max): 0.210 / 1.310 / 4.875
- Flagged-compound spread (median/p90/max): 1.393 / 2.421 / 4.875
- Median→farthest-replicate gap for flagged (median): 0.802 log units
- **R4 → flagged in primary: `keep_median`** (D-059)

## (d) pIC50 distribution
- Range [min, max]: [2.545, 10.959]; mean 6.739, median 6.839, std 1.234, skew -0.179
- Censoring over raw IC50 records (n=13777): censored fraction **0.051** (n_censored 703)
- Activity cliffs (ECFP4 Tanimoto ≥ 0.90, |ΔpIC50| ≥ 2.0): **128** pairs, 214 compounds (0.027 of set)
- **R5 censoring: `negligible`**; R6 cliffs: `record_caveat`; R7 skew: `approx_symmetric`

## (e) Time distribution
- Year span: **2002–2025** (24 distinct years)
- Max single-year compound share: **0.200**; last-5-years fraction: 0.100
- **R8 → temporal-split sensitivity: `optional`** (primary split stays scaffold-based, D-050)

## Decision summary (mechanical, pre-registered)

| rule | branch taken |
|---|---|
| R1_subsampling_mode | `random_within_scaffold_split` |
| R2_scaffold_diversity_label | `MODERATE_OR_LOW` |
| R3_assay_policy | `documented_limitation` |
| R4_flagged_primary | `keep_median` |
| R5_censoring | `negligible` |
| R6_activity_cliff_caveat | `record_caveat` |
| R7_skew | `approx_symmetric` |
| R8_temporal_split | `optional` |

## Figures

- `reports/figures/d058_bace1_scaffold_families.png`
- `reports/figures/d058_bace1_pic50_distribution.png`
- `reports/figures/d058_bace1_replicate_spread.png`
- `reports/figures/d058_bace1_assays_per_compound.png`
- `reports/figures/d058_bace1_compounds_per_year.png`

## Provenance
- Activity file: `BENCH_BACE1_IC50__20261215T211139Z.json`
- Assay file: `BENCH_BACE1_assays__20261215T211316Z.json`
- ChEMBL release: `ChEMBL_37`; generated UTC `2026-12-16T04:27:05Z`
- Frozen helpers reused unchanged: src/preprocess/{raw_loader,filters,standardize} (unchanged)
