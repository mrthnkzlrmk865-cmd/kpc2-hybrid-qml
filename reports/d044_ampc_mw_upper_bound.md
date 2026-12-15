# D-044 mass-unit MW upper bound — AmpC *E. coli* (CHEMBL2026)  [SECONDARY, NOT FOR SELECTION]

> **This number must NOT be used for benchmark selection.** D-049/D-051 select on the
> baseline nM-only usable count (the frozen `_TO_NM` excludes mass units, D-044). This
> upper bound applies the D-044 assumption (ug·mL⁻¹ → nM via RDKit average MolWt) only to
> show **how much AmpC IC50 data is censored by mass-unit reporting**. Using it to clear a
> threshold would be post-hoc manipulation.

- ChEMBL release: **ChEMBL_37**; endpoint: **IC50**; confidence ≥ 8
- Raw IC50 records: **412**
- Mass-unit rows (ug·mL⁻¹) converted to nM under the D-044 assumption: **0**

| quantity | unique usable compounds | D-005 band |
|---|---:|---|
| baseline (nM only — the count used for selection) | **199** | 150-299 |
| D-044 upper bound (mass units converted) | **199** | 150-299 |
| difference attributable to mass-unit censoring | **+0** | — |

Even the upper bound (199) remains below the pre-registered ≥ 300 threshold and below
the D-052 design-derived threshold (242), so it changes **no** decision. It is reported
purely as disclosure of measurement-format loss (consistent with the Phase 1.5 finding
that mass-unit reporting, not inactivity, is the dominant usable-data loss for these
β-lactamase IC50 sets).

Provenance: raw retrieval + sidecar under `data/raw/.../BENCH_AmpC_Ecoli_*`; computed by
the tested `run_mw_sensitivity()` in `scripts/03_feasibility_d005.py` (D-044).
