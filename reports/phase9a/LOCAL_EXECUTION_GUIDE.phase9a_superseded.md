# Local execution guide

Everything in this repository that could run without network access or heavy
dependencies has been run. Two gates remain, both environmental:

1. **PennyLane numerical parity** (D-023) — needs `pennylane` + `torch`.
2. **ChEMBL data feasibility** (D-005) — needs network access to
   `www.ebi.ac.uk` and `rdkit`.

Run these on a machine with normal internet access. Expected total time:
~15 minutes plus download time.

---

## 0. Prerequisites

- Python **3.11** (see D-002 — not 3.13; RDKit/PyTorch/PennyLane wheels are
  most consistent on 3.11)
- `conda` or `mamba` (RDKit is not reliably pip-installable on all platforms)
- Outbound HTTPS to `www.ebi.ac.uk` and the package registries

```bash
git clone <your copy of this repository>   # or copy the folder
cd kpc2-hybrid-qml
```

## 1. Build the environment

```bash
conda env create -f environment.yml
conda activate kpc2-qml
python scripts/00_preflight.py
```

**Expected:** every required dependency `OK`, and both network checks `OK`.
If `rdkit` fails, you are not on conda-forge; do not fall back to pip.

**Pin the environment once it builds** (the current `environment.yml` uses
bounds, which are a starting point, not a record):

```bash
conda env export --no-builds > environment.lock.yml
```

## 2. Gate 1 — PennyLane parity (closes D-023)

```bash
# Reproducibility note: the Phase 8B script must be run with PYTHONHASHSEED
# pinned (see audit note C-1). Phase 9A scripts do not need it.
PYTHONHASHSEED=0 python -I scripts/test_pennylane_parity.py
```

**Expected on success:** a line naming the PennyLane version and device,
then `N/N checks passed`, exit code 0. It compares, at tolerance **1e-10**,
across all six architectures and four (n, depth) settings:

- full measurement vectors
- per-parameter gradients (parameter-shift vs `qml.jacobian`)
- full-readout gradients
- that dropped final `ω` parameters are inert in PennyLane too

**Exit code 77 means BLOCKED** — PennyLane is not installed. Do not report
that as a pass.

Please return: the complete stdout, plus

```bash
python -c "import pennylane, sys; print(pennylane.version(), sys.version)"
```

so the exact versions can be recorded in the provenance.

Also re-run the dependency-free suites to confirm nothing regressed:

```bash
python -I scripts/test_numpy_sim.py          # expect 10/10
python -I scripts/test_filters.py            # expect 20/20
python -I scripts/test_reference_circuit.py  # expect 28/28
python -I scripts/14_pennylane_source_parity.py   # expect 6/6
```

## 3. Gate 2 — ChEMBL data feasibility (closes D-005)

### 3a. Discover candidate targets

```bash
python scripts/01_discover_targets.py
```

**Outputs:** `data/raw/target_discovery/*.json` (+ `.provenance.json`
sidecars), `reports/target_candidates.csv`,
`config/targets_confirmed.template.json`.

### 3b. Verify the targets BY HAND — this step is not automatable

Open `reports/target_candidates.csv`. For KPC-2 and NDM-1, confirm:

- `target_type == "SINGLE PROTEIN"`
- the organism is correct
- the UniProt accession in `component_accessions` is the intended protein —
  **check it on uniprot.org**, do not trust the name

A target whose name contains "KPC" is not evidence. Then:

```bash
cp config/targets_confirmed.template.json config/targets_confirmed.json
# fill in: target_chembl_id, uniprot_accession, verified_by, verified_date
```

`scripts/02_fetch_activities.py` refuses to run until this file exists with a
non-empty primary target ID. That refusal is intentional.

### 3c. Inspect the live schema before filtering

```bash
python scripts/02_fetch_activities.py --endpoint IC50 --probe-only
cat reports/activity_schema_IC50.json
```

Read `roadmap_field_check`. It reports whether `assay_confidence_score`
exists on the activity endpoint (it probably does not) and whether
`confidence_score` exists on the assay endpoint. **Filter only on a field
reported `true`.** Do not filter on an assumed field (D-007).

### 3d. Retrieve IC50 and Ki separately

```bash
python scripts/02_fetch_activities.py --endpoint IC50
python scripts/02_fetch_activities.py --endpoint Ki
python scripts/02_fetch_activities.py --endpoint IC50 --target transfer_eval  # NDM-1
```

They go to separate files and must never be pooled (D-006). NDM-1 stays
external to KPC-2 training (D-003).

Each retrieval writes an immutable timestamped JSON plus a
`.provenance.json` recording URLs, UTC timestamps, HTTP statuses, record
counts and — critically — the **ChEMBL release**. A dataset without a
recorded release is not reproducible.

### 3e. Report counts

Phase 2 (standardization + the audited filter chain) is written but has never
been executed against real data. When you run it, report the **full filter
audit table**, not just the final number: records before, removed, % removed,
remaining, and reason for every step — including any step logged as
`SKIPPED`, which means a filter the roadmap proposed could not be applied.

Then apply **D-005** to the unique-compound count after standardization and
deduplication:

| unique usable KPC-2 compounds | action |
|---|---|
| ≥ 300 | proceed with single-target KPC-2 |
| 150–299 | proceed with reduced capacity; state the limitation prominently |
| < 150 | single-target modelling is not defensible; consider the class A pooling contingency (D-004), with target identity as an explicit feature |

Record the outcome in `docs/RESEARCH_LOG.md` **before** proceeding. Do not
silently change the research question to fit the data that turns up.

---

## 4. What to return for review

```
reports/preflight.json
reports/target_candidates.csv
reports/activity_schema_IC50.json
config/targets_confirmed.json
data/raw/**                      (JSON + .provenance.json sidecars)
<stdout of scripts/test_pennylane_parity.py>
<output of python -c "import pennylane,sys; print(pennylane.version(), sys.version)">
```

A `git diff`/archive of the whole repository after the run is ideal. Nothing
was committed here, so a plain folder copy works too.

## 5. Things not to do

- Do not invent a target ID, a record count or an activity value if a step
  fails. Report the failure.
- Do not pool IC50 with Ki, or KPC-2 with other beta-lactamases, to raise the
  sample size (D-004, D-006).
- Do not drop compounds whose repeated measurements disagree by >1 log unit —
  they are flagged for inspection with their assay and document IDs (D-009).
- Do not strip stereochemistry (D-008).
- Do not begin feature extraction or training before the D-005 decision is
  recorded.
- Do not report the parity test as passing unless it printed `checks passed`
  and exited 0.
