# Local execution guide (Windows PowerShell primary)

Everything that could run without network access or heavy dependencies has
been run.

- **PennyLane numerical parity** (D-023) is **CONFIRMED within a narrow
  scope** (D-042): statevector simulators, parameter-shift gradients, the
  recorded configurations. It is not a hardware, model-performance or
  quantum-advantage result. §3 remains as an optional re-check.
- One gate remains, and it is **OPEN**: **ChEMBL data feasibility** (D-005,
  §4) — needs network access to `www.ebi.ac.uk` and `rdkit`. Phase 1 / D-005
  is the next project gate.

Expected time: ~15 minutes plus downloads.

> **Previous version superseded.** The Phase 9A guide is kept unchanged for
> the record at `reports/phase9a/LOCAL_EXECUTION_GUIDE.phase9a_superseded.md`.
> Its setup instructions are obsolete: follow §0.1 of this guide, which is
> authoritative for getting and updating the repository. That guide also used
> `PYTHONHASHSEED=0` together with `python -I`, which silently does nothing
> (§0.3).

---

## 0. Before you start

### 0.1 Getting the project onto your machine (Git)

The project is a Git repository with a public GitHub remote:

- **Remote:** `https://github.com/mrthnkzlrmk865-cmd/kpc2-hybrid-qml`
- **Branch:** `main`
- **Commit when this section was written:** `825ba869e4afba05cb23d0b9d1d21d923dc46dd9`.
  Later commits may exist. Record the commit you actually run on (`git rev-parse HEAD`).

Use **one** of the two routes below.

#### A. New local setup: clone

Use this when you have no copy of the project yet.

```powershell
New-Item -ItemType Directory -Force -Path "$HOME\projects" | Out-Null
Set-Location "$HOME\projects"
git clone https://github.com/mrthnkzlrmk865-cmd/kpc2-hybrid-qml.git
Set-Location kpc2-hybrid-qml
git branch --show-current     # expect: main
git rev-parse HEAD            # record this commit
git status --short            # expect: no output (clean)
```

#### B. Existing clone: fast-forward update

Use this when you already have a clone. It only moves `main` forward to the
remote; it never creates a merge commit, rebases or discards anything. Run it from the root of
the clone.

```powershell
git remote get-url origin     # expect: https://github.com/mrthnkzlrmk865-cmd/kpc2-hybrid-qml(.git)
git branch --show-current     # expect: main
git status --short            # must print nothing
git fetch origin main
git merge --ff-only FETCH_HEAD
git rev-parse HEAD            # record this commit
```

**Stop instead of forcing it** if:

- the remote URL or branch is not the one shown above;
- `git status --short` prints anything. You have local changes. Do not stash,
  reset or discard them to make the update work; decide what they are first;
- `git merge --ff-only` refuses. Your local `main` has diverged from the remote.
  Do not rebase, reset or force anything; report the state instead.

**Line endings on Windows.** Git may check text files out with CRLF line
endings, so a file's SHA-256 on Windows can differ from the value recorded on
Linux even though the content is identical. Compare Git object IDs instead, for
example `git rev-parse HEAD:scripts/test_pennylane_parity.py` (D-042).

### 0.2 Python version

Use **Python 3.11** (D-002). Not 3.13 — RDKit / PyTorch / PennyLane wheels are
most consistent on 3.11.

### 0.3 `PYTHONHASHSEED` and `python -I` — read this before copying any command

The scripts are run with `-I` (isolated mode) so they cannot pick up stray
packages from your user site directory. **`-I` implies `-E`, which makes Python
ignore every `PYTHON*` environment variable, including `PYTHONHASHSEED`.**

```powershell
# This does NOT pin the hash seed. -I discards the variable.
$env:PYTHONHASHSEED=0; python -I -c "print(hash('abc'))"   # different each run

# Without -I the variable is honoured.
$env:PYTHONHASHSEED=0; python -c "print(hash('abc'))"      # stable
```

You do **not** need `PYTHONHASHSEED` for anything in this guide. It matters
only if you ever re-run the legacy `scripts/08b_full_readout_diagnostics.py`,
which derives seeds from salted `hash()` (D-024). Even then:

> Pinning `PYTHONHASHSEED=0` on a **non-isolated** invocation gives a
> **deterministic new run**. It does **not** recover the historical Phase 8B
> numbers, which were produced under an unknown random salt and are
> unrecoverable.

```powershell
# Only if you deliberately want a fresh deterministic legacy run:
$env:PYTHONHASHSEED=0; python scripts\08b_full_readout_diagnostics.py
Remove-Item Env:\PYTHONHASHSEED
```

---

## 1. Build the environment

RDKit is not reliably pip-installable on Windows. Use conda (Miniforge
recommended).

```powershell
conda env create -f environment.yml
conda activate kpc2-qml
python --version                      # expect 3.11.x
python scripts\00_preflight.py
```

**Expected:** every required dependency `OK`, and both network checks `OK`.
If `rdkit` fails you are not on conda-forge — do not fall back to pip.

Pin the environment once it builds (the current `environment.yml` uses bounds,
which are a starting point, not a record):

```powershell
conda env export --no-builds > environment.lock.yml
```

If `conda env create` fails on your proxy, try:

```powershell
conda config --set ssl_verify true
conda clean --index-cache
conda env create -f environment.yml
```

---

## 2. Dependency-free test suites (run these first — they need no network)

```powershell
python -I scripts\test_numpy_sim.py            # expect 10/10
python -I scripts\test_filters.py              # expect 83/83
python -I scripts\test_reference_circuit.py    # expect 28/28
python -I scripts\14_pennylane_source_parity.py  # expect 6/6
```

All four must pass before anything else is trusted.

---

## 3. PennyLane numerical parity re-check (D-023, CONFIRMED by D-042)

```powershell
python -I scripts\test_pennylane_parity.py
echo "exit code: $LASTEXITCODE"
```

D-023 is already CONFIRMED within the narrow scope of D-042; running this again
only re-checks parity on your configuration. It needs `pennylane` (with
`pennylane-lightning`), not `torch`.

- **exit 0** and `208/208 checks passed` → **PASS** on this configuration.
- **exit 1** → **FAIL**: at least one check failed. Report it; do not treat
  it as a pass.
- **exit 77** → **BLOCKED**: PennyLane is not installed. Do not report this as
  a pass.

With `OMP_NUM_THREADS=1` the output was byte-identical across repeated runs;
at default threading the last digits of the reported errors can differ.
Recorded runs and caveats: D-042 in `docs/SCIENTIFIC_DECISIONS.md` and
`reports/phase9b_d023/reproduction/REPRODUCTION.md`.

At tolerance **1e-10**, across all six architectures and four (n, depth)
settings, it compares: full measurement vectors; per-parameter gradients
(parameter-shift vs `qml.jacobian`); full-readout gradients; and that dropped
final-`ω` parameters are inert in PennyLane too.

Record the exact versions:

```powershell
python -c "import pennylane, numpy, sys; print('pennylane', pennylane.version()); print('numpy', numpy.__version__); print('python', sys.version)"
```

To capture the whole run to a file for review:

```powershell
python -I scripts\test_pennylane_parity.py *>&1 | Tee-Object -FilePath reports\parity_run.txt
```

---

## 4. Gate 2 — ChEMBL data feasibility (closes D-005)

### 4.1 Discover candidate targets

```powershell
python scripts\01_discover_targets.py
```

**Outputs:** `data\raw\target_discovery\*.json` (+ `.provenance.json`
sidecars), `reports\target_candidates.csv`,
`config\targets_confirmed.template.json`.

### 4.2 Verify the targets BY HAND — not automatable

```powershell
Import-Csv reports\target_candidates.csv |
  Where-Object { $_.target_type -eq 'SINGLE PROTEIN' } |
  Select-Object target_chembl_id, pref_name, organism, component_accessions |
  Format-Table -AutoSize
```

For KPC-2 and NDM-1 confirm: `target_type` is `SINGLE PROTEIN`, the organism is
correct, and the UniProt accession in `component_accessions` is the intended
protein — **check it on uniprot.org**. A name containing "KPC" is not evidence.

```powershell
Copy-Item config\targets_confirmed.template.json config\targets_confirmed.json
notepad config\targets_confirmed.json
# fill in: target_chembl_id, uniprot_accession, verified_by, verified_date
```

`scripts\02_fetch_activities.py` refuses to run until this file exists with a
non-empty primary target ID. That refusal is intentional.

### 4.3 Inspect the live schema before filtering

```powershell
python scripts\02_fetch_activities.py --endpoint IC50 --probe-only
Get-Content reports\activity_schema_IC50.json | ConvertFrom-Json |
  Select-Object -ExpandProperty roadmap_field_check
```

Filter only on a field reported `true`. Do not filter on an assumed field
(D-007).

### 4.4 Retrieve IC50 and Ki separately

```powershell
python scripts\02_fetch_activities.py --endpoint IC50
python scripts\02_fetch_activities.py --endpoint Ki
python scripts\02_fetch_activities.py --endpoint IC50 --target transfer_eval   # NDM-1
```

They go to separate files and must never be pooled (D-006). NDM-1 stays
external to KPC-2 training (D-003).

Each retrieval writes an immutable timestamped JSON plus a `.provenance.json`
recording URLs, UTC timestamps, HTTP statuses, record counts and — critically —
the **ChEMBL release**.

### 4.5 Report counts, then apply D-005

Report the **full filter audit table**, not just the final number: records
before, removed, % removed, remaining, and reason for every step — including
any step logged `SKIPPED`, which means a proposed filter could not be applied.

| unique usable KPC-2 compounds | action |
|---|---|
| ≥ 300 | proceed with single-target KPC-2 |
| 150–299 | proceed with reduced capacity; state the limitation prominently |
| < 150 | single-target modelling is not defensible; consider the D-004 contingency — class A pooling (TEM-1, SHV-1, CTX-M-15, KPC-2 with target identity as an explicit feature) **only on the conditions set out in D-004** in `docs\SCIENTIFIC_DECISIONS.md`, or reframe the project around the Phase 8 diagnostics. Class A pooling is a contingency, not an automatic step. |

Record the outcome in `docs\RESEARCH_LOG.md` **before** proceeding.

> **Note for the 150–300 range:** Phase 9A.1 §5 showed the currently specified
> encoder (`d→256→64→6`, ~592,619 parameters) is ~3,951 parameters per compound
> at n=150. If you land in this range, the encoder must be reconsidered before
> training — options B, C and D are costed in
> `reports\phase9a\phase9a_readiness_audit.md`.

---

## 5. Collect artifacts for review

```powershell
$stamp = Get-Date -Format "yyyyMMdd-HHmmss"
$dest  = "handoff-$stamp"
New-Item -ItemType Directory -Path $dest | Out-Null

foreach ($p in @("reports","config","data\raw","docs")) {
  if (Test-Path $p) {
    New-Item -ItemType Directory -Force -Path (Join-Path $dest $p) | Out-Null
    Copy-Item -Recurse -Force "$p\*" (Join-Path $dest $p)
  }
}

python -c "import pennylane,numpy,sys; print('pennylane',pennylane.version()); print('numpy',numpy.__version__); print('python',sys.version)" `
  *>&1 | Out-File (Join-Path $dest "versions.txt")

Compress-Archive -Path $dest -DestinationPath "$dest.zip" -Force
Write-Host "created $dest.zip"
```

Send back `handoff-<stamp>.zip`. It should contain:

```
reports\preflight.json
reports\parity_run.txt
reports\target_candidates.csv
reports\activity_schema_IC50.json
config\targets_confirmed.json
data\raw\**                     (JSON + .provenance.json sidecars)
versions.txt
```

---

## 6. Things not to do

- Do not report the parity test as passing unless it printed `checks passed`
  **and** exited 0. Exit 77 means BLOCKED.
- Do not invent a target ID, record count or activity value if a step fails.
  Report the failure.
- Do not pool IC50 with Ki, or KPC-2 with other beta-lactamases, to raise the
  sample size (D-004, D-006).
- Do not drop compounds whose repeated measurements disagree by >1 log unit —
  they are flagged with their assay and document IDs for inspection (D-009).
- Do not strip stereochemistry (D-008).
- Do not begin feature extraction or training before the D-005 decision is
  recorded.
- Do not expect `PYTHONHASHSEED` to do anything under `python -I` (§0.3).

---

## Appendix — macOS / Linux equivalents

```bash
cd kpc2-hybrid-qml
conda env create -f environment.yml && conda activate kpc2-qml
python scripts/00_preflight.py

python -I scripts/test_numpy_sim.py
python -I scripts/test_filters.py
python -I scripts/test_reference_circuit.py
python -I scripts/14_pennylane_source_parity.py
python -I scripts/test_pennylane_parity.py; echo "exit: $?"

python scripts/01_discover_targets.py
# verify by hand, create config/targets_confirmed.json
python scripts/02_fetch_activities.py --endpoint IC50 --probe-only
python scripts/02_fetch_activities.py --endpoint IC50
python scripts/02_fetch_activities.py --endpoint Ki

tar czf handoff-$(date +%Y%m%d-%H%M%S).tar.gz reports config data/raw docs
```
