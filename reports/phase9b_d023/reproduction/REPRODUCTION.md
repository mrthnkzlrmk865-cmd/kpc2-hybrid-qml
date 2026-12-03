# Reproduction

## Scope

This reproduces the **D-023 PennyLane numerical-parity check** only. It does
not retrieve data, train a model, or run any other part of the parent project.

## The test is not standalone

`tests/test_pennylane_parity.py` imports `from src.quantum...`. It needs the
circuit modules in `src/quantum/` (copied from the parent project) and the
pinned packages below. The repository mirrors the parent project's layout
(`tests/` beside `src/`) so the test's `sys.path` insertion of the repository
root resolves `src.quantum` correctly. Run it **from the repository root**.

## Environment

Create an isolated environment with Python **3.11** and install the pinned
set (binary wheels):

```bash
python3.11 -m venv .venv
. .venv/bin/activate
pip install -r reproduction/requirements-freeze.txt
```

The exact versions used: Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1,
PennyLane 0.45.1, PennyLane-Lightning 0.45.0. This is a **pip venv, not
conda**; the parent project's conda `environment.yml` was not used here.

PyTorch and RDKit are **not** required for this test and are not installed.

## Run (lightning.qubit — the device auto-selected when Lightning is present)

```bash
# from the repository root
python -I -B tests/test_pennylane_parity.py
echo "exit: $?"
```

Expected: `208/208 checks passed` and exit `0`.

For bitwise-reproducible output on `lightning.qubit`:

```bash
OMP_NUM_THREADS=1 python -I -B tests/test_pennylane_parity.py
```

## Run on default.qubit (independent device)

The canonical test auto-selects `lightning.qubit` in this environment. The
D-023D copy in `evidence/d023d/test_pennylane_parity_D023D_default_qubit.py`
differs **only** in forcing `device_name="default.qubit"`; it also hardcodes
the original session's project path in its `sys.path` line, so to run it here
edit that one line to point at this repository root. `default.qubit` is
bitwise reproducible with no `OMP_NUM_THREADS` setting.

## File manifest and provenance

Origin of every file and which D-023 sub-step it belongs to:

| Path | D-023 step | Source | Kind |
|---|---|---|---|
| `tests/test_pennylane_parity.py` | C | parent project canonical test (corrected) | code |
| `src/quantum/*.py` | — | parent project modules the test imports | code (copies) |
| `evidence/d023a/d023a*.py` | A | diagnosis scripts | script |
| `evidence/d023a/d023a_diag_*.log` | A | diagnosis output (lightning / default.qubit) | log |
| `evidence/d023a/original_test_first_run.{log,exitcode}` | A | first run of the unmodified test (exit 1) | log |
| `evidence/d023b/test_pennylane_parity_D023B_corrected.py` | B | corrected copy | code |
| `evidence/d023b/test_pennylane_parity_original_copy.py` | B | byte copy of the original test | code |
| `evidence/d023b/D023B_changes.diff` | B | original → corrected diff | diff |
| `evidence/d023b/run{1,2}.{log,exitcode}`, `results_run{1,2}.json` | B | primary runs | log/data |
| `evidence/d023b/supp_omp1_run{1,2}.*`, `determinism_diag.log`, `d023b_determinism.py`, `summary_table.txt` | B | OMP=1 runs, determinism diagnosis, summary | log/data/script |
| `evidence/d023c/D023C_canonical_changes.diff` | C | canonical-test change | diff |
| `evidence/d023c/canonical_default.log`, `canonical_omp1_run{1,2}.log` (+ exitcodes) | C | three canonical runs | log |
| `evidence/d023c/negative_control/nc1_*,nc2_*` | C | defect re-insertion controls | code/log |
| `evidence/d023d/test_pennylane_parity_D023D_default_qubit.py` | D | device-only copy | code |
| `evidence/d023d/D023D_vs_canonical.diff` | D | device-only diff | diff |
| `evidence/d023d/default_qubit_run{1,2}.log` (+ exitcodes), `comparison_summary.txt` | D | default.qubit runs, cross-device comparison | log/data |
| `evidence/environment/env_verify_py311.log` | — | version/import verification | log |
| `evidence/environment/requirements-freeze.txt`, `reproduction/requirements-freeze.txt` | — | pinned package set | data |
| `reports/D023B_REPORT.md`, `D023C_REPORT.md`, `D023D_REPORT.md` | B/C/D | session reports (presentation copies) | report |
| `reports/D023E_DECISION.md` | E | D-041 decision extract | report |
| `reports/RESEARCH_LOG_SESSION_5.md` | E | Session 5 research-log entry | report |
