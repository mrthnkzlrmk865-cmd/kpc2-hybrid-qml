# Phase 9B — D-023 evidence integration notes

This directory brings the D-023 PennyLane-parity verification evidence into the
project tree. **It records evidence only and makes no decision.**

D-023 stays formally **OPEN** (technical classification PASS WITH CAVEATS,
D-041) and D-005 stays **OPEN**. No test or script was run during the
integration. The in-repository re-run of the canonical test is a separate,
later step (`runs/`, not yet present).

## 1. Sources

| Source | Identity |
|---|---|
| D-023 archive repository | `https://github.com/mrthnkzlrmk865-cmd/kpc2-hybrid-qml-d023-verification`, branch `main`, commit `5069aeb6daf73bf4851e6dee8ce8a2c078c4addb`, clean working tree at copy time |
| Original session scratchpad | the three unmodified D-023B/C/D reports only (see §3) |
| Main project at integration time | `main` at commit `8d4697a1d3da45cb75efff4f0c426f215367d36b`, clean working tree before the copy |

Only files tracked in the archive commit were copied.

## 2. Layout and mapping

| Destination (under `reports/phase9b_d023/`) | Source | Files |
|---|---|---|
| `evidence/d023a/` | archive `evidence/d023a/` | 7 |
| `evidence/d023b/` | archive `evidence/d023b/` | 16 |
| `evidence/d023c/` (incl. `negative_control/`) | archive `evidence/d023c/` | 11 |
| `evidence/d023d/` | archive `evidence/d023d/` | 7 |
| `evidence/environment/` | archive `evidence/environment/` | 2 |
| `reports/presentation/` | archive `reports/*.md` | 5 |
| `reports/original/` | session scratchpad `d023b/`, `d023c/`, `d023d/` | 3 |
| `reproduction/` | archive `reproduction/` | 2 |
| `ARCHIVE_README_SNAPSHOT.md` | archive `README.md` (verbatim, renamed) | 1 |
| `ARCHIVE_NOTICE.md` | archive `NOTICE.md` (verbatim, renamed) | 1 |
| **Copied total** | | **55** |
| `INTEGRATION_NOTES.md` | written for this integration (this file) | 1 |
| `MANIFEST_SHA256.txt` | written for this integration | 1 |

All 55 copied files are byte-identical to their sources. This was checked with
`cmp` and SHA-256 after copying. The per-file hashes are in
`MANIFEST_SHA256.txt`.

## 3. Original reports and presentation reports

`reports/original/` holds the three D-023B/C/D reports exactly as they were
written during the verification session:

| File | Size | SHA-256 |
|---|---|---|
| `D023B_REPORT.md` | 14504 | `1f7cc48fa6ff880859f784d8be0c726d7bdad6079e8a855fe51dc71c1c4308ec` |
| `D023C_REPORT.md` | 12027 | `266947be9d8529d01b150f3e59ec666614d6ba33b4f5ce78f7496edcd24e0aef` |
| `D023D_REPORT.md` | 9747 | `1cef14c1d5eb81d172d2ad35c5d5b9e03eeec7fb724cf0e89c14f3148a14bf46` |

`reports/presentation/` holds the archive's versions:
- **`D023B_REPORT.md`, `D023C_REPORT.md`, `D023D_REPORT.md`**: the same reports
  with a provenance header added and absolute session paths replaced by `<venv>`
  and `<main-project>` placeholders. They are **not** byte-identical to the
  originals. Where the two disagree, the originals are the primary record.
- **`D023E_DECISION.md`**: an extract of D-041.
- **`RESEARCH_LOG_SESSION_5.md`**: an extract of Session 5.

The authoritative text for D-041 and Session 5 remains `docs/SCIENTIFIC_DECISIONS.md`
and `docs/RESEARCH_LOG.md`. Those files were not changed here.

## 4. Provenance verification

- Every raw evidence file in the archive had already been checked byte-for-byte
  against the original session files: 43 of 43 identical.
- After copying, every integrated file was checked against the source it was
  copied from: 55 of 55 identical.
- Three files carry archive names that differ from the names used in D-041's
  evidence table. Their content is identical:
  - `testlogs/pl_parity_py311.{log,exitcode}` → `evidence/d023a/original_test_first_run.{log,exitcode}`
  - `kpc2_py311_freeze.txt` → `evidence/environment/requirements-freeze.txt`
  - `diag/d023b_determinism.py` → `evidence/d023b/d023b_determinism.py`

## 5. Artifacts that do not exist, and were not created

- **No NPZ files.** The D-023 verification never produced any.
- **No negative-control exit-code files.** None were written at the time. The
  negative controls' exit status (1) is recorded only in the D023C report and
  in D-041. Their logs record the check counts: 24/208 for nc1 and 72/208 for
  nc2.
- **No JSON results for D-023C or D-023D.** Only D-023B wrote JSON. For C and
  D, the run logs and exit-code files are the primary record.

## 6. Inaccurate statement in `ARCHIVE_README_SNAPSHOT.md` §9

The snapshot is kept verbatim. Its §9 says the presentation reports have
"originals preserved under evidence/". **This is incorrect.**

- The archive never contained the original reports.
- In this integration, the originals are in `reports/original/` (see §3),
  copied from the session scratchpad.
- The archive's `NOTICE.md` is accurate on this point: it says only that the
  originals in the session are unmodified.

## 7. Absolute paths that were kept

The following files contain absolute paths from the verification session
(`/tmp/claude-0/...`):
- `evidence/d023a/d023a_diag_lightning.log`
- `evidence/d023a/original_test_first_run.log`
- `evidence/d023b/D023B_changes.diff`
- `evidence/d023c/D023C_canonical_changes.diff`
- `evidence/d023c/negative_control/nc1_empty_jacobian.{log,py}`
- `evidence/d023c/negative_control/nc2_silent_zero.{log,py}`
- `evidence/d023d/D023D_vs_canonical.diff`
- `evidence/d023d/test_pennylane_parity_D023D_default_qubit.py`
- `evidence/environment/env_verify_py311.log`
- `reports/original/D023{B,C,D}_REPORT.md`

These paths were **not rewritten**. Rewriting them would change historical
evidence and break its byte-level match with the sources.

A consequence: the evidence scripts, including the D-023D device-only copy,
point `sys.path` at the old session directory. They are not runnable from
here as-is.

## 8. Intentionally excluded files

| Archive path | Reason |
|---|---|
| `src/__init__.py`, `src/quantum/__init__.py`, `src/quantum/numpy_sim.py`, `src/quantum/pennylane_circuit.py`, `src/quantum/reference_circuit.py` | Byte-identical to the project's canonical `src/` files, which remain authoritative |
| `tests/test_pennylane_parity.py` | Byte-identical (SHA-256 `09f2436f…2dad`) to the canonical `scripts/test_pennylane_parity.py`, which remains authoritative |

That is 6 files excluded. The full account of the 58 archive files is:
- 52 copied directly: 43 evidence, 5 reports, 2 reproduction, plus `README.md`
  and `NOTICE.md` renamed;
- 6 excluded.

The 3 original reports come from the scratchpad, not the archive, giving
55 copied files in total.

## 9. Count discrepancies found during integration

- The Stage 1 mapping proposed **42** evidence files. The actual count is
  **43**: d023a 7, d023b 16, d023c 11, d023d 7, environment 2.
- The Stage 1 report also said "47 raw evidence files SAME". That figure was a
  miscount. The correct number is 43, and all 43 were identical to the session
  sources.
- The integration copied every tracked evidence file. No file was skipped.

## 10. Duplicate files that were kept

Files with matching SHA-256 values were **not** deduplicated. Identical run
pairs are themselves evidence of bitwise reproducibility.
- `evidence/d023b/supp_omp1_run1.{json,log}` = `supp_omp1_run2.{json,log}`
- `evidence/d023c/canonical_omp1_run1.log` = `canonical_omp1_run2.log`
- `evidence/environment/requirements-freeze.txt` = `reproduction/requirements-freeze.txt`
- Some exit-code files share content, for example `d023b/run1.exitcode` =
  `d023d/default_qubit_run1.exitcode`, both reading `run1 exit=0`.

## 11. Manifest convention

`MANIFEST_SHA256.txt` lists every file in this directory: relative path, byte
size and SHA-256. That covers the 55 copied files and this
`INTEGRATION_NOTES.md`.

The manifest does **not** list itself, because a file cannot contain its own
hash. Its hash is recorded outside it, in the Stage 2 integration report.
