> **Provenance.** Extract of the D-023 verification section (entry D-041) from the main
> project's `docs/SCIENTIFIC_DECISIONS.md`, as written in D-023E. The full decisions log stays
> in the main project; this is a read-only copy for the archive. No status was changed here.

# D-023 verification additions (2026-12-02)

D-001 to D-040 are PRESERVED AS WRITTEN. This section records the D-023
verification work (sub-steps D-023A to D-023D). No training, no retrieval, no
feature extraction, no generation took place, and no other gate was evaluated.

---

## D-041 — D-023 numerical parity: technically verified, formally still OPEN
**Status: OPEN** (formal) — **technical test classification: PASS WITH CAVEATS**

The two labels are deliberately separate. The technical result comes from
real executions. The formal status stays OPEN because the evidence is not yet
in a location that meets this file's standard for CONFIRMED (an artifact on
disk in this repository, D-035): every log, diff and report below lives in
the session scratchpad, outside the project tree.

**Environment** (isolated pip venv, not conda; versions from
`scratchpad/kpc2_py311_freeze.txt` and `scratchpad/testlogs/env_verify_py311.log`):
Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1, PennyLane 0.45.1,
PennyLane-Lightning 0.45.0. Torch and RDKit not installed. The parity test
needs neither, nor ChEMBL or network access to www.ebi.ac.uk.

### What was done

- **D-023A — harness defect found.** The first run of the original
  `scripts/test_pennylane_parity.py` exited **1**, not 0 and not 77: one
  measurement-vector check passed (max err 1.11e-16), then `IndexError` at
  the Jacobian indexing. Cause, established by controlled experiments: the
  weights `w` were a plain NumPy array with no `requires_grad`, so PennyLane's
  autograd layer found no trainable argument and returned an empty `(0,)`
  Jacobian; and the plain `np.array(...)` wrapper around the QNode output
  breaks autograd tracing even when `w` is trainable, giving a correctly
  shaped but **silently all-zero** Jacobian. Same behaviour on
  `lightning.qubit` and `default.qubit`. A defect of the test harness, not
  evidence about the circuit.
- **D-023B — minimal correction in a separate copy.** A trainable
  `pennylane.numpy` copy of the same weights and `pnp.stack` over the QNode
  output. Guards added: Jacobian shape `(n, L, n, 3)`, finiteness, non-zero,
  full-array match against the reference over every weight slot, and a
  per-(layer, qubit, parameter) zero pattern that must equal D-017's
  prediction `{(L−1, q, 2)}` in both implementations. Full matrix of 6
  architectures × 4 `(n, L)` settings = 24 configurations, 208 checks:
  **208/208, exit 0**, twice, on `lightning.qubit`.
- **D-023C — correction transferred to the canonical test** in the session
  working copy `run_copy/scripts/test_pennylane_parity.py` (+58/−1 lines;
  the single removed line is the defective Jacobian expression). Circuits,
  inputs, RNG seed and draw order, reference mathematics and `TOL = 1e-10`
  unchanged. `lightning.qubit`: **208/208, exit 0** in three runs. A negative
  control re-inserting each D-023A defect into a scratch copy made the test
  fail (24/208 and 72/208, exit 1), with every Jacobian-dependent check
  reported FAIL / NOT EVALUABLE and none silently skipped.
- **D-023D — independent device.** A copy of the canonical test differing
  only in device selection (`device_name="default.qubit"`) ran the same 24
  configurations twice: **208/208, exit 0** both times.

### Results

- Each device agrees with **its own** NumPy reference to at most
  **1.33e-15** (readout gradient), against a tolerance of **1e-10**.
  Measurement vectors, full Jacobians and per-parameter gradients: at most
  7.77e-16 on both devices.
- D-017 zero pattern: 24/24 on both devices, with identical zero-group sets.
  `rz_ry` dropped final ω: `max|grad| = 0` in 8/8 on both devices. Every
  trainable parameter has non-zero gradient: minimum 6.796e-04 on both.
- Check names and PASS/FAIL verdicts identical across devices. The two
  devices are not bitwise identical to each other (ULP-level differences in
  74 of 208 detail lines); bitwise agreement between devices was not
  required.

### Reproducibility note

`default.qubit` reproduced bitwise across runs with no setting. Under its
default multithreading, `lightning.qubit` varies at ULP level (~1e-16)
between runs and between calls, because of OpenMP reduction order; verdicts
are unaffected. **With `OMP_NUM_THREADS=1`, `lightning.qubit` is bitwise
reproducible** (two canonical runs byte-identical). Record and use that
setting whenever bitwise reproduction is needed.

### Effect on earlier entries (which are not edited)

- **D-023**: its precondition — "until `scripts/test_pennylane_parity.py`
  reports PASS" — is met technically in `run_copy`, but only after correcting
  that script. As written, the test in the archive and in the user's local
  project still contains the defective expression and **exits 1** whenever
  PennyLane is installed. D-023's rule against claiming cross-validation
  therefore still governs repository documents until formal closure.
- **D-030**: "numerical parity still not" is superseded technically: the
  numerics now agree, on two devices. D-030's own gate-sequence finding is
  unchanged.
- **D-040**: the description "Not installed; test exits 77" no longer
  describes this environment. The D-023 gate remains OPEN, for the reason
  stated above, not for a missing dependency. D-040's D-005 line is
  unaffected.

### Open caveats

1. One random `(x, w, ro)` point per configuration (24 points in all). This
   is parity at the sampled points, not a proof of general equivalence.
2. Both devices were compared using the same `parameter-shift`
   differentiation rule. The rule itself is checked against finite
   differences separately, in `scripts/test_numpy_sim.py`.
3. The test environment is an isolated pip venv, not conda. **The full
   project environment of `environment.yml` has not been built or verified
   through conda; no such claim is made.**
4. The results hold for the tested version set: Python 3.11.18,
   NumPy 2.4.6, SciPy 1.17.1, PennyLane 0.45.1, PennyLane-Lightning 0.45.0.
   PennyLane 0.45.1 is far above `environment.yml`'s `>=0.35` lower bound.
5. The corrected test exists only in the session working copy `run_copy`. It
   has not been transferred to the user's local project or the archive.
6. The evidence does not yet meet the repository artifact standard: it is in
   the session scratchpad, not in the project tree.
7. Other project documents still carry the old BLOCKED / exit-77 wording:
   `README.md`, `docs/PROJECT_PLAN.md`, `docs/LOCAL_EXECUTION_GUIDE.md`, and
   the docstring of `src/quantum/pennylane_circuit.py` ("never executed").
   They were deliberately not changed in this step.

### Evidence (session scratchpad)

| Step | Location |
|---|---|
| D-023A | `diag/d023a.py`, `diag/d023a2.py`, `testlogs/d023a_diag_*.log`, `testlogs/pl_parity_py311.{log,exitcode}`, `testlogs/env_verify_py311.log` |
| D-023B | `d023b/` — `D023B_REPORT.md`, corrected copy, `D023B_changes.diff`, `run{1,2}.log`, `results_run{1,2}.json`, `supp_omp1_run{1,2}.*`, `determinism_diag.log` |
| D-023C | `d023c/` — `D023C_REPORT.md`, `D023C_canonical_changes.diff`, `canonical_default.log`, `canonical_omp1_run{1,2}.log`, `negative_control/` |
| D-023D | `d023d/` — `D023D_REPORT.md`, `D023D_vs_canonical.diff`, `default_qubit_run{1,2}.log`, `comparison_summary.txt` |
| environment | `kpc2_py311_freeze.txt` |

### To move to CONFIRMED (a separate task)

Copy the evidence into the project tree, transfer the corrected test to the
user's local project, re-run there and record the result. Until then: OPEN.
