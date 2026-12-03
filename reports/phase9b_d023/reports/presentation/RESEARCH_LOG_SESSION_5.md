> **Provenance.** The Session 5 entry added to the main project's `docs/RESEARCH_LOG.md` in
> D-023E. Copy for the archive; the main log is unmodified.

## 2026-12-02 — Session 5 (D-023 verification)

**Scope.** This work is **not a model-performance evaluation**. It is **not
evidence of quantum advantage**. It **does not open the molecular-data or
modelling gate**. It is **only the correction of the PennyLane parity test
harness and its verification on two devices**. **D-005 remains OPEN,
independently.** No training, no ChEMBL retrieval, no feature extraction, no
generation, no Git operation.

### Attempted
Close the environment side of D-023 in an isolated environment. Installed
into a new pip venv `<venv>`, built from the system
Python 3.11 without system site-packages: NumPy 2.4.6, SciPy 1.17.1,
PennyLane 0.45.1, PennyLane-Lightning 0.45.0 (binary wheels only; 22 packages
in the freeze record). Versions verified against
`scratchpad/kpc2_py311_freeze.txt` and `scratchpad/testlogs/env_verify_py311.log`
(Python 3.11.18). Not conda, not `environment.yml`. Torch and RDKit not
installed: the parity test imports neither.

Then, in order: run the original test; diagnose its failure (D-023A); correct
it in a separate copy (D-023B); transfer the correction to the canonical test
in the session working copy `run_copy` (D-023C); repeat on a second device
(D-023D).

### Results
Technical test results only — no predictive or model result exists.

- **Original test: exit 1.** One measurement check passed (1.11e-16), then
  `IndexError` at the Jacobian. Not exit 77 (PennyLane was installed) and not
  a pass.
- **D-023A diagnosis.** Plain-ndarray weights are not trainable to
  PennyLane's autograd layer → empty `(0,)` Jacobian. With trainable weights
  but the plain `np.array(...)` wrapper → correct shape, **all zeros**.
  Identical on `lightning.qubit` and `default.qubit`.
- **D-023B, corrected copy, `lightning.qubit`:** 24 configurations, 208
  checks, **208/208, exit 0**, two runs.
- **D-023C, canonical test in `run_copy`:** **208/208, exit 0**, three runs
  (one default threading, two with `OMP_NUM_THREADS=1`). Negative control
  with each D-023A defect re-inserted: exit 1 (24/208, 72/208); no
  Jacobian-dependent check passed or was skipped.
- **D-023D, `default.qubit`:** **208/208, exit 0**, two runs, bitwise
  identical to each other.
- Maximum error of each device against its own NumPy reference:
  **1.33e-15**; tolerance **1e-10**. D-017 zero groups, `rz_ry` dead-ω
  (exactly 0) and trainable-non-zero (min 6.796e-04) identical on both
  devices.

### Interpretation
- The D-023 blocker was environmental (no PennyLane) **and** a harness defect
  that would have surfaced on any machine with PennyLane installed. The
  defect also meant the old dead-ω check could have passed on an all-zero
  Jacobian; the new guards make that impossible.
- With the harness corrected, the NumPy reference and PennyLane agree to
  ~1e-15 on two independent statevector devices. **Technical
  classification: PASS WITH CAVEATS.**
- **Formal D-023 status: OPEN** (D-041). The evidence is in the session
  scratchpad, not in the repository, so it does not yet meet the CONFIRMED
  standard.
- Reproducibility note: `lightning.qubit` varies at ULP level under default
  multithreading; **`OMP_NUM_THREADS=1` makes it bitwise reproducible.**
  `default.qubit` is bitwise reproducible with no setting.

### Limitations
1. One random point per configuration; parity at sampled points, not a proof
   of equivalence.
2. Both devices used the same parameter-shift rule.
3. pip venv, not conda; the full `environment.yml` environment has not been
   built or verified.
4. Valid for the tested version set only (Python 3.11.18, NumPy 2.4.6,
   SciPy 1.17.1, PennyLane 0.45.1, PennyLane-Lightning 0.45.0).
5. The corrected test exists only in `run_copy`; the archive and the user's
   local project still have the defective test, which exits 1 with PennyLane
   installed.
6. Evidence not yet in the project tree.
7. `README.md`, `docs/PROJECT_PLAN.md`, `docs/LOCAL_EXECUTION_GUIDE.md` and
   the `src/quantum/pennylane_circuit.py` docstring still describe D-023 as
   BLOCKED / exit 77. Not changed in this session.

### Still open
- **D-023** — formally OPEN pending evidence transfer (D-041).
- **D-005** — ChEMBL sufficiency. OPEN, unaffected by this session; EBI is
  still unreachable from this environment.
- D-022 remains ASSUMPTION; D-037 encoder-size risk unresolved.

### Next
1. Copy the D-023A–D evidence into the project tree and transfer the
   corrected test to the user's local project (separate task, needs
   approval).
2. Update the stale BLOCKED / exit-77 wording in the other documents once
   D-023 is formally closed.
3. D-005 on a networked machine, per `docs/LOCAL_EXECUTION_GUIDE.md` §4.

---

