# D-042 caveat 2 — training-differentiation evidence

This directory records one run of the committed regression test
`scripts/test_pennylane_training_diff.py`. **It records evidence only and makes
no decision.** D-042 and the other decision records have not been changed.

Data-independent engineering validation: all inputs and weights are abstract
numbers from seeded NumPy generators. No biological data, molecular structure,
target or activity value was used, and no network access was made.

## 1. Purpose and scope

D-042 confirmed numerical parity between the NumPy `ReferenceCircuit` and the
PennyLane implementation with the **parameter-shift** rule only. Its caveat 2
notes that the two methods recommended for training were untested against the
reference. This test checks exactly those two device/method pairs:

| Device | Differentiation method |
|---|---|
| `default.qubit` | `backprop` |
| `lightning.qubit` | `adjoint` |

Both are passed explicitly to `build_qnode()`; no other method or device is
substituted.

## 2. Test identity

| Item | Value |
|---|---|
| Script | `scripts/test_pennylane_training_diff.py` |
| SHA-256 | `bef0483090a0136a28a59f4ef55dc7a128d7304cfd1cbf9ecfda3931c37a1820` |
| Lines | 327 |
| Committed in | `478b21336a34fd32861b42e4cf5faf13a7985d09` (branch `main`) |
| Working copy at run time | identical to the committed file; working tree clean |

## 3. Coverage

- **Configurations:** the parity test's matrix: all 6 architectures
  (`ARCHITECTURES`, A–F) × 4 (n, L) settings (4,1), (4,2), (5,3), (6,2)
  = 24 configurations.
- **Points:** one abstract input per configuration (uniform on [−π/2, π/2])
  and two weight points: small-angle `0.01·N(0,1)` and moderate
  `0.3·N(0,1)`. That gives 48 evaluation points.
- **Evaluations:** 48 points × 2 device/method pairs = **96**.
- **Checks: 720** in total:
  - 7 per evaluation (method and tracker; outputs; Jacobian shape and
    finiteness; full-slot Jacobian; trainable-column ordering; non-degenerate
    trainable derivatives; final-layer ω), giving 672;
  - 1 backprop-versus-adjoint agreement check per point, giving 48.
- **Frozen tolerances:** output 1e-10, Jacobian 1e-10, non-degeneracy 1e-12.

**Final-layer ω handling.** For E/F the unused final ω slots must have a
derivative of exactly 0.0 in both implementations. For A–D the final ω is
counted as trainable by `trainable_indices()` but is exactly unobservable
(D-017), so it is checked to be zero within 1e-10 in both implementations and
is excluded from the non-degeneracy check.

## 4. Results of this run (read from `test_stdout.log`)

| | backprop / default.qubit | adjoint / lightning.qubit |
|---|---|---|
| Evaluations with every check passing | 48/48 | 48/48 |
| Largest output error | 1.221e-15 (E_corr_default_2p n=4 L=2 moderate) | 9.992e-16 (D_corr_range1_3p n=4 L=2 moderate) |
| Largest Jacobian error | 1.443e-15 (D_corr_range1_3p n=6 L=2 small) | 1.443e-15 (E_corr_default_2p n=5 L=3 small) |
| Largest relative Jacobian error (supplementary, \|ref\| > 1e-12) | 8.149e-08 | 8.302e-08 |
| Smallest live trainable max\|dz/dθ\| | 5.283e-09 (E_corr_default_2p n=6 L=2 small, parameter (1, 2, 0)) | 5.283e-09 (same) |
| E/F unused final ω, max \|d\| | 0.0 | 0.0 |
| A–D D-017 final ω, max \|d\| | 2.776e-16 | 2.776e-16 |
| Tracker totals per Jacobian call (min, max) | batches (1,1), executions (1,1), simulations (1,1) | derivatives (2,2), execute_and_derivative_batches (2,2), executions (2,2) |

- **Summary line:** `720/720 checks passed`; `failures: 0`.
- **Exit code:** 0 (`test_exit_code.txt`). **stderr:** empty (0 bytes).
- **Runtime reported by the test:** 5.19 s.

**Notes on reading the results**
- The approximately 8e-8 maximum relative errors are consistent with division
  by small reference entries. The captured stdout does not identify the exact
  entry responsible for the maximum, so this explanation is an interpretation
  rather than a directly localized observation. They are supplementary and are
  not an acceptance criterion.
- The smallest live derivative, 5.3e-9, is at a small-angle point. It passes
  the 1e-12 threshold with a margin of about 3.7 orders of magnitude.
- The E/F zeros are structural: those weights never enter either circuit. They
  confirm indexing and masking, not a numerical property.
- **Tracker:** a parameter-shift Jacobian would need 2 × n_trainable + 1
  executions (17 to 91 executions here: n_trainable ranges from 8 to 45
  across the tested configurations). Backprop used one execution per Jacobian with no
  derivative calls; adjoint used two executions and two derivative passes.
  `qnode.diff_method` matched the requested method in every evaluation;
  because that attribute reflects the request, the tracker totals are the
  evidence of which method actually ran.

## 5. Environment

From `run_metadata.json`: Python 3.11.18 (CPython), NumPy 2.4.6, PennyLane
0.45.1, PennyLane-Lightning 0.45.0, Linux x86_64 (cloud container, pip virtual
environment). The test was run once, in isolated no-bytecode mode
(`python -I -B`), from the repository root.

## 6. Limitations

This run does **not** establish any of the following:

- the Torch interface or `qml.qnn.TorchLayer`;
- differentiation with respect to the input features;
- batched inputs;
- shots, noise or execution on quantum hardware;
- the complete hybrid model (encoder, readout training, loss);
- Phase 6 training or any training behaviour;
- anything about biological data, KPC-2, inhibitors or predictive performance
  (D-005 remains OPEN);
- quantum advantage (D-015).

Further limits:
- one input point per configuration, and two weight points;
- the D-042 items not covered here remain untested: re-uploading switched off,
  depth 4, n > 6;
- results hold for the recorded versions only;
- one run, at default threading.

## 7. Files

| File | Content |
|---|---|
| `test_stdout.log` | captured standard output, unmodified |
| `test_stderr.log` | captured standard error, unmodified (empty) |
| `test_exit_code.txt` | the exit code, with no trailing newline |
| `run_metadata.json` | run provenance |
| `EVIDENCE_NOTES.md` | this file |
| `MANIFEST_SHA256.txt` | SHA-256, size and path of every file above except itself |
