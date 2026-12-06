# D-042 follow-up — full-MSE gradient chain at five parameter points

This directory records two runs of
`scripts/test_pennylane_full_mse_gradient.py`. **It records evidence only and
makes no decision.**

This is a data-independent engineering validation. Every input, target and
parameter is an abstract number from a seeded NumPy generator. No biological
data, molecular structure, target or activity value was used, and no network
access was made. No optimizer step or training was run.

## 1. Purpose and scope

`scripts/test_pennylane_training_diff.py` (`reports/d042_training_diff/`)
checked the circuit Jacobian dz/dθ. This test checks the full scalar-loss
chain:

    circuit outputs z(x_i) -> linear readout v·z + b -> full-batch MSE
    -> gradient with respect to (θ, v, b)

It covers exactly two device/method pairs, each passed explicitly to
`build_qnode()`:

| Device | Differentiation method |
|---|---|
| `default.qubit` | `backprop` |
| `lightning.qubit` | `adjoint` |

The PennyLane gradient comes from `qml.grad` through the whole objective
(autograd interface, an explicit loop over samples, not native batching). It
is compared with two references built without any PennyLane value:

- **A.** The NumPy analytic chain rule: `ReferenceCircuit.forward` /
  `.jacobian`, combined with the readout and MSE by hand.
- **B.** Central finite differences of the NumPy loss, with h = 1e-6, over
  all 25 coordinates.

## 2. Test identity

| Item | Value |
|---|---|
| Script | `scripts/test_pennylane_full_mse_gradient.py` |
| SHA-256 | `bc974baa731be2e432eb5d806be6e12fdc361c11d84b6d36f076ee4da29d2654` |
| Lines | 529 |
| Committed | no; the script was untracked at run time |
| Repository state at run time | branch `main`, HEAD `e671a3cea32addd19fa61a9ecc292542f43fd7b3`, four uncommitted documentation edits, nothing staged |
| Command | `/tmp/claude-0/kpc2-venv-py311/bin/python -I -B scripts/test_pennylane_full_mse_gradient.py`, from the repository root, stdout and stderr redirected to `runN.stdout` / `runN.stderr` |

## 3. Configuration

- **Model:** architecture F (`F_corr_range1_2p`), n = 4, L = 2.
- **Batch:** one fixed synthetic batch, B = 6.
  - Inputs x ~ U(−π/2, π/2)⁴, seed 81001.
  - Targets y ~ 0.5·N(0,1), seed 81002.
  - The batch is built once and is the same for every point.
- **Parameter points:** five. W ~ 0.3·N(0,1) of shape (2, 4, 3) uses the first
  seed; v ~ 0.5·N(0,1), then b ~ 0.1·N(0,1), use the second.

  | Point | Seeds (W, readout) |
  |---|---|
  | P0 | (81003, 81004), the original single point |
  | P1 | (81013, 81014) |
  | P2 | (81023, 81024) |
  | P3 | (81033, 81034) |
  | P4 | (81043, 81044) |

- **Objective:** L = (1/B) Σᵢ (v·z(xᵢ) + b − yᵢ)².
- **Optimized coordinates:** 20 circuit parameters (in `trainable_indices()`
  order), then 4 readout weights, then 1 bias: **25 in total**.
  - The four final-layer ω slots (1, q, 2) are not applied by architecture F
    and are not trainable (D-017, D-042 caveat 7).
  - They are excluded from the 25 and checked separately.

**Error tolerances.** These are unchanged from the first single-point run.

| Comparison | Tolerance |
|---|---|
| Outputs, predictions, loss (PennyLane vs NumPy) | 1e-10 absolute |
| Gradient, PennyLane vs NumPy analytic | 1e-10 absolute |
| Gradient vs central FD | 1e-7 absolute |

**Non-degeneracy floor.** Every one of the 25 analytic gradient coordinates
must satisfy |g| ≥ 1e-6, which is 10 × the FD error tolerance.
- This floor limits the size of the gradient; it is not an error tolerance.
- It was raised from 1e-9 to 1e-6 after the first five-point audit, which
  makes the test stricter.
- Above the floor, a sign or scale error in any coordinate would exceed the
  FD tolerance.

## 4. Changes from the previous (unarchived) five-point version

These were made after an independent source audit that returned PASS WITH
CAVEATS with no correctness failure. The earlier outputs are not archived.

1. **Predictions.**
   - Before: the prediction was NumPy's `Z_pl @ v + b`, applied to PennyLane
     outputs.
   - Now: predictions go through the same `readout()` function the objective
     uses (`pnp.dot(v, z) + b`, pennylane.numpy), applied to the QNode
     outputs. They are compared with the NumPy reference `Z @ v + b`.
   - The circuit outputs are evaluated once for both values and predictions.
     This happens outside the Tracker, so the gradient call and its Tracker
     totals are unchanged.
2. **Non-degeneracy floor:** 1e-9 → 1e-6, as described above.
3. **D-017 labels.** The checks are now named "structural consistency (F)",
   and the docstring defines what they show.
4. **Tracker labels.**
   - The backprop derivative check now states that zero device derivative
     passes do not by themselves exclude parameter shift.
   - The docstring states that the printed counts are observations, not
     assertions.
5. **Fingerprint scope.** The output now states which quantities each
   fingerprint covers.

The objective, the gradient evaluation, the seeds, the configuration and all
error tolerances are unchanged.

## 5. Results

### 5.1 Overall

| | run1 | run2 |
|---|---|---|
| Exit code | 0 | 0 |
| Checks | 144/144 passed, 0 failed | 144/144 passed, 0 failed |
| stderr | empty (0 bytes) | empty (0 bytes) |
| Runtime reported by the test | 1.81 s | 1.88 s |

### 5.2 Check accounting

| Group | Checks |
|---|---|
| Point-independent | **4** — D-017 count and slots; parameter ordering; batch samples distinct; point seeds distinct |
| NumPy side, per point | **5** — packed-vector loss; NumPy vs FD over 25 coordinates; non-degeneracy floor; D-017 NumPy structural zero; observable order testable |
| Per point and method | **11** (detailed below) |
| Cross-method, per point | **1** — backprop vs adjoint agreement |

The 11 per-point, per-method checks are:
- requested `diff_method`;
- executions ≥ B;
- derivative-pass signature;
- executions < 240 (supporting);
- outputs;
- predictions through the PennyLane readout;
- loss;
- packed gradient has exactly 25 finite coordinates;
- D-017 PennyLane structural zero;
- gradient vs NumPy;
- gradient vs FD.

Total: 4 + 5 × (5 + 2 × 11 + 1) = **144**. Each of the 10 point/method
combinations has its own 11 labelled checks. Pass or fail is decided only by
the individual checks; the aggregate maxima in the output are a summary.

### 5.3 Per-point results (run1)

The NumPy reference values are identical in run2.

| Point | NumPy loss | NumPy vs FD (max abs) | min \|g\| (coordinate) |
|---|---|---|---|
| P0 | 1.643457130964e-01 | 9.450e-11 | 3.655e-05 (16) |
| P1 | 1.628629095176e-01 | 6.829e-11 | 5.860e-04 (16) |
| P2 | 1.070220735128e-01 | 3.459e-11 | 4.362e-05 (18) |
| P3 | 5.431821643092e-02 | 2.393e-11 | 2.359e-05 (16) |
| P4 | 2.659987270285e-01 | 2.073e-10 | 2.768e-04 (16) |

Maximum absolute error against the NumPy reference:

| Point | Method | Outputs | Predictions | Loss | Gradient abs (rel) | Gradient vs FD | backprop vs adjoint |
|---|---|---|---|---|---|---|---|
| P0 | backprop | 8.882e-16 | 5.551e-16 | 0 | 3.331e-16 (8.533e-13) | 9.450e-11 | 5.551e-16 |
| P0 | adjoint | 9.992e-16 | 3.886e-16 | 8.327e-17 | 4.718e-16 (4.811e-13) | 9.450e-11 | |
| P1 | backprop | 7.772e-16 | 3.331e-16 | 0 | 1.665e-16 (6.069e-14) | 6.829e-11 | 8.882e-16 |
| P1 | adjoint | 5.551e-16 | 4.441e-16 | 1.388e-16 | 3.053e-16 (1.062e-13) | 6.829e-11 | |
| P2 | backprop | 5.551e-16 | 2.220e-16 | 5.551e-17 | 1.804e-16 (8.584e-13) | 3.459e-11 | 5.551e-16 |
| P2 | adjoint | 5.551e-16 | 2.220e-16 | 2.776e-17 | 2.220e-16 (5.129e-13) | 3.459e-11 | |
| P3 | backprop | 6.661e-16 | 1.665e-16 | 3.469e-17 | 1.110e-16 (2.150e-13) | 2.393e-11 | 4.441e-16 |
| P3 | adjoint | 6.661e-16 | 2.220e-16 | 2.082e-17 | 1.110e-16 (2.087e-13) | 2.393e-11 | |
| P4 | backprop | 4.441e-16 | 3.331e-16 | 0 | 2.290e-16 (7.618e-14) | 2.073e-10 | 3.886e-16 |
| P4 | adjoint | 4.441e-16 | 2.220e-16 | 5.551e-17 | 2.498e-16 (4.112e-14) | 2.073e-10 | |

**Aggregate maxima over the five points and both runs** (a summary only):

| Quantity | backprop | adjoint |
|---|---|---|
| Outputs | 8.882e-16 | 9.992e-16 |
| Predictions | 5.551e-16 | 4.441e-16 |
| Loss | 5.551e-17 | 2.220e-16 (run2) |
| Gradient | 3.331e-16 | 4.718e-16 (run1) |

- Largest NumPy-vs-FD error: 2.073e-10, against the 1e-7 tolerance.
- Smallest gradient coordinate: 2.359e-05 (P3), 23.6 × the 1e-6 floor.

Relative errors are supplementary and are not an acceptance criterion.

### 5.4 Tracker observations

These totals were identical at all five points and in both runs:

| Method | Tracker totals per gradient call |
|---|---|
| backprop | `{'batches': 6, 'simulations': 6, 'executions': 6}` |
| adjoint | `{'execute_and_derivative_batches': 12, 'executions': 12, 'derivatives': 12}` |

**What the Tracker checks assert:**
- `diff_method` equals the requested method. This confirms the requested
  configuration only, not the algorithm PennyLane executed.
- executions ≥ 6. The 6 distinct samples are 6 distinct circuits. This is a
  necessary condition for a complete evaluation, not a sufficient one.
- adjoint: derivatives > 0.
- backprop: derivatives == 0. **Parameter shift would also report zero device
  derivative passes, so this check does not by itself rule out parameter
  shift.**
- executions < 240. This is supporting evidence only. Parameter shift would
  need about B·(2·20 + 1) = 246 executions, so the margin is narrow, and the
  totals depend on PennyLane's internal accounting.

The exact counts of 6 and 12 are observations; no exact count is asserted.
The Tracker cannot show directly which algorithm ran inside PennyLane.

### 5.5 D-017 structural consistency (architecture F)

These results hold at every point, for both methods, in both runs:
- the D-017 accounting check passed: 20 trainable parameters, and the unused
  slots are exactly the four final-ω slots (1, q, 2);
- the NumPy parameter-shift dz/dω_final was exactly 0.0 for all 6 samples;
- the PennyLane dL/dω_final was exactly 0.0 in all 4 unused slots.

Architecture F does not apply these slots, so a zero is structurally
expected. These checks confirm masking and indexing for F only. **They do not
prove, and are not evidence for, the general unobservability of the final ω
in architectures A–D.** That evidence is the earlier D-017 work: Phase 8B and
`reports/d042_training_diff/`.

## 6. Reproducibility across the two runs

The two outputs have the same number of lines (210). 31 lines differ, and
every one of them is one of the following:
- an adjoint/lightning check or summary line;
- a backprop-vs-adjoint pair-difference value;
- an adjoint fingerprint;
- the runtime.

No backprop, NumPy or finite-difference line differs, and the Tracker lines
are identical.

**Fingerprints.** Each is a SHA-256 of float64 bytes, truncated to 16 hex
characters.
- The NumPy, backprop and adjoint fingerprints cover [loss] + the
  25-coordinate gradient.
- The FD fingerprint covers the 25-coordinate FD gradient only.
- **Circuit outputs and predictions are not fingerprinted.**

| Point | NumPy | FD | backprop | adjoint (run1 / run2) |
|---|---|---|---|---|
| P0 | `55f1c22342a435ca` | `15f3bd69c3788a58` | `3506a26b20a1ba7a` | `55a8197d78b184c3` / `e7fc27cf29a49d33` |
| P1 | `2124621107e96d8d` | `d59c106775d07b28` | `2ac8c50875db263f` | `6cdf324d1fef710d` / `03bc7f3eef05a3c2` |
| P2 | `0ab758ca535c9647` | `ea8cba11da9c119c` | `876f3dff19b9770a` | `3ef5c5fddcae6729` / `ac8f56a3c1a3ed70` |
| P3 | `c510e02846e3bd7c` | `aa36566ac96e0d4a` | `0a5a0303301d0c39` | `6c2f1f77b60dc6df` / `0d48f3d296b0eaa7` |
| P4 | `27b520d0cff93e54` | `bfa1c0f70c623d28` | `608e9e15764a3cf4` | `8bf8e2f448a17319` / `53d930442628b48f` |

**What can be stated:**
- **Byte-identical between the runs:** loss and gradient for NumPy and
  backprop, and the FD gradient, at all five points. This follows from
  matching fingerprints.
- **Matching printed errors only:** backprop outputs and predictions. Their
  error values print identically, but the arrays are not fingerprinted, so
  byte identity is not established.
- **Numerical agreement within tolerance, not byte identity:**
  adjoint/lightning. Every adjoint fingerprint differs between the runs.
  Every adjoint check passed in both runs, with errors against NumPy no larger
  than 9.992e-16.
- **Inferred bound, not a measured difference:** the run-to-run difference of
  an adjoint value is not measured directly. By the triangle inequality,
  |a₁ − a₂| ≤ |a₁ − ref| + |a₂ − ref|. That gives at most about 9.2e-16 for
  the gradient (P0: 4.718e-16 + 4.441e-16) and at most about 2.0e-15 for
  outputs. The differences between the printed *error metrics* in the two
  runs are not differences between the vectors.
- **P0 compared with the original single-point script:** the NumPy, FD and
  backprop fingerprints equal the original single-point values, so the loss
  and gradient are byte-identical. The printed prediction errors differ from
  the earlier version because predictions now go through the PennyLane
  readout path (section 4).

The runs used default threading (`OMP_NUM_THREADS` unset). D-042 caveat 5
records that `OMP_NUM_THREADS=1` is required for bitwise reproducibility on
`lightning.qubit`.

## 7. Environment

From `metadata.json`:
- Python 3.11.18 (CPython), NumPy 2.4.6, SciPy 1.17.1, PennyLane 0.45.1,
  PennyLane-Lightning 0.45.0;
- Linux x86_64, cloud container, pip virtual environment;
- run in isolated no-bytecode mode (`python -I -B`).

## 8. Limitations and exclusions

This evidence does **not** establish any of the following:
- training, optimizer steps, an optimizer trajectory or loss convergence. It
  covers gradient evaluations at five fixed parameter points with one fixed
  batch;
- the Torch interface or `qml.qnn.TorchLayer`;
- native batching;
- shots, noise or execution on quantum hardware;
- any other architecture, size, device or differentiation method;
- the complete hybrid model (encoder) or Phase 6;
- anything about biological data, KPC-2, inhibitors or predictive
  performance (D-005 remains OPEN);
- quantum advantage (D-015).

Further limits:
- the results hold for the recorded versions only;
- the test script was not yet committed at run time;
- the runs used default threading.

## 9. Files

| File | Content |
|---|---|
| `run1.stdout`, `run2.stdout` | captured standard output, unmodified |
| `run1.stderr`, `run2.stderr` | captured standard error, unmodified (both empty) |
| `metadata.json` | provenance, configuration, exit codes |
| `EVIDENCE_NOTES.md` | this file |
| `manifest.json` | SHA-256 and size of every file above, excluding itself |
