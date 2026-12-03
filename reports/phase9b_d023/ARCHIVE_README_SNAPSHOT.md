# KPC-2 Hybrid QML — D-023 PennyLane parity verification archive

This repository is a **read-only evidence archive** for one decision gate
(D-023) of a larger research project. It is **not** that project, and it does
**not** replace or supersede it.

## 1. What the research project is

The parent project investigates whether a compact **hybrid quantum–classical
neural network** predicts **KPC-2 beta-lactamase inhibitor activity** more
efficiently — per trainable parameter, and under limited training data — than
a parameter-matched classical network. The project is entirely computational,
on public data, and makes **no claim of quantum advantage**.

None of that science is in this repository.

## 2. What this repository is

Only the **PennyLane numerical-parity verification** (project decision D-023):
the work that checked whether the project's NumPy reference circuit and its
PennyLane twin produce the same measurement vectors and gradients. It contains
the reports, the corrected test, the raw run logs and diffs, and the
environment record needed to reproduce that check.

## 3. The verification, in four sub-steps

| Step | What happened |
|---|---|
| **D-023A** | The original parity test failed (exit 1). Diagnosis: the weights passed to `qml.jacobian` were a plain NumPy array with no `requires_grad`, so PennyLane's autograd layer produced an empty Jacobian; and a plain `np.array(...)` wrapper around the QNode output silently zeroed the Jacobian even when the weights were trainable. A **test-harness** defect, not a statement about the circuit. |
| **D-023B** | A minimal fix in a **separate copy**: a trainable `pennylane.numpy` copy of the same weights, `pnp.stack` over the QNode output, plus guards (shape, finiteness, non-zero, full-array match, zero-pattern). Full matrix: **208/208 checks passed**, on `lightning.qubit`. |
| **D-023C** | The fix transferred into the project's canonical test (`tests/test_pennylane_parity.py` here). `lightning.qubit`: **208/208, exit 0**, three runs. A negative control that re-inserted each original defect made the test fail, with no dependent check passing or being skipped. |
| **D-023D** | A copy differing **only** in device selection ran the same matrix on `default.qubit`: **208/208, exit 0**, twice, bitwise identical between the two runs. |

## 4. Results

- **24 configurations** (6 architectures × 4 `(n, L)` settings), **208 checks**,
  all passed on **both** devices (`lightning.qubit` and `default.qubit`).
- Each device agrees with **its own** NumPy reference to at most
  **1.33e-15**, against an acceptance tolerance of **1e-10** (unchanged).
- The D-017 zero pattern, the `rz_ry` dead-parameter check (dropped final ω
  with `max|grad| = 0`) and the "every trainable parameter is non-zero" guard
  (minimum 6.796e-04) are consistent across both devices.

## 5. Environment tested

- Python **3.11.18**, NumPy **2.4.6**, SciPy **1.17.1**, PennyLane **0.45.1**,
  PennyLane-Lightning **0.45.0**.
- An **isolated pip virtual environment**, not conda. The full `environment.yml`
  (conda) environment of the parent project has **not** been built or verified;
  no such claim is made here.
- Full list: `reproduction/requirements-freeze.txt`. Version evidence:
  `evidence/environment/env_verify_py311.log`.

## 6. Reproducibility note

`default.qubit` reproduces bitwise with no special setting. `lightning.qubit`
varies at the last bit (~1e-16) between runs under default multithreading,
because of OpenMP reduction order — verdicts are unaffected. For bitwise
reproduction on `lightning.qubit`, set **`OMP_NUM_THREADS=1`**. See
`reproduction/REPRODUCTION.md`.

## 7. Limitations — read before citing any number here

1. **One random `(x, w, ro)` point per configuration** (24 points total). This
   is parity at the sampled points, not a proof of general equivalence.
2. Both devices were compared using the **same `parameter-shift`**
   differentiation rule. The rule itself is checked against finite differences
   elsewhere in the parent project, not here.
3. The test environment is an **isolated pip venv, not conda** (see §5).
4. Results hold for the **tested version set** in §5 only. PennyLane 0.45.1 is
   far above the parent project's `>=0.35` lower bound.
5. The corrected test here is a copy from the parent project's session working
   tree. It has not been merged back into the author's local project.

## 8. Status — what this archive does and does not claim

- **Technical test classification: PASS WITH CAVEATS** (the caveats in §7).
- **The project's formal D-023 status remains OPEN.** In the parent project's
  decisions log, the evidence had not yet been moved into the project tree to
  meet its artifact standard, so D-023 was recorded OPEN (entry D-041). This
  archive does **not** close it. See `reports/D023E_DECISION.md`.
- **D-005** (whether enough KPC-2 data exists) is a **separate gate and remains
  OPEN**, unaffected by this work.
- These results are **not** a model-performance evaluation and **not** evidence
  of quantum advantage. They do **not** authorise molecular-data retrieval,
  feature extraction, training, or any modelling step.

## 9. Layout

```
reports/      presentation copies of the D-023B/C/D reports, the D-041 decision
              extract, and the Session 5 research-log entry (session paths
              replaced with placeholders; originals preserved under evidence/)
evidence/     raw run logs, diffs, JSON results, diagnostic scripts, kept
              verbatim, grouped by sub-step d023a–d023d plus environment/
src/quantum/  copies of the parent project's circuit modules the test imports
tests/        the corrected canonical parity test (NOT standalone — needs
              src/quantum/ and the pinned packages; see reproduction/)
reproduction/ pinned requirements and reproduction instructions
```

Every file's origin and D-023 sub-step is recorded in
`reproduction/REPRODUCTION.md`.

## 10. Licensing

The parent project contains **no LICENSE file and no license headers**. No
open-source license is asserted here, and none has been invented. The code is
the author's own; absent a license, default copyright applies. See `NOTICE.md`.
