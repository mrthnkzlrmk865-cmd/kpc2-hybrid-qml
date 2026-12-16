# Phase 6 — hybrid-arm compute-budget estimate (measured before any full run)

_Measured on the 2-core container (`OMP_NUM_THREADS=1`, `python -I -B`) before
launching the hybrid grid, per the Phase-6 brief. Epochs / repeats / grid are
**not** shortened unilaterally; if the budget is unreasonable, stop and ask._

## Fast path and its parity
`src/hybrid/vectorized_circuit.py` runs architecture F with a leading batch axis
(statevector `(B, 16)`) and a parameter-shift Jacobian. It is parity-checked to
**machine precision (max err ~5e-16)** against the frozen `ReferenceCircuit`
(all six architecture variants) and against PennyLane's QNode (architecture F);
the four existing D-042 suites remain green. The parameter-shift Jacobian costs
**40 batched forwards per epoch** (2 per trainable circuit param × 20).

## Measured runs (R=1, to completion, real data)

| n | inner-train | epochs | early stop? | wall | ms/epoch | test RMSE |
|---:|---:|---:|:---:|---:|---:|---:|
| 25 | 20 | 456 | yes | 15.7 s | 34.4 | 2.6754 |
| 50 | 40 | 538 | yes | 20.0 s | 37.2 | 2.3905 |
| 100 | 80 | 668 | yes | 28.8 s | 43.1 | 1.6921 |
| 200 | 160 | 1558 | yes | 86.9 s | 55.8 | 1.3159 |
| 400 | 320 | **3000** | **no** | 239.9 s | 80.0 | 1.1443 |
| 6452 | 5162 | — | (expected no) | — | 941.7 | — |

At **n=400 the hybrid already uses the full 3000-epoch budget** (no early stop),
and the epoch count rises monotonically with n, so n=6452 is expected to use all
3000 epochs too (941.7 ms/epoch × 3000 ≈ 2825 s per run).

## Extrapolated full budget (D-050 grid × R=45)

| n | per run | × R=45 |
|---:|---:|---:|
| 25 | 15.7 s | 707 s |
| 50 | 20.0 s | 900 s |
| 100 | 28.8 s | 1 296 s |
| 200 | 86.9 s | 3 911 s |
| 400 | 239.9 s | 10 796 s |
| 6452 | ~2 825 s | ~127 125 s |
| **total (primary)** | | **≈ 144 735 s ≈ 40.2 h** |

Plus the validity gate (~1 700 s). The D-071 pre-registered **sensitivities**
(LR {1e-3, 3e-3}, quantum init {0.005, 0.02} each re-run the full grid ≈ 40 h
each; epochs {5000} is larger still at n=6452) push the total to several hundred
core-hours.

## Decision — stopped before launching

**~40 h for the primary hybrid grid alone** on this 2-core container (several
hundred core-hours with the pre-registered sensitivities) is not a reasonable
single-run budget, and the container is ephemeral. Per the brief I will **not**
shorten epochs, repeats, or the n grid on my own. The bottleneck is n=6452: no
early stopping and a 40-forward parameter-shift Jacobian at batch 5162.

### Options for the owner (not chosen unilaterally)
- **(a) — recommended.** Approve an **exact analytic adjoint/backprop gradient**
  as the fast path: it computes the *identical* gradient in ~2 forward-equivalents
  instead of 40 (~20× faster → primary grid ~2 h), is parity-checkable to machine
  precision against both the parameter-shift path and PennyLane, and changes
  **only compute speed** — not the frozen D-071 protocol, the circuit, the grid,
  R, the seeds, the metric, or the results.
- **(b)** Accept the long runtime with checkpoint/resume across sessions (a
  checkpointing change; risk of container reclaim).
- **(c)** Any other instruction. Epochs / repeats / grid stay frozen unless the
  owner decides otherwise.
