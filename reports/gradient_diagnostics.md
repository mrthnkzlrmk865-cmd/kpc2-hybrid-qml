# Phase 8 (partial) — Gradient-concentration diagnostics

**Date:** 2026-12-01
**Status of results:** executed and reproducible in this repository.
**Reproduce with:** `python3 -I scripts/08_gradient_variance.py`
**Artifacts:** `reports/gradient_variance.csv`,
`reports/gradient_variance_provenance.json`,
`reports/figures/gradient_variance.png`

---

## Why this ran when nothing else could

The session that produced this report had no access to the ChEMBL API and
could not install RDKit, PyTorch or PennyLane (see
`docs/SCIENTIFIC_DECISIONS.md` D-001). Gradient variance at initialization,
however, depends only on the ansatz, the observable and the initialization
distribution — **not on the training labels**. So this experiment is
dataset-independent and was run in full.

The simulator used is `src/quantum/numpy_sim.py`, a dependency-free
statevector implementation validated against ten closed-form results
(`scripts/test_numpy_sim.py`, 10/10 passing), including parameter-shift
gradients against central finite differences (max error 2.4e-10).

## Protocol

Following the standard barren-plateau measurement protocol (McClean et al.,
2018), adapted to this project's ansatz:

- For each condition, draw 200 independent random initializations.
- Each draw also samples a fresh input vector from `U(−π/2, π/2)` — the output
  range of the architecture's `tanh × π/2` bottleneck.
- Compute the **exact** parameter-shift derivative of the cost with respect to
  one fixed parameter: layer 0, qubit 0, the RY angle of its `Rot` gate.
- Report the variance of that derivative **across initializations** (not across
  parameters within one circuit).
- Conditions: n_qubits ∈ {4, 6, 8, 10} × depth ∈ {1, 2, 4, 8, 16} ×
  observable ∈ {local ⟨Z₀⟩, global ⟨Z₀…Z_{n−1}⟩} × init ∈ {0.01·randn, U(0,2π)}.
- 80 conditions, 16 000 gradient evaluations, seed 20261201, runtime 52 s.

---

## Finding 1 — A structurally untrainable parameter at depth 1

At depth 1 with the local readout, the measured gradient variance is
~1e-32 — floating-point noise, i.e. **exactly zero** — for every qubit count
and both initializations:

| n | local, 0.01·randn | local, U(0,2π) | global, 0.01·randn | global, U(0,2π) |
|---|---|---|---|---|
| 4 | 2.02e-32 | 8.09e-33 | 2.19e-01 | 1.25e-01 |
| 6 | 1.92e-32 | 4.12e-33 | 1.54e-01 | 5.94e-02 |
| 8 | 1.21e-32 | 4.65e-33 | 7.25e-02 | 1.64e-02 |
| 10 | 9.50e-33 | 3.06e-33 | 3.38e-02 | 1.14e-02 |

The global observable is unaffected. This is not statistical concentration;
it is a structural property of the circuit.

### Mechanism, and how it was verified

`StronglyEntanglingLayers` applies a **full** ring of CNOTs each layer:
`CNOT(q, (q+r) mod n)` for every q, including the wrap-around. Propagating
`Z₀` backwards through one range-1 ring in the Heisenberg picture:

```
Z₀  --CNOT(n-1,0)-->  Z_{n-1}Z₀
    --CNOT(n-2,n-1)-->  Z_{n-2}Z_{n-1}Z₀
    ...
    --CNOT(0,1)-->  Z₀Z₁...Z_{n-1}Z₀  =  Z₁Z₂...Z_{n-1}
```

`Z₀² = I`, so qubit 0 cancels out. The effective measured operator has **no
support on qubit 0**, which makes every layer-0 qubit-0 parameter exactly
untrainable.

Three independent checks confirmed this:

1. Redrawing `weights[0,0,:]` six times leaves `⟨Z₀⟩` unchanged to within
   2.2e-16.
2. `⟨Z₀⟩` measured after the ring equals `⟨Z₁Z₂Z₃⟩` computed on the pre-ring
   state to within 6.9e-17 (n = 4).
3. At depth 1, parameters on qubits 1, 2, 3 have ordinary nonzero gradients
   (−1.5e-2, +2.1e-1, +4.6e-2) while qubit 0's is +2.8e-17.

### Fix, measured

Omitting the CNOTs in the **final** layer only (rotations still applied)
restores the gradient completely:

| n | depth 1, full ring | depth 1, no ring in last layer |
|---|---|---|
| 4 | ~8e-33 | 3.16e-01 |
| 6 | ~4e-33 | 3.88e-01 |
| 8 | ~5e-33 | 3.91e-01 |

**Recommendation (D-011):** end the circuit with a rotation layer and no
entangling gates after it. It costs nothing and removes a class of silently
dead parameters.

---

## Finding 2 — The local-observable mitigation does not apply to this ansatz

This **corrects** a claim that the roadmap's framing invites: that choosing a
local observable protects against cost-function-induced barren plateaus
(Cerezo et al., 2021). For this ansatz, at these sizes, it does not.

Variance ratio local/global, `U(0,2π)` init:

| n \ depth | 2 | 4 | 8 | 16 |
|---|---|---|---|---|
| 4 | 1.1x | 1.0x | 1.0x | 1.0x |
| 6 | 0.6x | 1.3x | 1.2x | 0.7x |
| 8 | 0.6x | 1.3x | 1.0x | 1.1x |
| 10 | 0.3x | 1.0x | 1.1x | 0.7x |

All within a small constant factor, with no systematic advantage, and with
identical decay rates in n.

The explanation is Finding 1's mechanism generalized: once the state has
passed through even one full entangling ring, a single-qubit `Z` measurement
is no longer a local operator in the Heisenberg sense. The Cerezo et al.
result concerns observables that remain local after back-propagation through
the ansatz; a full CNOT ring per layer destroys that property.

Removing the final ring does not rescue it either — at depth 4 the decay rates
were 3.65x (local) vs 4.04x (global) per two qubits, still the same order.
The earlier rings suffice to delocalize.

**Consequence:** the architecture may still use the local readout — it feeds
n values into `Linear(n_qubits, 1)` rather than one — but that choice must be
justified on other grounds (richer readout, more classical parameters), **not**
as barren-plateau mitigation.

---

## Finding 3 — Exponential decay in qubit count is already present at 4-10 qubits

Gradient variance at depth 4, and the mean decay factor per two added qubits:

| init | observable | n=4 | n=6 | n=8 | n=10 | decay / 2 qubits |
|---|---|---|---|---|---|---|
| 0.01·randn | local | 5.09e-02 | 1.61e-02 | 7.74e-03 | 8.57e-04 | 4.76x |
| 0.01·randn | global | 4.65e-02 | 8.18e-03 | 2.72e-03 | 3.26e-03 | 3.17x |
| U(0,2π) | local | 2.35e-02 | 7.51e-03 | 1.88e-03 | 3.80e-04 | 4.02x |
| U(0,2π) | global | 2.42e-02 | 5.77e-03 | 1.48e-03 | 3.84e-04 | 3.98x |

A factor of ~4 per two added qubits is `Var ∝ 2^−n`: exponential
concentration, measurable already at this scale.

Depth dependence saturates beyond 2-4 layers. **Qubit count, not depth, drives
the decay in the tested range** — which is the opposite of the intuition that
shallow circuits are safe because depth is what causes plateaus.

**Interpretation, stated carefully:** this does not mean a 6-qubit model is
untrainable. The *absolute* variance at n = 4-6 is ~1e-2, which is
comfortably optimizable. What is wrong is the reassurance that concentration
"doesn't happen yet" at small scale. It happens; it is simply not yet severe.
The project's choice of 4-6 qubits is supported by the absolute magnitudes,
not by an absence of scaling.

---

## Finding 4 — Small-angle initialization helps, by 2x to 35x

Variance ratio (0.01·randn) / U(0,2π), local observable:

| n \ depth | 2 | 4 | 8 | 16 |
|---|---|---|---|---|
| 4 | 2.80x | 2.17x | 1.97x | 2.26x |
| 6 | 7.21x | 2.14x | 2.26x | 2.83x |
| 8 | 10.22x | 4.12x | 3.11x | 2.30x |
| 10 | 35.35x | 2.26x | 2.17x | 2.41x |

The benefit is largest exactly where it is most needed: shallow circuits with
more qubits. The roadmap listed this as something to investigate; it is now
measured for this ansatz.

**Not established:** whether larger initial gradients produce better final
predictive accuracy. That requires the dataset and is a Phase 6-9 question.

---

## What these results do and do not license

**Supported by the data above:**
- The depth-1 + local-readout configuration has exactly untrainable
  parameters, with a verified mechanism and a verified fix.
- Local and global observables are not meaningfully different for this ansatz
  at 4-10 qubits, depth ≤ 16.
- Gradient variance decays ~2^−n in this range; depth saturates.
- Small-angle initialization increases initial gradient variance 2-35x.

**NOT supported, and not to be claimed:**
- That barren plateaus are "prevented", "avoided" or "solved". Nothing here
  licenses that word. The measurements are at **initialization only** and say
  nothing about the full optimization trajectory.
- Any extrapolation beyond 10 qubits or depth 16.
- Any statement about trainability under shot noise or hardware noise — this
  is an exact, noiseless simulation.
- Any claim about predictive performance. No molecule was involved in this
  experiment.

**Known limitation of the proxy:** the cost here is a single `⟨Z₀⟩` (or the
global parity), whereas the full architecture measures all n local
expectations and combines them through `Linear(n_qubits, 1)`. Each individual
expectation is subject to the same mechanism, but the summed readout's
gradient behaviour should be measured directly once PennyLane is available.
That is listed as the first follow-up in `docs/RESEARCH_LOG.md`.

---

## Follow-ups

1. Re-measure with the actual summed readout `Linear(n_qubits, 1)` and an MSE
   loss, rather than the `⟨Z₀⟩` proxy.
2. Cross-validate the PennyLane circuit against `numpy_sim.py` on identical
   weights and inputs; agreement to ~1e-10 is the acceptance criterion.
3. Repeat Finding 3 with the no-final-ring variant as the default ansatz.
4. Add a shot-noise condition (finite sampling) to test whether the measured
   variances survive realistic estimation error.

## References for methods used

- McClean et al. (2018), *Barren plateaus in quantum neural network training
  landscapes* — measurement protocol.
- Cerezo et al. (2021), *Cost function dependent barren plateaus in shallow
  parametrized quantum circuits* — the local/global distinction tested here.
- Schuld et al. (2020), *Circuit-centric quantum classifiers* — the strongly
  entangling ansatz.
- Pérez-Salinas et al. (2020), *Data re-uploading for a universal quantum
  classifier* — the re-uploading scheme used in the circuit.

These are cited for the methods adopted. No numerical result above is taken
from them; every number in this report was produced by the committed script.
