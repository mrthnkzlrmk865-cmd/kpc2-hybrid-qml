# Phase 8B — architecture audit and full-readout gradient diagnostics

**Date:** 2026-12-01
**Status:** COMPLETED, except the PennyLane cross-validation, which is BLOCKED.
**Reproduce:**
`python3 -I scripts/test_reference_circuit.py` (28/28),
`python3 -I scripts/08b_full_readout_diagnostics.py` (~4.6 min),
`python3 -I scripts/10_plot_phase8b_figures.py`
**Artifacts:** `reports/phase8b_full_readout_diagnostics.csv`,
`reports/phase8b_parameter_census.csv`,
`reports/phase8b_full_readout_provenance.json`,
`reports/figures/phase8b_gradient_variance.png`

Phase 8 is **not** rewritten. Its report, CSV, provenance and figures are
untouched. This document records what changed and why.

---

## 1. Repository audit

No prior commits (`git rev-list --count HEAD` = 0); all files untracked on
branch `main`. Nothing was deleted or overwritten. The historical simulator
`src/quantum/numpy_sim.py` is unchanged, and its test suite still passes
10/10, as does the filter suite at 20/20.

### 1.1 The circuit `numpy_sim.QuantumLayer` actually implements

```
for l in range(n_layers):
    if l == 0 or data_reuploading:  RY(x_q) on every qubit q
    Rot(w[l,q,0], w[l,q,1], w[l,q,2]) on every qubit q
    if ranges[l] % n != 0:  CNOT(q, (q+ranges[l]) % n) for q = 0..n-1
measure:  observable="local"  -> <Z_0> only
          observable="global" -> <Z_0 Z_1 ... Z_{n-1}>
```

### 1.2 Agreement with PennyLane, verified against its source

| Element | `numpy_sim` | PennyLane | Verdict |
|---|---|---|---|
| `Rot(φ,θ,ω)` | `RZ(ω) @ RY(θ) @ RZ(φ)` | same (confirmed in `Rot` docs and Lightning's explicit matrix) | **match** |
| Entangler | `CNOT(q, (q+r) % n)` for all q | `act_on = wires.subset([i, i+ranges[l]], periodic_boundary=True)` for all i | **match** |
| Default ranges | `(l % (n-1)) + 1` | source: `tuple((l % (len(wires)-1)) + 1 for l in range(L))` | **match** |
| Qubit ordering | qubit 0 = most significant bit | same | **match** |

One documentation trap worth recording: PennyLane's **docstring** states the
default is `r = l mod M`, which contradicts its own **source**. Taken
literally the docstring would give `r = 0` in the first layer, which the
template itself rejects. The source is authoritative, and
`numpy_sim.default_ranges` matches it.

### 1.3 Two real discrepancies found

**(i) The measurement is wrong for the architecture.** `QuantumLayer` returns
one scalar. The architecture in `docs/PROJECT_PLAN.md` measures every qubit
and feeds `Linear(n_qubits, 1)`. Closing this gap is what Phase 8B is for,
and it changes a Phase 8 conclusion (§4).

**(ii) The Phase 8 "fix" is not expressible in PennyLane.** Phase 8 disabled
the final entangling ring by passing `ranges=[n]`, relying on
`numpy_sim` skipping CNOTs when `r % n == 0`. PennyLane raises on exactly
that condition:

> `Ranges must not be zero nor divisible by the number of wires`

So the configuration that produced the Phase 8 recommendation could not have
been run in PennyLane at all. `ReferenceCircuit` now enforces PennyLane's rule
(`validate_ranges`) and expresses the correction with an explicit
`entangle_final_layer=False` flag instead.

### 1.4 What entanglement schedule did Phase 8 actually use?

`scripts/08_gradient_variance.py` never passed `ranges`, so every historical
condition used the **cycling** PennyLane default, not a fixed range-1 ring:

| n | depth 1 | depth 2 | depth 4 | depth 8 |
|---|---|---|---|---|
| 4 | [1] | [1,2] | [1,2,3,1] | [1,2,3,1,2,3,1,2] |
| 6 | [1] | [1,2] | [1,2,3,4] | [1,2,3,4,5,1,2,3] |
| 8 | [1] | [1,2] | [1,2,3,4] | [1,2,3,4,5,6,7,1] |
| 10 | [1] | [1,2] | [1,2,3,4] | [1,2,3,4,5,6,7,8] |

Only the depth-1 conditions used range 1. The Phase 8 mechanism derivation
was for a single range-1 ring, which is exactly where its finding occurred,
so that derivation stands — but the report did not state that deeper
conditions used varying ranges. It is stated here, and Phase 8B carries
fixed-range-1 and default-schedule as **separate, explicitly labelled**
experimental arms rather than conflating them.

---

## 2. The three architectural questions

### A. `StronglyEntanglingLayers` range semantics — RESOLVED

Default is `(l mod (n−1)) + 1`, cycling through valid ranges; `r % n == 0` is
rejected; the docstring is misleading. Entanglement must never be disabled by
an out-of-range value. All Phase 8B experiments declare their schedule
explicitly (`pennylane_default` or `fixed_1`) and both are swept separately.

### B. Final-layer entanglement — IMPLEMENTED EXPLICITLY

`ReferenceCircuit(entangle_final_layer=False)` applies re-uploading,
trainable rotations, and the entangling ring **only when the layer is not the
last**. Built from elementary operations in both the NumPy and PennyLane
implementations.

### C. Final `Rot` parameter identifiability — CONFIRMED, AND STRONGER THAN EXPECTED

The brief expected the final `ω` to be unobservable *when no entangling gates
follow*. The measurement is stronger: **it is unobservable in every variant
tested, with or without a final ring.**

Analytic reason: CNOT is a Clifford gate that maps Z-type Paulis to Z-type
Paulis (`Z_target → Z_control Z_target`, `Z_control → Z_control`). An all-Z
measurement back-propagated through *any* CNOT network therefore remains
**diagonal**. `RZ(ω)` is diagonal. Diagonal operators commute, so the
derivative vanishes identically.

Numerical confirmation (`scripts/test_reference_circuit.py`):

| Test | Result |
|---|---|
| Perturb final `ω`, compare the **full** measurement vector | max \|Δz\| = 5.6e-16 |
| Parameter-shift gradient of every observable w.r.t. final `ω` | max \|g\| = 2.8e-16 |
| Same, across architectures A, B, C, D and depths 1-4 | max \|g\| = 2.2e-16 |
| Parameter-shift vs central finite differences (all variants) | max err 6.1e-10 |
| `ω` in **non-final** layers | \|g\| ≈ 0.33 — observable, as expected |

Strict (1e-13) and soft (1e-8) thresholds give **identical** inactive counts,
so these parameters are exactly zero, not merely small.

**Expressivity cost of removing it: exactly zero.** The measured function is
independent of final `ω`, so the two-parameter final layer realizes the same
function class. Verified directly: `max |z_3param − z_2param| = 4.4e-16`.

Parameter saving: `n` of `3nL`.

| n, depth | 3-param | 2-param | removed |
|---|---|---|---|
| 4, 2 | 24 | 20 | 16.7% |
| 6, 2 | 36 | 30 | 16.7% |
| 6, 4 | 72 | 66 | 8.3% |
| 6, 8 | 144 | 138 | 4.2% |

---

## 3. Experimental design

Six architectures, a controlled 2×3 factorial so that no two compared cells
differ in more than one factor:

| | ring after every layer, 3-param | no final ring, 3-param | no final ring, 2-param |
|---|---|---|---|
| **PennyLane default schedule** | A (= Phase 8) | C | E |
| **fixed range 1** | B | D | F |

- **Experiment A** (main sweep): n ∈ {4,6,8,10} × depth ∈ {1,2,4,8} × 2
  initializations × 6 architectures = 192 conditions, 200 initializations
  each, 8 independently drawn readout heads. One parameter-shift pair yields
  the whole `dz/dθ` vector, so extra heads cost no circuit evaluations.
- **Experiment B** (census): full Jacobian, n ∈ {4,6,8} × depth ∈ {1,2,4} ×
  2 inits × 6 architectures, 25 initializations. Deadness is structural and
  does not need large samples.
- Runtime: 125 s + 151 s on 2 CPU cores. Seed 202612018.

**Uncertainty.** A variance estimated from N = 200 draws has relative standard
error ≈ √(2/199) ≈ 10%, so a ratio of two such estimates has RSE ≈ 14%.
**Ratios within ~1.28× of 1.0 are not distinguishable from 1** and are
treated as null throughout.

---

## 4. Result 1 — the Phase 8 "dead parameter" does not exist under the real readout

Phase 8 found that at depth 1 the parameter (layer 0, qubit 0, θ) had exactly
zero gradient, and called it a structurally untrainable parameter in the
architecture. Under the architecture's **actual** full readout, it is alive:

| n | Phase 8 proxy (⟨Z₀⟩ only) | Phase 8B full readout (arch A) |
|---|---|---|
| 4 | ~8e-33 | 4.14e-02 |
| 6 | ~4e-33 | 2.33e-02 |
| 8 | ~5e-33 | 5.04e-02 |
| 10 | ~3e-33 | 1.83e-02 |

The mechanism Phase 8 identified is real — ⟨Z₀⟩ genuinely does become
independent of that parameter — but it affects only **one** of the n measured
observables. The others pick it up. For n = 4, depth 1:

```
d<Z_0>/dθ = 0.0000e+00   DEAD
d<Z_1>/dθ = -4.1773e-01  alive
d<Z_2>/dθ = -2.3067e-02  alive
d<Z_3>/dθ = -1.3283e-02  alive
```

**Consequence:** the Phase 8 finding was correct for the cost function it
measured, and that cost function is not the one the architecture uses. The
architecture never had this defect. Phase 8's D-010 is superseded by D-016.
This is precisely the failure mode a proxy invites, and precisely why the
brief asked for this phase.

---

## 5. Result 2 — the final `ω` is genuinely inert, in every variant

The census is unambiguous and identical at both thresholds:

| architecture | inactive (strict 1e-13) | inactive (soft 1e-8) | all final ω? | fraction of budget |
|---|---|---|---|---|
| A hist/default 3p | 4, 6, 8 (= n) | same | yes | 8.3–33.3% |
| B hist/range1 3p | 4, 6, 8 (= n) | same | yes | 8.3–33.3% |
| C corr/default 3p | 4, 6, 8 (= n) | same | yes | 8.3–33.3% |
| D corr/range1 3p | 4, 6, 8 (= n) | same | yes | 8.3–33.3% |
| **E corr/default 2p** | **0** | **0** | — | **0%** |
| **F corr/range1 2p** | **0** | **0** | — | **0%** |

The dead set is exactly the final layer's `ω` entries in every case — no other
parameter is structurally disconnected in any variant. The fraction is worst
at depth 1 (a third of the budget) and falls as depth grows.

Dropping them changes gradient variance not at all, as it must not: over 32
matched conditions, Var(2-param)/Var(3-param) had median 0.967, with 1/32
outside the noise band — consistent with no effect.

**So the two-parameter final layer is strictly dominant:** identical measured
function class, identical gradient behaviour, `n` fewer parameters, and a
parameter count that honestly reflects the model's capacity. That last point
matters directly for Phase 5's parameter-matched classical control — counting
inert parameters would have biased that comparison in the quantum model's
favour.

---

## 6. Result 3 — removing the final ring still helps, for a different reason

Phase 8 recommended removing the final entangling ring to fix the dead
parameter. That justification is void (§4). The recommendation nevertheless
survives on new evidence: removing the ring **raises** gradient variance,
substantially at shallow depth.

Conditions where corrected differs from historical beyond the noise band:
**14 of 32, all in the same direction (corrected higher).**

| depth | cases beyond noise | median ratio |
|---|---|---|
| 1 | 5 | 2.8× |
| 2 | 7 | 4.5× |
| 4 | 2 | 2.8× |
| 8 | 0 | — |

Largest single effect: n = 8, depth 2, default schedule — 10.8× higher.

Interpretation: a final ring spreads each parameter's influence across the
measured qubits, diluting any individual observable's sensitivity. With more
layers, earlier entanglement dominates and the final ring stops mattering.
The project's intended depth is 2–4, which is exactly the regime where the
effect is largest.

Secondary benefit, unmeasured here but real on hardware: removing the ring
removes `n` two-qubit gates, the dominant error source on NISQ devices.

---

## 7. Result 4 — concentration in qubit count, stated carefully

Head-averaged gradient variance at depth 4, with the mean decay factor per two
added qubits:

| architecture | n=4 | n=6 | n=8 | n=10 | decay / 2 qubits |
|---|---|---|---|---|---|
| A hist/default | 2.42e-02 | 4.35e-03 | 2.14e-03 | 3.46e-04 | 4.59× |
| B hist/range1 | 2.45e-02 | 5.37e-03 | 2.09e-03 | 4.55e-04 | 3.91× |
| C corr/default | 2.74e-02 | 3.57e-03 | 2.43e-03 | 3.54e-04 | 5.33× |
| D corr/range1 | 2.59e-02 | 5.09e-03 | 5.00e-03 | 1.44e-03 | 3.19× |
| E corr/default 2p | 2.53e-02 | 4.54e-03 | 2.09e-03 | 3.53e-04 | 4.56× |
| F corr/range1 2p | 2.45e-02 | 5.98e-03 | 4.18e-03 | 1.47e-03 | 2.78× |

Readout-independent check, mean `‖dz/dθ‖₂` (no readout head involved), decay
reported on the squared norm so it is comparable to a variance: 1.88× to
2.86× per two qubits.

**Observed gradient variance is consistent with exponential concentration
over the tested range of 4 to 10 qubits.** Four qubit counts do not establish
a universal exponential law, and nothing here extrapolates beyond 10 qubits.
The two measures disagree by roughly a factor of two in decay rate, which is
itself a reason not to quote a single exponent.

Phase 8's qualitative conclusion (concentration is already measurable at
small sizes; absolute magnitudes at n = 4–6 remain workable at ~1e-2) is
reproduced under the full readout.

---

## 8. Result 5 — conclusions must not rest on a single readout head

Across 8 independently drawn heads at the same condition (depth ≥ 2, 144
conditions):

- coefficient of variation of the variance across heads: median **0.52**,
  90th percentile 0.82, max 1.11
- worst case (F, n = 4, depth 2): **43×** between the smallest and largest
  head-specific variance

A diagnostic run with one arbitrary linear readout could therefore have
reported a variance off by more than an order of magnitude. All figures here
use the head-averaged statistic and show the across-head spread; the
readout-independent `‖dz/dθ‖₂` is reported alongside as a check.

---

## 9. Result 6 — initialization, re-measured under the full readout

Small-angle (`0.01·randn`) versus `U(0,2π)`, head-averaged variance, median
over all 16 (n, depth) cells:

| architecture | median | min | max |
|---|---|---|---|
| A hist/default | 2.93× | 0.99× | 6.98× |
| B hist/range1 | 2.69× | 1.10× | 3.84× |
| C corr/default | 2.72× | 1.23× | 8.06× |
| D corr/range1 | 3.18× | 1.16× | 5.84× |
| E corr/default 2p | 2.69× | 1.11× | 7.64× |
| F corr/range1 2p | 3.33× | 1.21× | 5.63× |

The direction confirms Phase 8 (D-013): small-angle initialization gives
larger initial gradients. The **magnitude is smaller and far more stable**
than the proxy suggested: Phase 8 reported 2–35×, the full readout gives a
median near 3× and a maximum near 8×. The 35× figure was a proxy artifact.
D-013's direction stands; its range is corrected by D-020.

---

## 10. Scope limits — unchanged from Phase 8, repeated because they still apply

These measurements are at **initialization only**, on an **exact noiseless**
statevector simulation, for `n ≤ 10` and `depth ≤ 16`, using exact
parameter-shift derivatives.

They say nothing about: the optimization trajectory after the first step;
behaviour beyond 10 qubits; trainability under shot noise or hardware noise;
and nothing whatsoever about predictive accuracy — no molecule was involved
in any experiment in this phase.

**Barren plateaus have not been eliminated, avoided or solved.** No result
here licenses that claim.

---

## 11. Recommended ansatz for Phase 9

| Choice | Value | Basis |
|---|---|---|
| Qubits | 6 (4 as comparison) | absolute gradient magnitude ~1e-2 at this size; §7 |
| Depth | 2–4 | depth saturates past ~2–4 (Phase 8); shallow is where the final-ring removal helps most (§6) |
| Encoding | `AngleEmbedding` RY, re-uploaded every layer | unchanged; verified to change the output |
| Schedule | fixed range 1 | not separable from the default at n = 6 within noise; range 1 is nearest-neighbour and so the most hardware-friendly. **ASSUMPTION**, chosen on hardware grounds, not on a measured trainability win |
| Entangler | CNOT ring, **omitted after the final rotation layer** | §6: 2–10× higher gradient variance at depth 1–2, and `n` fewer two-qubit gates |
| Final rotations | `RZ(φ)` then `RY(θ)`, **no trailing `RZ(ω)`** | §5: `ω` is exactly inert; removing it costs no expressivity and corrects the parameter count |
| Earlier rotations | full `Rot(φ, θ, ω)` | `ω` is observable in non-final layers |
| Measurement | `⟨Z_q⟩` for every q → `Linear(n_qubits, 1)` | §4: the full readout is what the architecture uses, and using a proxy produced a false finding |
| Initialization | `0.01 · randn` | §9 |

That is architecture **F** (`F_corr_range1_2p`). At n = 6, depth 4: **66**
trainable quantum parameters, zero of them structurally inert.

**Report this count, not `3nL`,** when constructing Phase 5's
parameter-matched classical control.

---

## 12. Status summary

| Item | Status |
|---|---|
| Repository audit | COMPLETED |
| Q A — range semantics | COMPLETED |
| Q B — final-layer entanglement | COMPLETED |
| Q C — final `ω` identifiability | COMPLETED (stronger result than hypothesized) |
| Corrected NumPy reference circuit | COMPLETED |
| Full-readout diagnostics (Experiments A, B) | COMPLETED |
| Architecture comparison (6 variants) | COMPLETED |
| Simulator validation (28 checks) | COMPLETED |
| PennyLane implementation | COMPLETED (written) |
| **PennyLane cross-validation** | **BLOCKED** — not installed; `scripts/test_pennylane_parity.py` exits 77 |
| Shot-noise / hardware-noise diagnostics | NOT IMPLEMENTED |
| Gradients during actual training | NOT IMPLEMENTED (initialization only) |
| Molecular modelling | NOT STARTED — ChEMBL still blocked, by design |

### Unresolved

1. The NumPy reference has **not** been cross-validated against PennyLane. No
   claim to the contrary may appear anywhere.
2. Fixed-range-1 vs default schedule is not separable at n = 6 within the
   noise band; the recommendation rests on a hardware argument.
3. Architectures D and F show noticeably slower concentration at n = 8–10
   (2.8–3.2× vs 4.6–5.3×). Four qubit counts cannot tell whether that is a
   real property of the range-1 schedule or sampling noise.
4. Whether larger initial gradients improve final accuracy remains untested
   and requires the dataset.
5. All findings are initialization-time; training-time gradient behaviour is
   unmeasured.
