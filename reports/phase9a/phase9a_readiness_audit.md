# Phase 9A.1 — statistical scope correction and small-data readiness audit

**Date:** 2026-12-02
**Scope:** audit and research design only. **No training, no data retrieval, no
molecule generation, no docking, no Phase 2/3 work.**
**Artifacts are append-only.** Every pre-existing report, CSV, NPZ, provenance
file and figure is unmodified; new results are in new files.

---

## 0. Repository state — verified, not assumed

| Property | Value |
|---|---|
| root | `/home/claude/kpc2-hybrid-qml` |
| branch | `main` |
| HEAD | **does not resolve** — no commits exist |
| commits | **0** |
| remotes | **0** |
| git-tracked files | **0** |
| files on disk | 57 (now 62 after this phase) |

Nothing was reset, cleaned, deleted, committed or pushed.

**Terminology correction (brief §4):** with zero commits and zero tracked
files, phrases like "the committed CSV" are wrong. The correct term is
**existing worktree artifact**. See §4 for the erratum list.

**Path note:** the brief cites `reports/phase9a_paired_final_ring.csv` and
`reports/phase9a_raw_gradients.npz`. The actual paths are under
`reports/phase9a/`. Both files exist there.

---

## 1. Multiple-testing scope — corrected

### 1.1 Why the original showed only uniform

`scripts/12_paired_reanalysis.py` contains, verbatim:

```python
# FDR across the 32 uniform-init contrasts (the set Phase 8B reported)
sel = [r for r in rows if r["init"] == "uniform_0_2pi"]
rej, adj = bh_fdr(np.array([r["p_boot"] for r in sel]))
```

The intent was narrow and explicit: Phase 8B's headline "14/32" was computed on
uniform initialization, and Phase 9A set out to re-test *that specific claim*.
The 32 small-angle contrasts were computed and stored but never adjusted, so
`p_bh` and `significant_bh` are populated for 32 of 64 rows.

**This was a scope error.** D-022/D-029 recommend `0.01·randn` initialization,
so the small-angle family — not the uniform one — is the evidence base for the
recommended architecture. Presenting "18/32 uniform" as the evidence for it was
wrong, and §7 restates the claim correctly.

### 1.2 Recomputed families

Recomputed in `scripts/15_multiple_testing_scope.py`. Before adjusting
anything, every `p_boot` was re-derived from the raw NPZ: **max absolute
difference 0.000e+00**.

| family | m | BH sig | ratio>1 | ratio<1 | BY sig | ratio>1 | ratio<1 |
|---|---|---|---|---|---|---|---|
| **primary — small-angle** | 32 | **21** | 17 | 4 | **21** | 17 | 4 |
| secondary — uniform | 32 | 18 | 15 | 3 | 16 | 14 | 2 |
| sensitivity — combined | 64 | 39 | 32 | 7 | 37 | 31 | 6 |

All three BH results **match the cross-check values in the brief exactly**
(21/17/4, 18/15/3, 39/32/7).

### 1.3 Family designation

- **PRIMARY: the 32 small-angle contrasts.** This is the initialization the
  recommended architecture uses.
- **SECONDARY: the 32 uniform contrasts.** Retained because Phase 8B's claim
  was made there; it is a sensitivity analysis, not the evidence base.
- **SENSITIVITY: the combined 64.** Reported for completeness. Pooling two
  initializations into one family is defensible only as a sensitivity check,
  since the two are different experimental conditions, not replicates.

### 1.4 Benjamini–Yekutieli

BY is reported because the tests are **not independent**: the 8 readout heads
are drawn once per qubit count and shared by every condition at that `n`, so
contrasts sharing a qubit count are correlated. BY is valid under arbitrary
dependence. With m=32, c(m)=4.058; with m=64, c(m)=4.744.

BY leaves the primary family unchanged (21 either way) and trims the
secondary and combined families slightly (18→16, 39→37). **The primary
conclusion is robust to the dependence correction.**

Written to `reports/phase9a/phase9a_multiple_testing_scope_audit.csv`
(64 rows, original columns preserved verbatim, new columns appended).

---

## 2. Bootstrap evidence — independently verified from raw samples

The aggregate CSV was **not** treated as evidence. `reports/phase9a/phase9a_raw_gradients.npz`
was opened directly.

| Check | Result |
|---|---|
| arrays | 128 = 64 conditions × 2 arms |
| shape of every array | `(200, 8)` → **n_init = 200, n_heads = 8** |
| every condition has both arms | yes |
| `var_hist`, `var_corr`, `ratio` recomputed from raw | **max diff 0.000e+00** |
| bootstrap replicates | **4000**, as declared |
| CI endpoints re-derived with the declared seed recipe | **0/64 rows differ** |
| `p_boot` re-derived | **0/64 rows differ** |
| `ci_excludes_1` consistent with CI endpoints | 0/64 disagreements |
| `(p_boot < 0.05)` consistent with CI excluding 1 | 0/64 disagreements |

**Pairing verified end-to-end.** The NPZ stores gradients only, not the draws,
so pairing cannot be confirmed from it alone. Two conditions were therefore
regenerated from scratch using the declared `zlib.crc32` seed recipe —
re-deriving the weights, the features and both arms' gradients. Both reproduced
the stored arrays with **max difference 0.000e+00**, confirming that both arms
consume the identical `W[i], X[i]` and that the design is genuinely paired.

**Resampling unit:** the initialization. Each bootstrap replicate resamples the
200 `(weights, features)` pairs with replacement and recomputes both arms'
head-averaged variance on the same resampled indices. Readout heads are treated
as a fixed effect, not resampled — a deliberate choice, since the 8 heads are
shared across conditions and resampling them would conflate two sources of
variation.

**Nothing in the bootstrap evidence could not be verified.**

---

## 3. Paired-correlation statistic — reconciled

Both numbers are correct; they are the **same statistic on different subsets**,
and the Phase 9A report failed to state its subset.

| subset | median | min | max |
|---|---|---|---|
| uniform only, 32 rows — *what the report quoted* | **+0.014** | −0.318 | +0.138 |
| all 64 rows — *what the reviewer computed* | **+0.041** | −0.799 | +0.894 |
| small-angle only, 32 rows | +0.119 | −0.799 | +0.894 |

Neither value is changed. The report's figures are correct for the uniform
subset and were mislabelled as describing the experiment as a whole.

### Precise definition

`paired_corr_head0`, from `scripts/12_paired_reanalysis.py`:

```python
np.corrcoef(g_h[:, 0], g_c[:, 0])[0, 1]
```

The Pearson correlation, **across the 200 paired initializations**, of the
scalar readout gradient `d(w₀·z)/dθ₍₀,₀,₁₎`, using **readout head 0 only**,
between the historical arm and the corrected arm, within one
`(schedule, n_qubits, depth, init)` condition. The other 7 heads are ignored.

### Supplementary, less noisy statistic

Averaging the correlation over all 8 heads (added as
`paired_corr_mean_all_heads` in the new CSV):

| subset | mean-over-heads median | range | head-0-only range |
|---|---|---|---|
| all 64 | +0.028 | [−0.089, +0.404] | [−0.799, +0.894] |
| small-angle | +0.058 | [−0.089, +0.404] | [−0.799, +0.894] |
| uniform | +0.015 | [−0.063, +0.100] | [−0.318, +0.138] |

The head-0-only statistic is far noisier, as expected from a single random
projection. The substantive conclusion is unchanged under either statistic:
**pairing bought little**, because the two architectures respond nearly
independently to the same draw.

---

## 4. Reproducibility and repository-status language

### 4.1 Phase 8B seeds — restated, nothing changed

`scripts/08b_full_readout_diagnostics.py` derives seeds from Python's salted
`hash()`. Its output **cannot be reconstructed from the recorded provenance**.
The script and its artifacts are intentionally left intact.

### 4.2 A second error, found in Phase 9A's own guide

`docs/LOCAL_EXECUTION_GUIDE.md` instructed:

```
PYTHONHASHSEED=0 python -I scripts/test_pennylane_parity.py
```

**This does not work.** `python -I` (isolated mode) implies `-E`, which ignores
all `PYTHON*` environment variables. Demonstrated:

```
PYTHONHASHSEED=0 python3 -I  -> -6044541604591466575, 4697994120913619549, 1723599607892770934   (varies)
PYTHONHASHSEED=0 python3     -> -1762128088605273458, -1762128088605273458, -1762128088605273458 (stable)
```

The instruction was doubly wrong: the parity test does not need a pinned hash
seed at all, and `-I` would have discarded it. Corrected in the rewritten guide,
which also states that pinning `PYTHONHASHSEED=0` on a *non-isolated*
invocation produces a **deterministic new run, not a recovery of the historical
Phase 8B numbers**.

### 4.3 Provenance standard for all new experiments

Every new experiment records: exact seed derivation (`zlib.crc32`, process-
stable), Python and NumPy versions, full input configuration, raw sample-level
data, the generating script's SHA-256, and SHA-256 of the outputs. Implemented
in `scripts/15_multiple_testing_scope.py`.

### 4.4 Erratum — "committed" used where no commit exists

These occurrences describe artifacts as committed when the repository has zero
commits. **The historical documents are deliberately NOT edited**; this table
is the correction of record. Read every instance as *existing worktree
artifact*.

| file | context |
|---|---|
| `reports/gradient_diagnostics.md` | "produced by the committed script" |
| `reports/phase9a_audit_note.md` | "committed CSV/JSON artifacts" (×3) |
| `docs/SCIENTIFIC_DECISIONS.md` | D-024 "the committed … csv cannot be regenerated" (×4) |
| `docs/RESEARCH_LOG.md` | "recomputed from the committed CSV/JSON" (×2) |
| `docs/PROJECT_PLAN.md` | "without a committed artifact"; "commit the raw JSON" |

In `docs/PROJECT_PLAN.md` and `docs/SCIENTIFIC_DECISIONS.md` the phrase "a
committed artifact" is used as an *evidential standard* — meaning a real
artifact on disk produced by a real run. That standard is unaffected; only the
word is imprecise. Forward-looking instructions to "commit the raw JSON" remain
valid advice for whoever later puts this under version control.

`docs/LOCAL_EXECUTION_GUIDE.md` is rewritten in this phase, so its language is
corrected directly rather than by erratum.

---

## 5. Sample-size-aware parameter budget

n = 6 qubits, **depth 2** (the D-029 default): quantum block = **30**
parameters; readout `Linear(6,1)` + bias = **7**. Input width
`d = 2048 ECFP4 bits + D descriptors`; **D is still unmeasured** (Phase 3).

Totals (encoder + quantum(depth 2) + readout):

| encoder | D=0 | D=100 | D=200 | D=210 | params/compound @150 (D=200) | quantum share |
|---|---|---|---|---|---|---|
| **A** `d→256→64→6` (current spec) | 541,419 | 567,019 | 592,619 | 595,179 | ~3,951 | 0.0051% |
| **B** `d→16→6` | 32,923 | 34,523 | 36,123 | 36,283 | ~241 | 0.083% |
| **C** `d→6` | 12,331 | 12,931 | 13,531 | 13,591 | ~90 | 0.222% |
| **D** fold-local PCA→6 | 37 | 37 | 37 | 37 | ~0.25 | **81.1%** |

### Assessment (not a selection)

**A — current spec.** ~592,619 trainable parameters against 150–300 compounds:
roughly 3,951 parameters per compound. A textbook over-parameterized regime.
Dropout, early stopping and scaffold splitting mitigate but do not remove the
risk. Fitted on training folds only — which does not rescue it. Comparison
integrity is poor: the quantum block is 0.0051% of the model.

**B — `d→16→6`.** ~16× smaller. Still ~241 parameters per compound at n=150,
but the encoder no longer dwarfs everything.

**C — `d→6`.** A linear projection, ~90 parameters per compound. Cannot learn
feature interactions before the quantum block — arguably a *feature* here, as
it leaves nonlinear mixing to the block under test.

**D — fold-local PCA→6.** Zero trainable encoder parameters. PCA is refitted
inside each training fold and applied to that fold's held-out data, so it adds
no model parameters and no leakage **provided it is refitted in every fold**.
Total trainable model size becomes 37, and the quantum block becomes 81.1% of
the budget — by far the best comparison integrity. Caveats: PCA is unsupervised
and variance-preserving, which Phase 7's ablation C expects to underperform a
task-optimized bottleneck; and it changes the question from "does the quantum
block help inside a learned pipeline?" to "does it help on fixed projected
features?".

**Comparison integrity:** options C and D keep the block under test a
meaningful fraction of what is trained; option A does not. This argues for
reporting the matched-block protocol (D-028) as primary whatever encoder is
eventually chosen.

**No encoder is selected.** D-005 is OPEN and the descriptor count is
unmeasured.

---

## 6. Matched-block classical control — complete specification

### 6.1 Count correction

`Linear(6,5,bias=False) + Linear(5,6,bias=True)` = 30 + 36 = **66** —
confirmed exact. But **66 is the depth-4 block size.** At the D-029 default of
**depth 2 the quantum block has 30 parameters**, so the proposed 66-parameter
control would over-size the classical arm by 2.2×.

Exact matches per depth (`Linear(6,h,b₁) + Linear(h,6,b₂)`):

| depth | quantum params | exact classical match |
|---|---|---|
| 2 (default) | **30** | `Linear(6,2,bias=False) + Linear(2,6,bias=True)` |
| 3 | 48 | `Linear(6,4,bias=False) + Linear(4,6,bias=False)` |
| 4 | 66 | `Linear(6,5,bias=False) + Linear(5,6,bias=True)` |

Activations carry no parameters, so adding them does not change these counts.

### 6.2 Specification

| Item | Choice | Rationale |
|---|---|---|
| Block I/O | ℝ⁶ → ℝ⁶ | matches the quantum measurement vector |
| **Hidden activation** | **`tanh`** | without a nonlinearity the block collapses to a single rank-h *linear* map. The quantum block is strongly nonlinear in its parameters, so a linear control would be unfair and uninformative. `tanh` is preferred over ReLU because its range matches the quantum arm |
| **Output activation** | **`tanh`** | the quantum arm emits ⟨Z_q⟩ ∈ [−1,1] exactly. The control must share that range, or the shared readout sees different input scales and the comparison is confounded |
| Initialization | Xavier/Glorot uniform, zero bias | the quantum arm's `0.01·randn` is specific to rotation angles and has no classical analogue. Matching the *number* rather than the *distribution* would be arbitrary. **Known asymmetry — report it, and run an init-scale sensitivity check** |
| Readout | the **same** `Linear(6,1)` + bias, same init seed | shared, trained identically |
| Encoder | identical architecture and init seed per fold | shared, trained identically |
| Block learning rate | **5e-3**, the rate the quantum block receives | so the only difference is the block |
| Other training | same optimizer, schedule, batch size, batch order, early stopping, max epochs, Huber loss | one factor changed |
| Fold/seed pairing | identical Bemis-Murcko folds; for fold *f*, repeat *r*, both arms use seed H(f,r) for encoder init, readout init and shuffling | arms differ only in the block |
| Reporting | paired per-fold differences, paired test over folds, with the correlated-folds caveat | Phase 9 rule |

**Status: PROPOSED PROTOCOL. Not implemented, not validated.**

---

## 7. Architecture claims, narrowed

At the n = 6 operating point, with each contrast judged in its own BH family:

| depth | effect of omitting the final ring | evidence |
|---|---|---|
| **1** | **REDUCES** gradient variance | all 4 cells significant and below 1: small-angle 0.47 / 0.42, uniform 0.69 / 0.72 |
| **2** | **INCREASES** gradient variance | all 4 cells significant and above 1: small-angle 4.16 / 4.12, uniform 1.95 / 4.71 — **both schedules and both initializations** |
| **4** | schedule- and initialization-dependent | small-angle fixed-1 1.45 (higher), small-angle default 0.95 (ns), uniform fixed-1 1.07 (ns), uniform default 0.74 (lower) |
| **8** | no consistent effect | all 4 cells ns (0.92–1.15) |

**Depth 2 remains the provisional default**, now supported by both
initializations rather than uniform alone.

**The final ring must not be described as something to omit unconditionally.**
At depth 1 omitting it is actively harmful, and at depth 4 the result flips
with schedule and initialization.

Unchanged and restated:
- **D-023 remains OPEN.** No PennyLane numerical parity. `scripts/test_pennylane_parity.py` exits 77.
- **D-005 remains OPEN.** No ChEMBL data exists; sufficiency is not established.
- **D-022 remains ASSUMPTION** until the full architecture is trained end-to-end.

---

## 8. Phase 9B readiness

| Precondition | Status |
|---|---|
| Statistical scope unambiguous | **MET** — primary family designated, BH + BY across all three scopes, cross-checks match |
| Bootstrap evidence independently verified | **MET** — bit-exact from raw samples; pairing confirmed by regeneration |
| Correlation discrepancy resolved | **MET** — same statistic, different subsets; both preserved |
| Model-size risk documented | **MET** — four encoder options costed; option A flagged SEVERE for 150–300 compounds |
| Matched-block control fully specified | **MET** — with the depth-2 count correction |
| Execution instructions usable on the user's machine | **MET** — Windows PowerShell guide, `-I` error corrected, no phantom `git clone` |
| PennyLane numerical parity (D-023) | **OPEN — blocks modelling** |
| ChEMBL data sufficiency (D-005) | **OPEN — blocks modelling** |

**Decision: the audit and design preconditions for Phase 9B are COMPLETE.
Phase 9B cannot begin substantive work until the two OPEN gates clear, and
both are user-side environment tasks, not research tasks.**

The next action is not another audit. It is for the user to run
`docs/LOCAL_EXECUTION_GUIDE.md` on a networked Windows machine with Python 3.11
and return the parity output and the raw ChEMBL artifacts. A further
audit phase would add documentation without adding evidence.
