"""
Phase 9A.1 - sample-size-aware architecture audit and matched-block spec.

Counts only. No model is built, trained, or selected here: the encoder cannot
be chosen before real compound counts (D-005) and the Phase 3 feature
definition exist.

Run:  python3 -I scripts/16_small_data_budget.py
"""
from __future__ import annotations

import json
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "reports/phase9a"
OUT.mkdir(parents=True, exist_ok=True)

ECFP = 2048
DS = [0, 100, 200, 210]
NQ = 6
QUANTUM = {2: 3 * NQ * 1 + 2 * NQ, 3: 3 * NQ * 2 + 2 * NQ, 4: 3 * NQ * 3 + 2 * NQ}
READOUT = NQ * 1 + 1                      # Linear(6,1) with bias


def lin(i, o, bias=True):
    return i * o + (o if bias else 0)


ENCODERS = {
    "A_existing_d_256_64_6": lambda d: lin(d, 256) + lin(256, 64) + lin(64, NQ),
    "B_compact_d_16_6":      lambda d: lin(d, 16) + lin(16, NQ),
    "C_direct_d_6":          lambda d: lin(d, NQ),
    "D_foldlocal_PCA_6":     lambda d: 0,
}
NOTES = {
    "A_existing_d_256_64_6": "current PROJECT_PLAN spec",
    "B_compact_d_16_6":      "single hidden layer, width 16",
    "C_direct_d_6":          "linear projection, no hidden layer",
    "D_foldlocal_PCA_6":     "PCA fitted per training fold; projection is NOT "
                             "a model parameter",
}

print("=" * 86)
print("ITEM 5 - SAMPLE-SIZE-AWARE PARAMETER BUDGET  (n=6 qubits, depth 2 default)")
print("=" * 86)
print(f"quantum block: depth2={QUANTUM[2]}  depth3={QUANTUM[3]}  depth4={QUANTUM[4]}"
      f"   |   readout Linear(6,1)+bias = {READOUT}")
print(f"input width d = {ECFP} ECFP4 bits + D descriptors (D NOT yet measured)\n")

rows = []
for enc_name, fn in ENCODERS.items():
    print(f"--- {enc_name}  ({NOTES[enc_name]})")
    print(f"    {'D':>4} {'d':>6} {'encoder':>12} {'+quantum(L=2)':>14} "
          f"{'+readout':>9} {'TOTAL':>12} {'params/cmpd @150':>17} {'@300':>9}")
    for D in DS:
        d = ECFP + D
        e = fn(d)
        tot = e + QUANTUM[2] + READOUT
        rows.append(dict(encoder=enc_name, D=D, d=d, encoder_params=e,
                         quantum=QUANTUM[2], readout=READOUT, total=tot,
                         per_cmpd_150=tot / 150, per_cmpd_300=tot / 300))
        print(f"    {D:>4} {d:>6} {e:>12,} {QUANTUM[2]:>14} {READOUT:>9} "
              f"{tot:>12,} {tot/150:>17,.0f} {tot/300:>9,.0f}")
    print()

print("=" * 86)
print("OVERFITTING RISK IN A 150-300 COMPOUND REGIME")
print("=" * 86)
ref = {r["encoder"]: r for r in rows if r["D"] == 200}
print(f"{'encoder':26s} {'total @D=200':>13} {'params per compound (n=150)':>29} {'risk':>22}")
risk = {
    "A_existing_d_256_64_6": "SEVERE - ~3,900x more parameters than compounds",
    "B_compact_d_16_6":      "HIGH - ~240x more parameters than compounds",
    "C_direct_d_6":          "HIGH - ~90x more parameters than compounds",
    "D_foldlocal_PCA_6":     "LOW - no trainable encoder parameters at all",
}
for k, r in ref.items():
    print(f"{k:26s} {r['total']:>13,} {r['per_cmpd_150']:>29,.0f} {risk[k]:>22}")

print(f"""
Qualitative assessment (NOT a selection - D-005 is still OPEN):

A  d->256->64->6     {ref['A_existing_d_256_64_6']['total']:,} trainable parameters.
   Fitted on training folds only, but that does not rescue it: with 150-300
   compounds this is a textbook over-parameterized regime. Heavy regularization
   (dropout is already specified), early stopping and a scaffold split mitigate
   but do not eliminate the risk. Comparison integrity: the quantum block is
   {100*QUANTUM[2]/ref['A_existing_d_256_64_6']['total']:.4f}% of the model, so an end-to-end comparison says almost
   nothing about it (D-027).

B  d->16->6          {ref['B_compact_d_16_6']['total']:,} trainable parameters.
   ~16x smaller than A. Still large relative to 150-300 compounds, but the
   encoder no longer dwarfs everything. Quantum share rises to
   {100*QUANTUM[2]/ref['B_compact_d_16_6']['total']:.3f}%.

C  d->6              {ref['C_direct_d_6']['total']:,} trainable parameters.
   A linear projection. Lowest-variance trainable option; cannot learn feature
   interactions before the quantum block, which is arguably a FEATURE for this
   project: it leaves nonlinear mixing to the block under test.
   Quantum share {100*QUANTUM[2]/ref['C_direct_d_6']['total']:.3f}%.

D  fold-local PCA->6  0 trainable encoder parameters.
   PCA is fitted on each training fold only and applied to that fold's
   validation/test data, so it introduces no model parameters and no leakage
   provided it is refitted inside every fold. Total trainable model size
   becomes {QUANTUM[2] + READOUT} (quantum {QUANTUM[2]} + readout {READOUT}), which is
   appropriate for 150-300 compounds and makes the quantum block
   {100*QUANTUM[2]/(QUANTUM[2]+READOUT):.1f}% of the trainable budget.
   Caveat: PCA is unsupervised and variance-preserving, which Phase 7 (D-ablation
   C) predicted would be weaker than a task-optimized bottleneck. It also
   changes the research question from "does the quantum block help inside a
   learned pipeline" to "does it help on fixed projected features".

COMPARISON INTEGRITY: options C and D preserve a meaningful quantum-vs-classical
contrast because the block under test is a large fraction of what is trained.
Option A does not. This is an argument for reporting the matched-block protocol
(D-028) as PRIMARY regardless of which encoder is eventually chosen.

NOT A DECISION. The encoder cannot be selected before D-005 yields real counts
and Phase 3 fixes the feature definition (the descriptor count D is unmeasured).
""")

# =========================================================================
print("=" * 86)
print("ITEM 6 - MATCHED-BLOCK CLASSICAL CONTROL, COMPLETE SPECIFICATION")
print("=" * 86)
a = lin(NQ, 5, bias=False)
b = lin(5, NQ, bias=True)
print(f"  Linear(6,5,bias=False) = {a}")
print(f"  Linear(5,6,bias=True)  = {b}")
print(f"  TOTAL                  = {a+b}   (quantum block at depth 4 = {QUANTUM[4]}) "
      f"-> {'EXACT MATCH' if a+b == QUANTUM[4] else 'MISMATCH'}")
print(f"  NOTE: activations carry no parameters, so the count is unchanged by them.")
print(f"  At the DEPTH-2 default the quantum block is {QUANTUM[2]}, so the matched")
print(f"  block must be re-sized for depth 2; see the search below.")

print("\n  Exact matches for each candidate depth (Linear(6,h,b1) + Linear(h,6,b2)):")
for L, target in QUANTUM.items():
    found = [(h, b1, b2) for h in range(1, 40) for b1 in (False, True)
             for b2 in (False, True) if lin(NQ, h, b1) + lin(h, NQ, b2) == target]
    print(f"    depth {L}  target {target:>3}: "
          f"{found if found else 'no exact match; nearest widths bracket it'}")

spec = {
    "purpose": "isolate the quantum block; one factor changed",
    "block_io": "R^6 -> R^6, matching the quantum block's measurement vector",
    "hidden_activation": "tanh",
    "hidden_activation_rationale":
        "Without a nonlinearity, Linear(6,h)+Linear(h,6) collapses to a single "
        "rank-h linear map. The quantum block is strongly nonlinear in its "
        "parameters, so a purely linear control would be an unfair and "
        "uninformative comparison. tanh is chosen over ReLU because its "
        "output range matches the quantum arm.",
    "output_activation": "tanh",
    "output_activation_rationale":
        "The quantum arm emits <Z_q> in [-1,1] exactly. The classical block "
        "must share that range so the downstream Linear(6,1) readout sees "
        "inputs on the same scale; otherwise the readout's effective learning "
        "rate differs between arms and the comparison is confounded.",
    "initialization": "Xavier/Glorot uniform on both Linear layers, bias zero",
    "initialization_rationale":
        "The quantum arm uses 0.01*randn, which is specific to rotation angles "
        "and has no classical analogue. Matching the NUMBER rather than the "
        "DISTRIBUTION would be arbitrary. Glorot is the standard default for "
        "tanh layers. This asymmetry must be stated as a known limitation, and "
        "an initialization-scale sensitivity check should accompany the result.",
    "shared_readout": "YES - the identical Linear(6,1) with bias, same init seed",
    "shared_encoder": "YES - identical architecture, identical init seed per fold",
    "training_identical": "same optimizer, LR schedule, batch size, batch order, "
                          "early-stopping criterion, max epochs, loss (Huber)",
    "separate_lr_note": "The hybrid arm uses separate classical (1e-3) and "
                        "quantum (5e-3) learning rates. The classical control's "
                        "block should get the SAME 5e-3 that the quantum block "
                        "receives, so the only difference is the block itself.",
    "fold_and_seed_pairing":
        "Identical Bemis-Murcko scaffold folds (Phase 4) for both arms. For "
        "fold f and repeat r, both arms use seed H(f, r): the same encoder "
        "init, the same readout init, the same shuffling order. Arms differ "
        "only in the block and its own parameter init.",
    "reporting": "paired per-fold differences with a paired test over folds, "
                 "acknowledging that CV folds are correlated (Phase 9 rule).",
    "status": "PROPOSED PROTOCOL - not a validated experiment",
}
print("\n  Specification:")
for k, v in spec.items():
    print(f"    {k}: {v}")

(OUT / "small_data_budget.json").write_text(json.dumps(
    {"quantum_block": QUANTUM, "readout": READOUT, "ecfp_bits": ECFP,
     "descriptor_count_status": "NOT MEASURED (Phase 3)",
     "encoder_options": rows, "overfitting_assessment": risk,
     "matched_block_spec": spec,
     "matched_block_exact_counts": {
         str(L): [[h, b1, b2] for h in range(1, 40) for b1 in (False, True)
                  for b2 in (False, True)
                  if lin(NQ, h, b1) + lin(h, NQ, b2) == t]
         for L, t in QUANTUM.items()},
     "status": "AUDIT ONLY - no encoder selected, nothing implemented"},
    indent=2))
print(f"\nwrote reports/phase9a/small_data_budget.json")
