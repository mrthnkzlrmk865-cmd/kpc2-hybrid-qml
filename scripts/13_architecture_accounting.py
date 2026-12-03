"""
Phase 9A - hardware-connectivity inspection and end-to-end parameter accounting.

Part 1 enumerates the ACTUAL CNOT schedule of the candidate architecture so
that connectivity claims rest on the emitted gate list, not on prose.

Part 2 counts every trainable parameter in the proposed hybrid model, not
only the quantum block, and sets out two fair-comparison protocols.

Run:  python3 -I scripts/13_architecture_accounting.py
"""
from __future__ import annotations

import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from src.quantum.reference_circuit import ARCHITECTURES, ReferenceCircuit  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "reports" / "phase9a"
OUT.mkdir(parents=True, exist_ok=True)

# =========================================================================
print("=" * 78)
print("PART 1 - ACTUAL CNOT SCHEDULE OF THE CANDIDATE (architecture F)")
print("=" * 78)

n, L = 6, 4
F = ReferenceCircuit(n, L, **ARCHITECTURES["F_corr_range1_2p"])
print(f"n_qubits={n}  n_layers={L}  schedule={F.schedule_name}  "
      f"ranges={F.ranges}  entangle_final_layer={F.entangle_final_layer}")
print()
all_pairs, layer_gates = [], []
for l in range(L):
    last = (l == L - 1)
    if (not last) or F.entangle_final_layer:
        r = F.ranges[l]
        gates = [(q, (q + r) % n) for q in range(n)]
    else:
        gates = []
    layer_gates.append(gates)
    all_pairs.extend(gates)
    print(f"  layer {l}{' (FINAL)' if last else ''}: "
          f"{len(gates)} CNOTs  {gates if gates else '-- none --'}")

undirected = sorted({tuple(sorted(p)) for p in all_pairs})
wrap = [p for p in undirected if p == (0, n - 1)]
linear_ok = [p for p in undirected if abs(p[0] - p[1]) == 1]
print(f"\n  total CNOTs: {len(all_pairs)}  distinct undirected pairs: {len(undirected)}")
print(f"  pairs: {undirected}")
print(f"  nearest-neighbour on a LINEAR chain (|i-j|==1): {len(linear_ok)}/{len(undirected)}")
print(f"  wraparound edge present: {bool(wrap)}  -> {wrap}")
print()
print("  QUALIFICATION (corrects the wording in D-022):")
print("    The range-1 'ring' includes the wraparound CNOT(5 -> 0). The circuit")
print("    is nearest-neighbour on a RING topology only. On a linear chain it")
print("    is not: the wraparound spans distance n-1 and needs SWAPs. On IBM")
print("    heavy-hex it needs routing. 'Hardware-friendly' is therefore an")
print("    UNVERIFIED claim until a real backend coupling map is chosen and the")
print("    circuit transpiled. No backend is selected in this phase.")

# =========================================================================
print()
print("=" * 78)
print("PART 2 - END-TO-END PARAMETER ACCOUNTING")
print("=" * 78)

def linear(i, o, bias=True):
    return i * o + (o if bias else 0)

def quantum_params(n, L, two_param_final=True):
    return 3 * n * (L - 1) + (2 if two_param_final else 3) * n

ECFP_BITS = 2048
DESC_CANDIDATES = [0, 100, 200, 210]   # descriptor count is NOT yet measured
HID1, HID2 = 256, 64

print(f"\nProposed encoder (docs/PROJECT_PLAN.md): "
      f"Linear(d,{HID1}) -> Linear({HID1},{HID2}) -> Linear({HID2},n_qubits)")
print(f"Readout: Linear(n_qubits, 1) with bias")
print(f"Input width d = {ECFP_BITS} ECFP4 bits + D RDKit descriptors.")
print("D is NOT yet known: Phase 3 requires it be measured, not assumed.\n")

rows = []
for D in DESC_CANDIDATES:
    d = ECFP_BITS + D
    enc = linear(d, HID1) + linear(HID1, HID2) + linear(HID2, n)
    q = quantum_params(n, L)
    ro = linear(n, 1)
    tot = enc + q + ro
    rows.append(dict(D=D, d=d, encoder=enc, quantum=q, readout=ro, total=tot,
                     quantum_pct=100 * q / tot))

print(f"{'D':>5} {'d':>6} {'C encoder':>12} {'A quantum':>10} {'B readout':>10} "
      f"{'D total':>12} {'quantum %':>10}")
for r in rows:
    print(f"{r['D']:>5} {r['d']:>6} {r['encoder']:>12,} {r['quantum']:>10} "
          f"{r['readout']:>10} {r['total']:>12,} {r['quantum_pct']:>9.4f}%")

ref = next(r for r in rows if r["D"] == 200)
print(f"\n  At D=200 (illustrative only): the quantum block is {ref['quantum']} of "
      f"{ref['total']:,} trainable\n  parameters = {ref['quantum_pct']:.4f}%. The "
      f"classical encoder holds {100*ref['encoder']/ref['total']:.2f}%.")
print()
print("  CONSEQUENCE - this is the central methodological finding of Phase 9A:")
print("    '66 parameters' is the QUANTUM BLOCK only. It must never be presented")
print("    as the hybrid model's parameter count. Replacing the quantum block")
print(f"    with a classical block of equal size changes the end-to-end total by")
print(f"    about {ref['quantum_pct']:.3f}% -- far below any plausible effect size.")

# -- quantum-block sizes across the candidate grid ------------------------
print()
print("  Quantum-block size across the candidate grid (2-param final layer):")
print(f"    {'n':>3} {'L=2':>6} {'L=3':>6} {'L=4':>6}")
for nq in (4, 6):
    print(f"    {nq:>3} " + " ".join(f"{quantum_params(nq, LL):>6}" for LL in (2, 3, 4)))

# -- comparison protocols --------------------------------------------------
print()
print("=" * 78)
print("PART 3 - TWO FAIR-COMPARISON PROTOCOLS")
print("=" * 78)
# The quantum block maps R^n -> R^n (the z vector), after which the SHARED
# readout Linear(n,1) applies. A fair classical replacement must therefore
# also map R^n -> R^n. Search widths/bias settings for an EXACT match.
TARGET = quantum_params(n, L)
exact = []
for h in range(1, 40):
    for b1 in (False, True):
        for b2 in (False, True):
            c = linear(n, h, b1) + linear(h, n, b2)
            if c == TARGET:
                exact.append((h, b1, b2, c))
alt_desc = (f"Linear({n},{exact[0][0]},bias={exact[0][1]}) + "
            f"Linear({exact[0][0]},{n},bias={exact[0][2]}) = {exact[0][3]}"
            if exact else "no exact match found; nearest widths bracket the target")
print(f"""
PROTOCOL 1 - END-TO-END PARAMETER MATCHING
  Match total trainable parameters of the complete hybrid model against a
  complete classical model.
  Advantage : answers the question a reviewer actually asks -- 'is the whole
              model better for its size?'
  Limitation: at D~200 the encoder is {100*ref['encoder']/ref['total']:.3f}% of the budget, so the
              quantum block is {ref['quantum_pct']:.3f}% of what is being matched. Any
              difference is overwhelmingly attributable to the encoder, and the
              protocol has almost no power to detect a quantum-block effect.
              It also permits a confound: a classical model may reallocate its
              budget to a larger encoder.

PROTOCOL 2 - MATCHED-BLOCK COMPARISON  [RECOMMENDED AS PRIMARY]
  Freeze the SAME encoder and the SAME readout for both arms. Replace only
  the quantum block with a classical block of matched trainable parameter
  count ({TARGET} parameters at n=6, depth=4). The quantum block maps R^6 -> R^6,
  so the classical replacement must too. Exact matches exist:
    {alt_desc}
  (found by search over hidden width and bias flags; no rounding needed)
  Advantage : isolates the quantum block, which is the project's actual
              research question. Identical inputs, identical readout,
              identical folds, one factor changed.
  Limitation: does not answer whether the whole hybrid model beats a
              well-tuned classical QSAR model. It is a mechanism experiment,
              not a benchmark.

RECOMMENDATION
  PRIMARY     : Protocol 2 (matched-block). It is the only one of the two with
                meaningful power to address the hypothesis in D-015.
  SUPPLEMENTARY: Protocol 1, reported against the strong classical baselines
                (Random Forest / LightGBM on the same features and folds),
                framed as 'is the whole pipeline competitive?' rather than as
                evidence about the quantum block.
  Both must use the identical scaffold folds required by Phase 4.
""")

(OUT / "parameter_accounting.json").write_text(json.dumps({
    "candidate": F.describe(),
    "cnot_schedule_by_layer": [[list(g) for g in gl] for gl in layer_gates],
    "distinct_undirected_pairs": [list(p) for p in undirected],
    "wraparound_edge_present": bool(wrap),
    "nearest_neighbour_on_linear_chain": False,
    "hardware_compatibility": "UNVERIFIED - no backend selected, no transpilation",
    "encoder_spec": {"ecfp_bits": ECFP_BITS, "hidden": [HID1, HID2],
                     "descriptor_count": "NOT MEASURED (Phase 3)"},
    "accounting": rows,
    "recommended_primary_protocol": "matched-block",
    "matched_classical_block_exact": [
        {"hidden": h, "bias_in": b1, "bias_out": b2, "params": c}
        for (h, b1, b2, c) in exact],
}, indent=2))
print(f"wrote reports/phase9a/parameter_accounting.json")
