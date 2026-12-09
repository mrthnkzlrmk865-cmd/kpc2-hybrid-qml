"""
Mocked wrapper-contract test for src/preprocess/standardize.standardize_frame().

standardize_frame() is a thin DataFrame wrapper: it calls _require_rdkit(), then
standardize_smiles() once per value of `smiles_col`, and writes the nine fields
of each StandardizationResult into new columns of a copy of the input. This
script tests ONLY that wrapper, with both dependencies replaced for the test
scope via unittest.mock.patch.object:

- standardize._require_rdkit   -> a no-op
- standardize.standardize_smiles -> a deterministic stub that returns real
  StandardizationResult instances looked up from a fixed synthetic table and
  records every call (value and keyword arguments)

While patched, the module-level RDKit names (Chem, Descriptors, MurckoScaffold,
rdMolStandardize) are replaced by tripwire objects that record and fail on any
attribute access or call, so the test proves no RDKit name is touched, whether
or not RDKit is installed. Inputs and results are opaque placeholders
(SYN-STRUCT-*, SYN-STD-*, SYN-SCAF-*); no molecular structure is used.

WHAT THIS ESTABLISHES: the wrapper's column mapping (all nine documented output
fields, for successful and failed results), that original input columns and the
input frame are left unchanged, row alignment under non-contiguous and duplicate
index labels, one standardizer call per row in row order, `smiles_col`
selection, keyword-argument forwarding, the empty-frame and missing-column
behaviour, and that no RDKit name is accessed on this path. It also covers the
output-column collision guard: an input that already has any of the nine output
columns raises ValueError naming every colliding column in output order, before
the RDKit gate and before any standardizer call, with no output and the input
unchanged; inputs without collisions keep the normal path.

WHAT THIS DOES NOT ESTABLISH: anything about RDKit, SMILES parsing or chemistry;
canonical SMILES, stereochemistry, tautomer handling, molecular weight or
scaffold calculation (standardize_smiles itself is never executed); output
dtypes (not asserted); any production integration of standardize_frame (T7h
stays SPEC_ONLY / NOT CONFIRMED); nothing about D-005, Phase 2 or Phase 6.

Run:  python3 -I -B scripts/test_standardize_frame_contract.py
"""
import ast
import math
import pathlib
import re
import sys
from unittest import mock

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.preprocess import standardize  # noqa: E402
from src.preprocess.standardize import StandardizationResult  # noqa: E402

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""))


OUTPUT_COLUMNS = ["std_smiles", "std_smiles_no_stereo", "scaffold", "std_mw", "std_n_fragments",
                  "std_had_charge", "std_tautomer_changed", "std_ok", "std_failure_reason"]
# output column -> StandardizationResult attribute
FIELD_OF = {"std_smiles": "std_smiles", "std_smiles_no_stereo": "std_smiles_no_stereo",
            "scaffold": "scaffold", "std_mw": "mw", "std_n_fragments": "n_fragments",
            "std_had_charge": "had_charge", "std_tautomer_changed": "tautomer_changed",
            "std_ok": "ok", "std_failure_reason": "failure_reason"}
RDKIT_NAMES = ("Chem", "Descriptors", "MurckoScaffold", "rdMolStandardize")

# Fixed synthetic results, keyed by input placeholder. Every field differs per entry so a
# misaligned row or a swapped column would show.
TABLE = {
    "SYN-STRUCT-A": StandardizationResult(True, "SYN-STD-A", "SYN-STD-NS-A", "SYN-SCAF-1",
                                          101.5, 1, False, False),
    "SYN-STRUCT-B": StandardizationResult(True, "SYN-STD-B", "SYN-STD-NS-B", "SYN-SCAF-2",
                                          202.25, 2, True, False),
    "SYN-STRUCT-C": StandardizationResult(True, "SYN-STD-C", "SYN-STD-NS-C", "SYN-SCAF-1",
                                          303.0, 3, False, True),
    "SYN-STRUCT-FAIL-1": StandardizationResult(False, failure_reason="SYN-failure-parse"),
    "SYN-STRUCT-FAIL-2": StandardizationResult(False, failure_reason="SYN-failure-no-carbon"),
}
UNKNOWN = StandardizationResult(False, failure_reason="SYN-not-in-table")

calls = []      # (value, kwargs) per stub call
returned = []   # the StandardizationResult object returned per call
rdkit_hits = []


def stub_standardize_smiles(smiles, **kwargs):
    """Deterministic stand-in: table lookup only. No chemistry, no RDKit."""
    calls.append((smiles, dict(kwargs)))
    res = TABLE.get(smiles, UNKNOWN) if isinstance(smiles, str) else UNKNOWN
    returned.append(res)
    return res


class Tripwire:
    """Replaces an RDKit module name; any use is recorded and fails loudly."""

    def __init__(self, name):
        object.__setattr__(self, "_name", name)

    def __getattr__(self, attr):
        rdkit_hits.append(f"{self._name}.{attr}")
        raise AssertionError(f"RDKit name used in mocked test: {self._name}.{attr}")

    def __call__(self, *a, **k):
        rdkit_hits.append(f"{self._name}()")
        raise AssertionError(f"RDKit name called in mocked test: {self._name}")


def run(df, **kwargs):
    """standardize_frame under the mocks. Returns (output or None, exception or None, calls)."""
    calls.clear()
    returned.clear()
    patches = [mock.patch.object(standardize, "_require_rdkit", lambda: None),
               mock.patch.object(standardize, "standardize_smiles", stub_standardize_smiles)]
    patches += [mock.patch.object(standardize, n, Tripwire(n), create=True) for n in RDKIT_NAMES]
    out, err = None, None
    for p in patches:
        p.start()
    try:
        out = standardize.standardize_frame(df, **kwargs)
    except Exception as e:  # noqa: BLE001
        err = e
    finally:
        for p in reversed(patches):
            p.stop()
    return out, err, list(calls)


def same(a, b):
    """Equality that treats any two missing values (None/NaN) as equal."""
    a_missing = a is None or (isinstance(a, float) and math.isnan(a))
    b_missing = b is None or (isinstance(b, float) and math.isnan(b))
    return a_missing and b_missing if (a_missing or b_missing) else a == b


def snapshot(frame):
    return (list(frame.columns), list(frame.dtypes), list(frame.index), frame.copy(deep=True),
            {c: [id(v) for v in frame[c]] for c in frame.columns if frame[c].dtype == object})


def unchanged(frame, snap):
    cols, dtypes, index, copy, ids = snap
    return (list(frame.columns) == cols and list(frame.dtypes) == dtypes
            and list(frame.index) == index and frame.equals(copy)
            and {c: [id(v) for v in frame[c]] for c in ids} == ids)


# -- main case: success + failure rows, non-contiguous and duplicate labels ---------
inputs = ["SYN-STRUCT-B", "SYN-STRUCT-FAIL-1", "SYN-STRUCT-A", "SYN-STRUCT-C",
          "SYN-STRUCT-FAIL-2", "SYN-STRUCT-A"]
df = pd.DataFrame({
    "SYN-id": [f"SYN-record-{i}" for i in range(len(inputs))],
    "canonical_smiles": inputs,
    "SYN-value": [1.5, 2.5, None, 4.0, 5.5, 6.0],
    "SYN-flag": [True, False, True, True, False, True],
}, index=[40, 7, 7, 13, 40, 2])  # non-contiguous, with duplicate labels 40 and 7
snap = snapshot(df)
out, err, got_calls = run(df)

check("main: no error", err is None, f"{err!r}")
check("10. output has all nine documented standardization fields, appended after the input columns",
      out is not None and list(out.columns) == list(df.columns) + OUTPUT_COLUMNS,
      f"{list(out.columns) if out is not None else None}")
check("5. stub called exactly once per row, in row order, with each row's value",
      [v for v, _ in got_calls] == inputs, f"{[v for v, _ in got_calls]}")
check("1. successful results: every output field equals the StandardizationResult field",
      all(same(out[col].iloc[pos], getattr(returned[pos], FIELD_OF[col]))
          for pos in range(len(inputs)) if returned[pos].ok for col in OUTPUT_COLUMNS))
check("1. successful results: values by row (std_smiles, scaffold, std_mw, std_n_fragments)",
      [out[c].iloc[2] for c in ("std_smiles", "scaffold", "std_mw", "std_n_fragments")]
      == ["SYN-STD-A", "SYN-SCAF-1", 101.5, 1]
      and [out[c].iloc[0] for c in ("std_smiles", "std_had_charge", "std_tautomer_changed")]
      == ["SYN-STD-B", True, False],
      f"row 2: {[out[c].iloc[2] for c in ('std_smiles', 'scaffold', 'std_mw', 'std_n_fragments')]}")
fail_pos = [pos for pos in range(len(inputs)) if not returned[pos].ok]
check("2. failed results keep std_ok=False and their std_failure_reason",
      fail_pos == [1, 4] and [bool(out["std_ok"].iloc[p]) for p in fail_pos] == [False, False]
      and [out["std_failure_reason"].iloc[p] for p in fail_pos]
      == ["SYN-failure-parse", "SYN-failure-no-carbon"])
check("2. failed results: every other output field is missing (None, or NaN in numeric columns)",
      all(pd.isna(out[c].iloc[p]) for p in fail_pos for c in OUTPUT_COLUMNS
          if c not in ("std_ok", "std_failure_reason")))
check("2. successful rows have std_ok=True and no failure reason",
      all(bool(out["std_ok"].iloc[p]) and out["std_failure_reason"].iloc[p] is None
          for p in range(len(inputs)) if p not in fail_pos))
check("3. original input columns and values are unchanged in the output",
      out[list(df.columns)].equals(df) and list(out[list(df.columns)].dtypes) == list(df.dtypes))
check("3. the input frame itself is not modified (columns, dtypes, index, values, cell identity)",
      unchanged(df, snap))
check("4. index labels preserved exactly, including duplicates and non-contiguous order",
      list(out.index) == [40, 7, 7, 13, 40, 2], f"{list(out.index)}")
check("4. row alignment: each row's outputs belong to its own input value (by position, under "
      "duplicate labels)",
      all(out["std_smiles"].iloc[p] == TABLE[v].std_smiles if TABLE[v].ok
          else out["std_failure_reason"].iloc[p] == TABLE[v].failure_reason
          for p, v in enumerate(inputs))
      and list(out["SYN-id"]) == list(df["SYN-id"]))
check("4. duplicate input value (SYN-STRUCT-A at positions 2 and 5) is standardized per row",
      out["std_smiles"].iloc[2] == out["std_smiles"].iloc[5] == "SYN-STD-A"
      and [v for v, _ in got_calls].count("SYN-STRUCT-A") == 2)
check("7. without extra arguments the stub receives no keyword arguments",
      all(kw == {} for _, kw in got_calls))
check("no RDKit name touched in the main case", rdkit_hits == [], f"{rdkit_hits}")

# -- 6. custom smiles_col --------------------------------------------------------------
df6 = pd.DataFrame({"canonical_smiles": ["SYN-STRUCT-FAIL-1", "SYN-STRUCT-FAIL-2"],
                    "SYN-custom-structure": ["SYN-STRUCT-C", "SYN-STRUCT-B"]})
out6, err6, calls6 = run(df6, smiles_col="SYN-custom-structure")
check("6. smiles_col selects the custom column: stub sees its values, not canonical_smiles",
      err6 is None and [v for v, _ in calls6] == ["SYN-STRUCT-C", "SYN-STRUCT-B"]
      and list(out6["std_smiles"]) == ["SYN-STD-C", "SYN-STD-B"]
      and list(out6["std_ok"]) == [True, True], f"{[v for v, _ in calls6]}")
check("6. smiles_col is not forwarded to the standardizer",
      all("smiles_col" not in kw for _, kw in calls6))

# -- 7. keyword forwarding -------------------------------------------------------------
sentinel = object()
df7 = pd.DataFrame({"canonical_smiles": ["SYN-STRUCT-A", "SYN-STRUCT-B"]})
out7, err7, calls7 = run(df7, canonical_tautomer=False, SYN_option=sentinel)
check("7. extra keyword arguments forwarded unchanged to every standardizer call",
      err7 is None and len(calls7) == 2
      and all(set(kw) == {"canonical_tautomer", "SYN_option"} and kw["canonical_tautomer"] is False
              and kw["SYN_option"] is sentinel for _, kw in calls7),
      f"{[sorted(kw) for _, kw in calls7]}")

# -- 8. empty frame --------------------------------------------------------------------
df8 = pd.DataFrame({"canonical_smiles": pd.Series([], dtype=object),
                    "SYN-value": pd.Series([], dtype="float64")})
out8, err8, calls8 = run(df8)
check("8. empty frame: zero rows, input columns plus the nine output fields, zero standardizer calls",
      err8 is None and len(out8) == 0 and list(out8.columns) == list(df8.columns) + OUTPUT_COLUMNS
      and calls8 == [], f"{list(out8.columns) if out8 is not None else err8}")

# -- 9. missing smiles_col ---------------------------------------------------------------
df9 = pd.DataFrame({"SYN-other": ["SYN-STRUCT-A"]})
snap9 = snapshot(df9)
out9, err9, calls9 = run(df9)
check("9. missing smiles_col: KeyError naming the column, no output, zero standardizer calls",
      out9 is None and type(err9) is KeyError and "canonical_smiles" in str(err9) and calls9 == [],
      f"{type(err9).__name__}: {err9}")
out9b, err9b, calls9b = run(df9, smiles_col="SYN-absent-column")
check("9. missing custom smiles_col: KeyError naming that column, zero standardizer calls",
      type(err9b) is KeyError and "SYN-absent-column" in str(err9b) and calls9b == [])
check("9. the input frame is unchanged after the failed call", unchanged(df9, snap9))

# -- output-column collisions ------------------------------------------------------------
# An input that already has a standardization output column must be rejected, not
# overwritten. The guard must run before the RDKit gate and before any standardizer
# call. Sentinels are opaque; no structure is involved.
gate_calls = []


def run_guarded(df, *, real_gate=False, **kwargs):
    """Like run(), but the RDKit gate is a recording no-op (or, with real_gate=True, the
    module's own _require_rdkit, left unpatched)."""
    calls.clear()
    returned.clear()
    gate_calls.clear()
    patches = [mock.patch.object(standardize, "standardize_smiles", stub_standardize_smiles)]
    if not real_gate:
        patches.append(mock.patch.object(standardize, "_require_rdkit",
                                         lambda: gate_calls.append("gate")))
    patches += [mock.patch.object(standardize, n, Tripwire(n), create=True) for n in RDKIT_NAMES]
    out, err = None, None
    for p in patches:
        p.start()
    try:
        out = standardize.standardize_frame(df, **kwargs)
    except Exception as e:  # noqa: BLE001
        err = e
    finally:
        for p in reversed(patches):
            p.stop()
    return out, err, list(calls), list(gate_calls)


COLLISION_MSG = re.compile(r"input already has standardization output column\(s\) (\[[^\]]*\]);")


def listed(err):
    m = COLLISION_MSG.search(str(err)) if err is not None else None
    return ast.literal_eval(m.group(1)) if m else None


def expected_message(cols):
    return (f"standardize_frame: input already has standardization output column(s) {cols}; "
            f"refusing to overwrite them. Rename or drop them before standardizing. "
            f"Output columns are {OUTPUT_COLUMNS}.")


check("collision: STANDARDIZATION_OUTPUT_COLUMNS is exactly the nine documented fields, in order",
      standardize.STANDARDIZATION_OUTPUT_COLUMNS == tuple(OUTPUT_COLUMNS),
      f"{standardize.STANDARDIZATION_OUTPUT_COLUMNS}")

# 1. single collision on "scaffold", holding an opaque sentinel object
SENTINEL = object()
dfc1 = pd.DataFrame({"canonical_smiles": ["SYN-STRUCT-A", "SYN-STRUCT-B"],
                     "scaffold": [SENTINEL, "SYN-PRE-SCAFFOLD-SENTINEL"],  # list: no realignment
                     "SYN-value": [1.0, 2.0]}, index=[9, 3])
snapc1 = snapshot(dfc1)
outc1, errc1, callsc1, gatec1 = run_guarded(dfc1)
check("collision 1: existing 'scaffold' column -> ValueError naming exactly ['scaffold']",
      type(errc1) is ValueError and listed(errc1) == ["scaffold"]
      and str(errc1) == expected_message(["scaffold"]), f"{type(errc1).__name__}: {errc1}")
check("collision 1: no output frame returned", outc1 is None)
check("collision 1: zero standardizer calls and the RDKit gate is never reached (guard runs first)",
      callsc1 == [] and gatec1 == [], f"calls {callsc1}, gate {gatec1}")
check("collision 1: input unchanged after the exception (values, columns, index, dtypes, "
      "sentinel identity)",
      unchanged(dfc1, snapc1) and dfc1["scaffold"].iloc[0] is SENTINEL
      and dfc1["scaffold"].iloc[1] == "SYN-PRE-SCAFFOLD-SENTINEL")

# 2. several collisions, given in a scrambled frame order -> canonical order in the message
dfc2 = pd.DataFrame({"std_failure_reason": ["SYN-PRE-1"], "canonical_smiles": ["SYN-STRUCT-A"],
                     "std_ok": ["SYN-PRE-2"], "scaffold": ["SYN-PRE-3"], "std_smiles": ["SYN-PRE-4"]})
snapc2 = snapshot(dfc2)
want2 = ["std_smiles", "scaffold", "std_ok", "std_failure_reason"]
outc2, errc2, callsc2, gatec2 = run_guarded(dfc2)
check("collision 2: four collisions -> complete, exact message, columns in canonical output order",
      type(errc2) is ValueError and listed(errc2) == want2 and str(errc2) == expected_message(want2),
      f"{errc2}")
check("collision 2: no output, zero standardizer calls, gate not reached, input unchanged",
      outc2 is None and callsc2 == [] and gatec2 == [] and unchanged(dfc2, snapc2))
msgs = set()
for cols in (list(dfc2.columns), list(reversed(dfc2.columns)),
             sorted(dfc2.columns), ["canonical_smiles", "std_ok", "std_smiles", "std_failure_reason",
                                    "scaffold"]):
    _, e, _, _ = run_guarded(dfc2[cols])
    msgs.add(str(e))
check("collision 2: message is identical for every input column order (deterministic)",
      msgs == {expected_message(want2)}, f"{len(msgs)} distinct message(s)")

dfc_all = pd.DataFrame({c: ["SYN-PRE"] for c in reversed(OUTPUT_COLUMNS)}
                       | {"canonical_smiles": ["SYN-STRUCT-A"]})
_, errc_all, callsc_all, gatec_all = run_guarded(dfc_all)
check("collision: all nine output columns present -> all nine listed, in canonical order",
      type(errc_all) is ValueError and listed(errc_all) == OUTPUT_COLUMNS
      and callsc_all == [] and gatec_all == [])
dfc_empty = pd.DataFrame({"canonical_smiles": pd.Series([], dtype=object),
                          "std_mw": pd.Series([], dtype="float64")})
_, errc_e, callsc_e, gatec_e = run_guarded(dfc_empty)
check("collision: also rejected for a zero-row frame",
      type(errc_e) is ValueError and listed(errc_e) == ["std_mw"] and callsc_e == [] and gatec_e == [])
dfc_sc = pd.DataFrame({"std_smiles": ["SYN-STRUCT-A"]})
_, errc_sc, callsc_sc, gatec_sc = run_guarded(dfc_sc, smiles_col="std_smiles")
check("collision: smiles_col that is itself an output name is rejected, not overwritten",
      type(errc_sc) is ValueError and listed(errc_sc) == ["std_smiles"] and callsc_sc == [])

# guard precedes the real RDKit gate: with _require_rdkit unpatched, a collision is still a
# ValueError (where RDKit is absent, reaching the gate would raise ImportError instead)
_, errc_g, callsc_g, _ = run_guarded(dfc1, real_gate=True)
check("collision: with the real, unpatched RDKit gate the collision ValueError is raised "
      "(not ImportError), with zero standardizer calls",
      type(errc_g) is ValueError and listed(errc_g) == ["scaffold"] and callsc_g == [],
      f"{type(errc_g).__name__}; rdkit available: {standardize._HAVE_RDKIT}")

# 6. no collision -> unchanged successful path; matching is exact, so look-alike names pass
dfn = pd.DataFrame({"canonical_smiles": ["SYN-STRUCT-A", "SYN-STRUCT-FAIL-1"],
                    "Scaffold": ["SYN-PRE-1", "SYN-PRE-2"], "scaffold ": ["SYN-PRE-3", "SYN-PRE-4"],
                    "std_smiles_original": ["SYN-PRE-5", "SYN-PRE-6"]}, index=[5, 5])
snapn = snapshot(dfn)
outn, errn, callsn, gaten = run_guarded(dfn)
check("no collision (look-alike names 'Scaffold', 'scaffold ', 'std_smiles_original'): successful "
      "path, gate reached once, one call per row",
      errn is None and gaten == ["gate"] and [v for v, _ in callsn] == list(dfn["canonical_smiles"]),
      f"{errn!r}")
check("no collision: output = input columns unchanged + the nine output fields, values mapped",
      list(outn.columns) == list(dfn.columns) + OUTPUT_COLUMNS
      and outn[list(dfn.columns)].equals(dfn) and list(outn.index) == [5, 5]
      and list(outn["scaffold"]) == ["SYN-SCAF-1", None]
      and list(outn["std_ok"]) == [True, False]
      and list(outn["std_failure_reason"]) == [None, "SYN-failure-parse"]
      and unchanged(dfn, snapn))

# -- mock scope ------------------------------------------------------------------------
check("no RDKit name (Chem, Descriptors, MurckoScaffold, rdMolStandardize) touched in any case",
      rdkit_hits == [], f"{rdkit_hits}")
check("patches removed: real _require_rdkit and standardize_smiles restored, tripwires gone",
      standardize.standardize_smiles is not stub_standardize_smiles
      and standardize.standardize_smiles.__module__ == standardize.__name__
      and standardize._require_rdkit.__module__ == standardize.__name__
      and not any(isinstance(getattr(standardize, n, None), Tripwire) for n in RDKIT_NAMES))

n_pass = sum(results)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if n_pass == len(results) else 1)
