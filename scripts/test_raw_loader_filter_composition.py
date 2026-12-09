"""
Synthetic composition test: raw JSON file -> load_raw_records() -> basic_activity_filters().

    json_path --load_raw_records--> df --basic_activity_filters(df, log, endpoint="IC50")--> out

The DataFrame returned by the loader is passed to the filters as is: nothing is
renamed, filled, cast, normalized or otherwise prepared between the two calls.

IMPORTANT: every record below is an invented test fixture written to a temporary
directory by this script. The values are NOT ChEMBL data, not molecular structures
and not activity measurements, and must never be used as such. The only domain
strings are the five field names basic_activity_filters() requires, the endpoint
labels "IC50" / "Ki", the relation symbols and the unit names, because the code
under test interprets them. Structures are opaque placeholders (SYN-STRUCT-...).
Expected values are computed independently in this file (own unit factors,
math.log10).

WHAT THIS ESTABLISHES: on synthetic files, the loader's output frame is accepted
by basic_activity_filters() without any intermediate step. A key absent from one
record (loaded as pd.NA) and an explicit JSON null (loaded as None) are both
treated as missing by the existing filters, at the step that reads that field:
measurement at "non-null standard_value", unit at "convertible concentration
unit", structure at "canonical SMILES present" (where an empty string is removed
too). Each removal is attributed to its step, survivors keep their original
array positions as index labels, value_nM / pIC50 match independent values, the
FilterLog reconciles, and the optional-field skips are unchanged. A column that
is absent from EVERY record is not invented by the loader and makes the filters
raise their explicit missing-column ValueError, with no log entry and no change
to the frame.

WHAT THIS DOES NOT ESTABLISH: anything about real ChEMBL responses, their field
names or value types; whether real raw files contain these five fields at all
(canonical_smiles comes from a molecule join that is not done anywhere);
assay or molecule joins; RDKit or standardize_frame(); aggregation or scaffold
splitting; any production caller (this is a test, not production integration,
so T7h stays SPEC_ONLY / NOT CONFIRMED); nothing about D-005, Phase 2 or Phase 6.

Run:  python3 -I -B scripts/test_raw_loader_filter_composition.py
"""
import ast
import json
import math
import pathlib
import re
import sys
import tempfile

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.preprocess.filters import FilterLog, basic_activity_filters  # noqa: E402
from src.preprocess.raw_loader import load_raw_records  # noqa: E402

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""))


REQUIRED = ["standard_type", "standard_relation", "standard_value", "standard_units",
            "canonical_smiles"]
ID = "SYN-record-id"


def rec(i, **fields):
    """A synthetic record: an opaque id plus the given fields, in the given order."""
    return {ID: f"SYN-record-{i}", **fields}


def ok_fields(**over):
    """A record body that passes every filter, with optional overrides."""
    base = dict(standard_type="IC50", standard_relation="=", standard_value=10.0,
                standard_units="nM", canonical_smiles="SYN-STRUCT-X")
    base.update(over)
    return base


def without(fields, key):
    return {k: v for k, v in fields.items() if k != key}


# Array position -> (record, the filter step expected to remove it, or None if kept).
# Position 0 lacks canonical_smiles, so that column first appears at position 1 and
# exists only through the union of keys across records.
FIXTURE = [
    (rec(0, **without(ok_fields(), "canonical_smiles")),
     "canonical SMILES present"),
    (rec(1, **ok_fields(standard_value=25.0, standard_units="nM",
                        canonical_smiles="SYN-STRUCT-A")), None),
    (rec(2, **ok_fields(standard_type="Ki")), "standard_type matches endpoint"),
    (rec(3, **ok_fields(standard_relation=">")), "exact standard_relation"),
    (rec(4, **without(ok_fields(), "standard_value")), "non-null standard_value"),
    (rec(5, **ok_fields(standard_value=None)), "non-null standard_value"),
    (rec(6, **without(ok_fields(), "standard_units")), "convertible concentration unit"),
    (rec(7, **ok_fields(standard_value=0.5, standard_units="uM",
                        canonical_smiles="SYN-STRUCT-B")), None),
    (rec(8, **ok_fields(canonical_smiles="")), "canonical SMILES present"),
]
RECORDS = [r for r, _ in FIXTURE]
KEPT = [i for i, (_, step) in enumerate(FIXTURE) if step is None]
STEPS = ["standard_type matches endpoint", "exact standard_relation", "non-null standard_value",
         "convertible concentration unit", "data_validity_comment filter SKIPPED",
         "confidence filter SKIPPED", "canonical SMILES present", "finite pIC50"]
# Independent expectations: own unit factors, own log10.
OWN_FACTOR = {"nM": 1.0, "uM": 1000.0}
EXPECTED_NM = {i: RECORDS[i]["standard_value"] * OWN_FACTOR[RECORDS[i]["standard_units"]]
               for i in KEPT}
EXPECTED_P = {i: 9.0 - math.log10(v) for i, v in EXPECTED_NM.items()}

tmp_ctx = tempfile.TemporaryDirectory(prefix="syn_loader_filter_")
TMP = pathlib.Path(tmp_ctx.name)


def write_records(name, records):
    p = TMP / name
    p.write_text(json.dumps(records, indent=1), encoding="utf-8")
    return p


def snapshot(frame):
    """Columns, dtypes, index and the identity of every cell object."""
    return (list(frame.columns), list(frame.dtypes), list(frame.index),
            [[id(v) for v in frame[c]] for c in frame.columns])


def run(records, name):
    """Load a file with the loader and pass the result straight to the filters."""
    df = load_raw_records(write_records(name, records))
    log = FilterLog()
    out = basic_activity_filters(df, log, endpoint="IC50")
    return df, log, out


def removed_at(log):
    return [s.name for s in log.steps if s.n_removed]


# -- the hand-off --------------------------------------------------------------
json_path = write_records("SYN-composition.json", RECORDS)
df = load_raw_records(json_path)
before = snapshot(df)
log = FilterLog()
out = basic_activity_filters(df, log, endpoint="IC50")  # the loader's frame, unmodified

# 1. order and index
check("1. loader: one row per record, in JSON array order",
      list(df[ID]) == [r[ID] for r in RECORDS], f"{len(df)} rows")
check("1. loader: RangeIndex 0..n-1, label i = array position i",
      isinstance(df.index, pd.RangeIndex) and list(df.index) == list(range(len(RECORDS))))

# 2. union of keys provides every required column
check("2. union of record keys contains all five required filter columns",
      set(REQUIRED) <= set(df.columns), f"{list(df.columns)}")
check("2. canonical_smiles exists only through the union (record 0 lacks it; column first seen "
      "at record 1, so it is last)",
      "canonical_smiles" not in RECORDS[0] and list(df.columns)[-1] == "canonical_smiles"
      and df.loc[0, "canonical_smiles"] is pd.NA)
check("2. no column other than the records' own keys",
      set(df.columns) == {k for r in RECORDS for k in r} and df.attrs == {})

# 3-5. absent key vs explicit null
check("3. absent standard_value key (position 4) is pd.NA", df.loc[4, "standard_value"] is pd.NA)
check("3. absent standard_units key (position 6) is pd.NA", df.loc[6, "standard_units"] is pd.NA)
check("4. explicit JSON null standard_value (position 5) is None",
      df.loc[5, "standard_value"] is None)
check("5. absent and null stay distinguishable before filtering, and both count as missing",
      df.loc[4, "standard_value"] is not df.loc[5, "standard_value"]
      and bool(df["standard_value"].isna()[4]) and bool(df["standard_value"].isna()[5]))
check("5. empty structure string (position 8) is '' and not missing before filtering",
      df.loc[8, "canonical_smiles"] == "" and not df["canonical_smiles"].isna()[8])

# 6-9. each removal at its own step, by single-record attribution runs:
# load (valid records + the one record) and read which step removed exactly one row.
for pos, (r, step) in enumerate(FIXTURE):
    if step is None:
        continue
    sub = [RECORDS[k] for k in KEPT] + [r]
    _, sub_log, sub_out = run(sub, f"SYN-attribution-{pos}.json")
    hit = [(s.name, s.n_removed) for s in sub_log.steps if s.n_removed]
    check(f"6-9. record at position {pos} is removed at '{step}' and only there",
          hit == [(step, 1)] and len(sub_out) == len(KEPT), f"{hit}")

# The same attributions in the full run, by step counts.
counts = {s.name: s.n_removed for s in log.steps}
expected_removed = {name: sum(1 for _, st in FIXTURE if st == name) for name in STEPS}
check("6. full run: both missing-measurement rows (absent key + explicit null) removed at "
      "'non-null standard_value'", counts.get("non-null standard_value") == 2)
unit_step = next((s for s in log.steps if s.name == "convertible concentration unit"), None)
check("7. full run: the absent-unit row is removed at the unit step and counted as a missing unit",
      unit_step is not None and unit_step.n_removed == 1
      and unit_step.detail == "missing units: 1 row(s)", f"{unit_step.detail if unit_step else None}")
check("8. full run: absent and empty structure rows both removed at 'canonical SMILES present'",
      counts.get("canonical SMILES present") == 2)
check("9. full run: endpoint mismatch and relation mismatch removed at their own steps",
      counts.get("standard_type matches endpoint") == 1 and counts.get("exact standard_relation") == 1)
check("full run: removals per step equal the fixture's design",
      counts == expected_removed, f"{counts}")

# 10-11. survivors and their labels
check("10. exactly the two intended records survive",
      list(out[ID]) == ["SYN-record-1", "SYN-record-7"], f"{list(out[ID])}")
check("11. survivors keep their original, non-contiguous array positions as index labels",
      list(out.index) == KEPT == [1, 7],
      f"{list(out.index)}")
check("11. surviving rows carry their original field values unchanged",
      all(out.loc[i, k] == RECORDS[i][k] and type(out.loc[i, k]) is type(RECORDS[i][k])
          for i in KEPT for k in RECORDS[i]))

# 12. value_nM and pIC50
check("12. value_nM finite and equal to independent unit conversion",
      all(math.isfinite(out.loc[i, "value_nM"])
          and math.isclose(out.loc[i, "value_nM"], EXPECTED_NM[i], rel_tol=1e-12, abs_tol=0)
          for i in KEPT), f"{ {i: out.loc[i, 'value_nM'] for i in KEPT} }")
check("12. pIC50 finite and equal to independent 9 - log10(value_nM)",
      all(math.isfinite(out.loc[i, "pIC50"])
          and math.isclose(out.loc[i, "pIC50"], EXPECTED_P[i], rel_tol=1e-12, abs_tol=0)
          for i in KEPT), f"{ {i: round(out.loc[i, 'pIC50'], 6) for i in KEPT} }")

# 13. FilterLog reconciliation
st = log.steps
check("13. FilterLog has the 8 expected steps in order", [s.name for s in st] == STEPS,
      f"{[s.name for s in st]}")
check("13. every step: n_before - n_removed == n_after",
      all(s.n_before - s.n_removed == s.n_after for s in st))
check("13. steps chain: each n_before equals the previous n_after",
      all(a.n_after == b.n_before for a, b in zip(st, st[1:])))
check("13. first n_before = loaded rows, last n_after = output rows, removals sum to the difference",
      st[0].n_before == len(df) == 9 and st[-1].n_after == len(out) == 2
      and sum(s.n_removed for s in st) == len(df) - len(out))
check("13. per-step counts (before/removed/after)",
      [(s.n_before, s.n_removed, s.n_after) for s in st]
      == [(9, 1, 8), (8, 1, 7), (7, 2, 5), (5, 1, 4), (4, 0, 4), (4, 0, 4), (4, 2, 2), (2, 0, 2)],
      f"{[(s.n_before, s.n_removed, s.n_after) for s in st]}")

# 14. optional fields
skips = {s.name: s for s in st if s.name.endswith("SKIPPED")}
check("14. absent data_validity_comment and confidence field remain logged skips, nothing removed",
      set(skips) == {"data_validity_comment filter SKIPPED", "confidence filter SKIPPED"}
      and all(s.n_removed == 0 for s in skips.values())
      and "data_validity_comment" not in df.columns
      and "None" in skips["confidence filter SKIPPED"].reason)

check("the loaded frame is not modified by the filters (columns, dtypes, index, cell identity)",
      snapshot(df) == before)

# -- whole-column absence --------------------------------------------------------
no_struct = [rec(10 + i, **without(ok_fields(), "canonical_smiles")) for i in range(3)]
df2 = load_raw_records(write_records("SYN-no-structure-column.json", no_struct))
check("whole-column absence: the loader does not invent canonical_smiles",
      "canonical_smiles" not in df2.columns
      and list(df2.columns) == [ID] + [c for c in REQUIRED if c != "canonical_smiles"],
      f"{list(df2.columns)}")
log2 = FilterLog()
log2.note(df2, "SYN pre-existing entry", "synthetic")
steps2_before = list(log2.steps)
before2 = snapshot(df2)
err = None
try:
    basic_activity_filters(df2, log2, endpoint="IC50")
except Exception as e:  # noqa: BLE001
    err = e
m = re.search(r"missing required input column\(s\) (\[[^\]]*\]);", str(err)) if err else None
check("whole-column absence: filters raise ValueError naming exactly ['canonical_smiles']",
      type(err) is ValueError and m is not None
      and ast.literal_eval(m.group(1)) == ["canonical_smiles"], f"{type(err).__name__}: {err}" if err else "no error")
check("whole-column absence: the pre-populated FilterLog is unchanged",
      log2.steps == steps2_before and len(log2.steps) == 1)
check("whole-column absence: the loaded frame is unchanged", snapshot(df2) == before2)

print("\n--- rendered audit trail (synthetic data) ---")
print(log.to_markdown())

tmp_ctx.cleanup()
check("temporary directory removed", not TMP.exists())

n_pass = sum(results)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if n_pass == len(results) else 1)
