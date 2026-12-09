"""
Unit tests for src/preprocess/filters.py using SYNTHETIC fixtures.

IMPORTANT: the records below are invented test fixtures with made-up
identifiers. They are NOT ChEMBL data and must never be used as such. Their
only purpose is to prove that the filter chain removes what it claims to
remove and that the audit trail adds up.

Run:  python3 -I scripts/test_filters.py
"""
import ast
import math
import pathlib
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.preprocess.filters import (  # noqa: E402
    REQUIRED_INPUT_COLUMNS, FilterLog, basic_activity_filters, d005_decision, p_activity, to_nM,
)

results = []


def check(name, ok, detail=""):
    results.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


# -- unit conversion -------------------------------------------------------
check("to_nM: 1 uM == 1000 nM", to_nM(1, "uM") == 1000.0)
check("to_nM: 1 M == 1e9 nM", to_nM(1, "M") == 1e9)
check("to_nM: 500 nM unchanged", to_nM(500, "nM") == 500.0)
check("to_nM: mass unit rejected", to_nM(10, "ug.mL-1") is None)
check("to_nM: negative rejected", to_nM(-5, "nM") is None)
check("to_nM: zero rejected", to_nM(0, "nM") is None)
check("to_nM: None unit rejected", to_nM(10, None) is None)

# -- pX conversion ---------------------------------------------------------
check("p_activity(1 nM) == 9", abs(p_activity(1.0) - 9.0) < 1e-12)
check("p_activity(1000 nM) == 6", abs(p_activity(1000.0) - 6.0) < 1e-12)
check("p_activity(100 nM) == 7", abs(p_activity(100.0) - 7.0) < 1e-12)
check("p_activity(0) is None", p_activity(0.0) is None)

# -- the filter chain ------------------------------------------------------
# 10 synthetic rows, each designed to be removed by exactly one filter
# (or to survive). Expected survivors are marked in the `_expect` column.
rows = [
    # survives everything
    dict(id="SYN-1", standard_type="IC50", standard_relation="=",
         standard_value=50.0, standard_units="nM", data_validity_comment=None,
         canonical_smiles="CCO", conf=9, _expect=True),
    # survives; uM converted
    dict(id="SYN-2", standard_type="IC50", standard_relation="=",
         standard_value=2.0, standard_units="uM", data_validity_comment=None,
         canonical_smiles="CCN", conf=9, _expect=True),
    # wrong endpoint
    dict(id="SYN-3", standard_type="Ki", standard_relation="=",
         standard_value=50.0, standard_units="nM", data_validity_comment=None,
         canonical_smiles="CCO", conf=9, _expect=False),
    # censored relation
    dict(id="SYN-4", standard_type="IC50", standard_relation=">",
         standard_value=10000.0, standard_units="nM", data_validity_comment=None,
         canonical_smiles="CCO", conf=9, _expect=False),
    # missing value
    dict(id="SYN-5", standard_type="IC50", standard_relation="=",
         standard_value=None, standard_units="nM", data_validity_comment=None,
         canonical_smiles="CCO", conf=9, _expect=False),
    # mass-based unit
    dict(id="SYN-6", standard_type="IC50", standard_relation="=",
         standard_value=12.0, standard_units="ug.mL-1",
         data_validity_comment=None, canonical_smiles="CCO", conf=9,
         _expect=False),
    # flagged by ChEMBL
    dict(id="SYN-7", standard_type="IC50", standard_relation="=",
         standard_value=50.0, standard_units="nM",
         data_validity_comment="Outside typical range",
         canonical_smiles="CCO", conf=9, _expect=False),
    # low confidence
    dict(id="SYN-8", standard_type="IC50", standard_relation="=",
         standard_value=50.0, standard_units="nM", data_validity_comment=None,
         canonical_smiles="CCO", conf=4, _expect=False),
    # no structure
    dict(id="SYN-9", standard_type="IC50", standard_relation="=",
         standard_value=50.0, standard_units="nM", data_validity_comment=None,
         canonical_smiles=None, conf=9, _expect=False),
    # non-positive value
    dict(id="SYN-10", standard_type="IC50", standard_relation="=",
         standard_value=0.0, standard_units="nM", data_validity_comment=None,
         canonical_smiles="CCO", conf=9, _expect=False),
]
df = pd.DataFrame(rows)

log = FilterLog()
out = basic_activity_filters(df, log, endpoint="IC50",
                             confidence_field="conf", min_confidence=8)

expected_ids = {r["id"] for r in rows if r["_expect"]}
got_ids = set(out["id"])
check("exactly the expected rows survive", got_ids == expected_ids,
      f"expected {sorted(expected_ids)}, got {sorted(got_ids)}")

check("pIC50 of 50 nM row == 7.301",
      abs(float(out.loc[out["id"] == "SYN-1", "pIC50"].iloc[0]) - (9 - math.log10(50))) < 1e-12)
check("2 uM converted to 2000 nM",
      abs(float(out.loc[out["id"] == "SYN-2", "value_nM"].iloc[0]) - 2000.0) < 1e-9)

# audit trail must be internally consistent
steps = log.steps
consistent = all(s.n_before - s.n_removed == s.n_after for s in steps)
check("every step's arithmetic is consistent", consistent)
chained = all(steps[i].n_after == steps[i + 1].n_before for i in range(len(steps) - 1))
check("steps chain (after[i] == before[i+1])", chained)
check("audit starts at full input", steps[0].n_before == len(df))
check("audit ends at output size", steps[-1].n_after == len(out))

# skipping a missing confidence field must be RECORDED, not silent
log2 = FilterLog()
basic_activity_filters(df, log2, endpoint="IC50", confidence_field="does_not_exist")
skipped = [s for s in log2.steps if "SKIPPED" in s.name]
check("missing confidence field is recorded as skipped", len(skipped) == 1,
      skipped[0].name if skipped else "no skip recorded")

# a missing data_validity_comment column must also be recorded
log3 = FilterLog()
basic_activity_filters(df.drop(columns=["data_validity_comment"]), log3,
                       endpoint="IC50", confidence_field="conf")
skipped3 = [s for s in log3.steps if "SKIPPED" in s.name]
check("missing validity column is recorded as skipped", len(skipped3) == 1)

# -- T10: unit-step log detail (expected strings written by hand from the contract) --
# Detail format: "unsupported units: [names] (N row(s)); missing units: N row(s);
# invalid values with a supported unit: N row(s)" -- only non-empty categories, in this order.
UNIT_STEP = "convertible concentration unit"


def unit_row(i, value=1.0, units="nM"):
    return dict(id=f"SYN-U{i:02d}", standard_type="IC50", standard_relation="=", standard_value=value,
                standard_units=units, data_validity_comment=None, canonical_smiles="SYN-STRUCT")


def unit_step(rows):
    df = pd.DataFrame(rows)
    df["standard_units"] = pd.Series([r["standard_units"] for r in rows], dtype=object)
    df["standard_value"] = pd.Series([r["standard_value"] for r in rows], dtype=object)
    lg = FilterLog()
    out_ = basic_activity_filters(df, lg, endpoint="IC50")
    st = [s for s in lg.steps if s.name == UNIT_STEP][0]
    return st, out_, lg


def check_unit_step(name, rows, detail, removed, survivors, value_nM):
    st, out_, _ = unit_step(rows)
    ok = (st.detail == detail and st.n_removed == removed and list(out_["id"]) == survivors
          and list(out_["value_nM"]) == value_nM)
    check(name, ok, f"detail={st.detail!r} removed={st.n_removed} survivors={list(out_['id'])} "
                    f"value_nM={list(out_['value_nM'])}")
    return st, out_


# A. unsupported units in mixed frames (T10b2 / b3 / b6 regressions)
st, out_ = check_unit_step("T10 nM + one unsupported unit: name kept in the detail",
                           [unit_row(1), unit_row(2, units="SYN-UNIT-X")],
                           "unsupported units: ['SYN-UNIT-X'] (1 row(s))", 1, ["SYN-U01"], [1.0])
check("T10 the converted column is float64 (failed conversions would be NaN) and the name is still logged",
      str(out_["value_nM"].dtype) == "float64" and "SYN-UNIT-X" in st.detail)
check_unit_step("T10 nM + two different unsupported units: both named",
                [unit_row(1), unit_row(2, units="SYN-UNIT-X"), unit_row(3, units="SYN-UNIT-Y")],
                "unsupported units: ['SYN-UNIT-X', 'SYN-UNIT-Y'] (2 row(s))", 2, ["SYN-U01"], [1.0])
check_unit_step("T10 U+00B5 µM (converted) + an unsupported unit: name kept, µM still converts",
                [unit_row(1, units="µM"), unit_row(2, units="SYN-UNIT-X")],
                "unsupported units: ['SYN-UNIT-X'] (1 row(s))", 1, ["SYN-U01"], [1000.0])
check_unit_step("T10 an unsupported unit repeated on three rows: one name, three rows removed",
                [unit_row(1), unit_row(2, units="SYN-UNIT-X"), unit_row(3, units="SYN-UNIT-X"),
                 unit_row(4, units="SYN-UNIT-X")],
                "unsupported units: ['SYN-UNIT-X'] (3 row(s))", 3, ["SYN-U01"], [1.0])
check_unit_step("T10 only unsupported units (nothing converts): names kept as before",
                [unit_row(1, units="SYN-UNIT-X"), unit_row(2, units="SYN-UNIT-Y")],
                "unsupported units: ['SYN-UNIT-X', 'SYN-UNIT-Y'] (2 row(s))", 2, [], [])
check_unit_step("T10 unit names are kept exactly as given (no strip, no case change)",
                [unit_row(1), unit_row(2, units="SYN-unit-x "), unit_row(3, units="SYN-UNIT-X")],
                "unsupported units: ['SYN-UNIT-X', 'SYN-unit-x '] (2 row(s))", 2, ["SYN-U01"], [1.0])

# B. missing units: never logged as 'None' / 'nan' / '<NA>' / 'NaT'
for label, u in (("None", None), ("np.nan", np.nan), ("pd.NA", pd.NA), ("pd.NaT", pd.NaT), ("''", ""),
                 ("whitespace", "   ")):
    st, _ = check_unit_step(f"T10 missing unit {label} -> 'missing units', not an unsupported name",
                            [unit_row(1), unit_row(2, units=u)], "missing units: 1 row(s)", 1, ["SYN-U01"], [1.0])
check("T10 no missing-unit placeholder text appears in any missing-unit detail",
      all(t not in unit_step([unit_row(1), unit_row(2, units=u)])[0].detail
          for u in (None, np.nan, pd.NA, pd.NaT) for t in ("None", "nan", "<NA>", "NaT")))
check_unit_step("T10 the TEXT 'None' is a real (unsupported) unit value, not a missing unit",
                [unit_row(1), unit_row(2, units="None")], "unsupported units: ['None'] (1 row(s))", 1,
                ["SYN-U01"], [1.0])

# C. invalid values with a supported unit: value errors, not unit errors
for label, v in (("zero", 0.0), ("negative", -5.0), ("non-numeric text", "SYN-NOT-A-NUMBER"),
                 ("text 'NaN'", "NaN"), ("+inf", float("inf")), ("-inf", float("-inf")), ("text 'inf'", "inf")):
    check_unit_step(f"T10 invalid value ({label}) with nM -> 'invalid values', no unit named",
                    [unit_row(1), unit_row(2, value=v)], "invalid values with a supported unit: 1 row(s)", 1,
                    ["SYN-U01"], [1.0])
st, out_, lg = unit_step([unit_row(1), unit_row(2, value=np.nan)])
nonnull = [s for s in lg.steps if s.name == "non-null standard_value"][0]
check("T10 a float NaN value is removed earlier by 'non-null standard_value', not by the unit step",
      nonnull.n_removed == 1 and st.n_removed == 0 and st.detail == "", f"unit detail={st.detail!r}")

# D. everything at once: one reason per row, counts add up, deterministic order
mixed = [unit_row(1, value=50.0),                          # valid -> survives, 50 nM
         unit_row(2, units="SYN-UNIT-X"),                  # unsupported
         unit_row(3, units=None),                          # missing unit
         unit_row(4, value=0.0),                           # invalid value (not positive)
         unit_row(5, value="SYN-NOT-A-NUMBER"),            # invalid value (not numeric)
         unit_row(6, value=-1.0, units="SYN-UNIT-Y"),      # bad unit AND bad value -> unit reason only
         unit_row(7, units="  ")]                          # missing unit (blank)
want_mixed = ("unsupported units: ['SYN-UNIT-X', 'SYN-UNIT-Y'] (2 row(s)); missing units: 2 row(s); "
              "invalid values with a supported unit: 2 row(s)")
st, out_ = check_unit_step("T10 mixed frame: every category logged, valid row unchanged", mixed, want_mixed, 6,
                           ["SYN-U01"], [50.0])
counts = [int(x) for x in re.findall(r"(\d+) row\(s\)", st.detail)]
check("T10 mixed frame: category counts add up to n_removed (no row counted twice)",
      sum(counts) == st.n_removed == len(mixed) - 1 and st.n_before == len(mixed) and st.n_after == 1,
      f"counts={counts} removed={st.n_removed}")
st_rev = unit_step(list(reversed(mixed)))[0]
check("T10 mixed frame: detail is identical for a reversed row order (deterministic)", st_rev.detail == want_mixed,
      st_rev.detail)

# E. the main fixture above
unit_main = [s for s in steps if s.name == UNIT_STEP][0]
check("T10 main fixture: mass unit is unsupported, the 0 nM row is an invalid value",
      unit_main.detail == "unsupported units: ['ug.mL-1'] (1 row(s)); invalid values with a supported unit: "
                          "1 row(s)" and unit_main.n_removed == 2, unit_main.detail)

# F. T10c: U+00B5 MICRO SIGN and U+03BC GREEK SMALL LETTER MU are the same micro unit (explicit aliases)
MICRO_SIGN, GREEK_MU = "\u00b5M", "\u03bcM"
check("T10c fixture: the two micro characters are different codepoints",
      (ord(MICRO_SIGN[0]), ord(GREEK_MU[0])) == (0xB5, 0x3BC) and MICRO_SIGN != GREEK_MU)
check("T10c U+00B5: 1 µM -> 1000 nM", to_nM(1, MICRO_SIGN) == 1000.0, repr(to_nM(1, MICRO_SIGN)))
check("T10c U+03BC: 1 μM -> 1000 nM", to_nM(1, GREEK_MU) == 1000.0, repr(to_nM(1, GREEK_MU)))
vals = (1, 0.5, 2.5, 1e-3, 123.0)
check("T10c U+00B5 and U+03BC give equal results for several values",
      all(to_nM(v, MICRO_SIGN) == to_nM(v, GREEK_MU) == to_nM(v, "uM") for v in vals),
      str([(to_nM(v, MICRO_SIGN), to_nM(v, GREEK_MU)) for v in vals]))
check("T10c invalid values stay invalid with either micro character",
      all(to_nM(b, u) is None for u in (MICRO_SIGN, GREEK_MU) for b in (0, -1.0, "SYN-NOT-A-NUMBER", math.inf)))
check("T10c no Unicode normalisation or case folding: look-alikes are not converted",
      all(to_nM(1, u) is None for u in ("\uff4eM", "\u039cM", "\u339b", "\u00b5m", "\u03bcm")),
      "fullwidth n + M, capital Mu + M, SQUARE MU M, micro + lower-case m")
for label, micro in (("U+00B5", MICRO_SIGN), ("U+03BC", GREEK_MU)):
    check_unit_step(f"T10c {label} mixed with an unknown unit: only the unknown row is removed and logged",
                    [unit_row(1, units=micro), unit_row(2, units="SYN-UNIT-X")],
                    "unsupported units: ['SYN-UNIT-X'] (1 row(s))", 1, ["SYN-U01"], [1000.0])
    check_unit_step(f"T10c {label} with a zero value: counted as an invalid value, not as an unsupported unit",
                    [unit_row(1, units=micro), unit_row(2, value=0.0, units=micro)],
                    "invalid values with a supported unit: 1 row(s)", 1, ["SYN-U01"], [1000.0])

# G. D-005 decision lookup (pure; the decision itself stays OPEN in docs/SCIENTIFIC_DECISIONS.md)
D005_TEXT = {
    ">=300": "Proceed with single-target KPC-2 (D-003).",
    "150-299": "Proceed, but reduce model capacity, widen cross-validation repeats, and state the limitation "
               "prominently. Consider D-004.",
    "<150": "Single-target modelling is not defensible. Take D-004 or reframe the project around the Phase 8 "
            "diagnostics, which do not need the dataset.",
}
D005_ACCEPT = [
    (0, "<150"), (149, "<150"), (150, "150-299"), (299, "150-299"), (300, ">=300"), (10000, ">=300"),
    (10**30, ">=300"),
    (np.int64(150), "150-299"), (np.int32(150), "150-299"), (np.uint8(150), "150-299"),
    (np.uint64(150), "150-299"),
]
for n, band in D005_ACCEPT:
    r = d005_decision(n)
    check(f"D-005 count {n!r} ({type(n).__name__}) -> band {band} with the documented action",
          r.band == band and r.action == D005_TEXT[band], f"{r}")
check("D-005 boundaries: 149/150 and 299/300 fall in different bands",
      d005_decision(149).band != d005_decision(150).band and d005_decision(299).band != d005_decision(300).band)

D005_INVALID = [
    (-1, ValueError), (np.int64(-1), ValueError),
    (True, TypeError), (False, TypeError), (np.bool_(True), TypeError), (np.bool_(False), TypeError),
    (2.0, TypeError), (2.5, TypeError), ("150", TypeError), (None, TypeError),
    (np.nan, TypeError), (pd.NA, TypeError),
]
for bad, exc in D005_INVALID:
    try:
        d005_decision(bad)
        got = "no error"
    except exc:
        got = exc.__name__
    except Exception as e:  # noqa: BLE001
        got = f"wrong {type(e).__name__}"
    check(f"D-005 invalid count {bad!r} ({type(bad).__name__}) raises {exc.__name__}", got == exc.__name__, got)
decisions_md = (pathlib.Path(__file__).resolve().parents[1] / "docs" / "SCIENTIFIC_DECISIONS.md").read_text(
    encoding="utf-8")
d005_section = decisions_md.split("## D-005", 1)[1].split("\n## ", 1)[0]
check("D-005 action texts equal the documented table rows",
      all(f"| {b.replace('>=', '>= ').replace('<1', '< 1')} | {t} |" in d005_section for b, t in D005_TEXT.items()))
check("D-005 is still OPEN in the decision log", "**Status: OPEN**" in d005_section)

# -- input contract: required columns ------------------------------------------
# Synthetic SYN- placeholders only. The expected order is written out here, not
# taken from the module, so a reordering of REQUIRED_INPUT_COLUMNS is caught.
REQ = ("standard_type", "standard_relation", "standard_value", "standard_units", "canonical_smiles")
check("REQUIRED_INPUT_COLUMNS is exactly the documented tuple, in chain order",
      REQUIRED_INPUT_COLUMNS == REQ, f"{REQUIRED_INPUT_COLUMNS}")

schema_base = pd.DataFrame([dict(syn_id=f"SYN-SCHEMA-{i}", standard_type="IC50", standard_relation="=",
                                 standard_value=10.0 * i, standard_units="nM",
                                 canonical_smiles=f"SYN-STRUCT-{i}") for i in (1, 2)])
MISSING_MSG = re.compile(r"missing required input column\(s\) (\[[^\]]*\]);")


def run_schema_case(df):
    """Run the filters on `df` with a log that already holds one entry.
    Returns (exception or None, names listed as missing, log unchanged?, df unchanged?)."""
    before = df.copy(deep=True)
    log_s = FilterLog()
    log_s.note(df, "SYN pre-existing entry", "synthetic")
    steps_before = list(log_s.steps)
    err, listed = None, None
    try:
        basic_activity_filters(df, log_s, endpoint="IC50")
    except Exception as e:  # noqa: BLE001
        err = e
        m = MISSING_MSG.search(str(e))
        listed = ast.literal_eval(m.group(1)) if m else None
    unchanged = (list(df.columns) == list(before.columns) and df.equals(before)
                 and list(df.dtypes) == list(before.dtypes))
    return err, listed, log_s.steps == steps_before, unchanged


# 1 + 4: each required column missing on its own -> ValueError naming exactly that column
for col in REQ:
    err, listed, log_ok, df_ok = run_schema_case(schema_base.drop(columns=[col]))
    check(f"schema: missing '{col}' alone -> ValueError naming exactly [{col!r}]",
          type(err) is ValueError and listed == [col],
          f"{type(err).__name__}: {err}" if err else "no error raised")
    # 5 + 6
    check(f"schema: missing '{col}' -> no FilterLog entry added, input frame unchanged",
          log_ok and df_ok, f"log unchanged {log_ok}, frame unchanged {df_ok}")

err_u, _, _, _ = run_schema_case(schema_base.drop(columns=["standard_units"]))
check("schema: missing standard_units is a clear ValueError, not the former TypeError",
      type(err_u) is ValueError and not isinstance(err_u, TypeError) and "standard_units" in str(err_u),
      f"{type(err_u).__name__}")

# 2: several missing together -> all of them listed
err_m, listed_m, log_m, df_m = run_schema_case(
    schema_base.drop(columns=["canonical_smiles", "standard_units", "standard_type"]))
check("schema: three missing together -> ValueError listing all three",
      type(err_m) is ValueError and listed_m == ["standard_type", "standard_units", "canonical_smiles"]
      and log_m and df_m, f"{listed_m}")

err_all, listed_all, log_all, _ = run_schema_case(pd.DataFrame())
check("schema: frame with no columns -> all five listed, in REQUIRED_INPUT_COLUMNS order, nothing logged",
      type(err_all) is ValueError and listed_all == list(REQ) and log_all, f"{listed_all}")

# 3: order depends only on REQUIRED_INPUT_COLUMNS, not on frame column order or drop order
drop_set = ["canonical_smiles", "standard_relation"]
variants = []
for frame_cols in (list(schema_base.columns), list(reversed(schema_base.columns))):
    for drops in (drop_set, list(reversed(drop_set))):
        e, lst, _, _ = run_schema_case(schema_base[frame_cols].drop(columns=drops))
        variants.append((type(e).__name__, str(e), lst))
check("schema: missing-column order and message are identical for any frame column order or drop order",
      len({v[1] for v in variants}) == 1 and variants[0][2] == ["standard_relation", "canonical_smiles"]
      and all(v[0] == "ValueError" for v in variants), f"{variants[0][2]}")

# 7: an empty frame that HAS every required column follows the normal path
log_e = FilterLog()
out_e = basic_activity_filters(pd.DataFrame(columns=list(REQ)), log_e, endpoint="IC50")
log_n = FilterLog()
basic_activity_filters(schema_base, log_n, endpoint="IC50")
check("schema: empty frame with all required columns -> no error, same 8 steps as a non-empty run, all zero",
      [s.name for s in log_e.steps] == [s.name for s in log_n.steps] and len(log_e.steps) == 8
      and all((s.n_before, s.n_removed, s.n_after) == (0, 0, 0) for s in log_e.steps)
      and len(out_e) == 0 and {"value_nM", "pIC50"} <= set(out_e.columns),
      f"{[s.name for s in log_e.steps]}")

# 8: optional fields stay optional and keep their logged-skip behaviour
opt_names = [s.name for s in log_n.steps]
check("optional: no data_validity_comment / no confidence field -> both recorded as SKIPPED, no error",
      "data_validity_comment filter SKIPPED" in opt_names and "confidence filter SKIPPED" in opt_names)
log_c = FilterLog()
out_c = basic_activity_filters(schema_base, log_c, endpoint="IC50", confidence_field="SYN_absent_confidence")
conf_skip = [s for s in log_c.steps if s.name == "confidence filter SKIPPED"]
check("optional: an explicitly requested but absent confidence field is a logged skip, not a required column",
      len(conf_skip) == 1 and "SYN_absent_confidence" in conf_skip[0].reason and len(out_c) == 2,
      f"{conf_skip[0].reason if conf_skip else 'no skip entry'}")
log_v = FilterLog()
basic_activity_filters(schema_base.assign(data_validity_comment=None), log_v, endpoint="IC50")
v_names = [s.name for s in log_v.steps]
check("optional: data_validity_comment present -> applied as a filter step, not skipped",
      "no adverse data_validity_comment" in v_names and "data_validity_comment filter SKIPPED" not in v_names)

print("\n--- rendered audit trail (synthetic data) ---")
print(log.to_markdown())

print(f"{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
