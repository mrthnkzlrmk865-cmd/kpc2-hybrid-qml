"""
Synthetic tests for src/preprocess/raw_loader.load_raw_records().

Every file is written to a fresh temporary directory by this script and
deleted afterwards. Every record is an invented, generic placeholder object
(SYN-field-A, SYN-record-1, ...): no ChEMBL data, no biological fields, no
molecular structures. No existing raw data file is read, and nothing here
touches the network.

WHAT THIS ESTABLISHES: the loader's contract on synthetic files: row order
and a RangeIndex equal to array position; the column union in first-seen
order with exact key names; explicit null (None) kept distinct from an absent
key (pd.NA); JSON scalar types and nested objects/arrays kept as decoded,
object dtype; empty arrays; and a clear error (never a silently empty or
truncated frame) for a missing file, invalid UTF-8, malformed JSON,
duplicate keys, a non-array top level and non-object elements, with the
offending position. The provenance sidecar is not read and no metadata
column is added.

WHAT THIS DOES NOT ESTABLISH: anything about real ChEMBL responses or their
fields; whether a loaded frame satisfies basic_activity_filters'
REQUIRED_INPUT_COLUMNS (no activity/assay/molecule joins are done); any
production caller (T7h stays SPEC_ONLY / NOT CONFIRMED); nothing about D-005,
Phase 2 or Phase 6.

Run:  python3 -I -B scripts/test_raw_loader.py
"""
import json
import pathlib
import re
import sys
import tempfile
from unittest import mock

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.preprocess import raw_loader  # noqa: E402
from src.preprocess.raw_loader import load_raw_records  # noqa: E402

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""))


def expect_error(fn):
    """Call fn(); return the exception it raised, or None. Never returns a frame."""
    try:
        fn()
    except Exception as e:  # noqa: BLE001
        return e
    return None


tmp_ctx = tempfile.TemporaryDirectory(prefix="syn_raw_loader_")
TMP = pathlib.Path(tmp_ctx.name)
_counter = [0]


def write_file(content, *, raw_bytes=False, suffix=".json"):
    """Write `content` (a str, or bytes if raw_bytes) to a new temp file."""
    _counter[0] += 1
    p = TMP / f"SYN-file-{_counter[0]}{suffix}"
    if raw_bytes:
        p.write_bytes(content)
    else:
        p.write_bytes(content.encode("utf-8"))
    return p


def write_json(obj, **kw):
    return write_file(json.dumps(obj, **kw))


# -- 1 + 10: multiple records, row order, RangeIndex = array position ----------
records = [{"SYN-id": f"SYN-record-{i}", "SYN-field-A": i * 10} for i in (3, 1, 4, 1, 5)]
df = load_raw_records(write_json(records))
check("1. one row per array element", len(df) == len(records), f"{len(df)} rows")
check("1. row order equals array order (non-sorted ids, duplicate value kept)",
      list(df["SYN-id"]) == [r["SYN-id"] for r in records], f"{list(df['SYN-id'])}")
check("10. index is a RangeIndex(0..n) and label i is array position i",
      isinstance(df.index, pd.RangeIndex) and df.index.start == 0 and df.index.step == 1
      and df.index.stop == len(records)
      and all(df.loc[i, "SYN-id"] == records[i]["SYN-id"] for i in range(len(records))),
      f"{df.index!r}")
check("1. duplicate-looking records are not deduplicated",
      list(df["SYN-field-A"]) == [30, 10, 40, 10, 50])
check("str and pathlib.Path arguments load the same frame",
      load_raw_records(str(write_json(records))).equals(df))

# -- 2 + 5: column union, first-seen order, exact names ------------------------
het = [
    {"SYN-field-B": 1, "SYN-field-A": 2},
    {"SYN-field-C": 3},
    {"SYN-field-A": 4, "SYN-field-D": 5, "SYN-field-B": 6},
]
df = load_raw_records(write_json(het))
check("2. columns are the union of all records' keys, in first-seen order",
      list(df.columns) == ["SYN-field-B", "SYN-field-A", "SYN-field-C", "SYN-field-D"],
      f"{list(df.columns)}")
odd_names = {"SYN-field-A": 1, "syn-field-a": 2, " SYN-field-A ": 3, "SYN field.A/x": 4,
             "": 5, "SYN-çğış-Ω": 6, "0": 7}
df = load_raw_records(write_json([odd_names]))
check("5. field names kept exactly (case, spaces, punctuation, empty, non-ASCII, digits)",
      list(df.columns) == list(odd_names)
      and all(isinstance(c, str) for c in df.columns)
      and [df.loc[0, c] for c in df.columns] == list(odd_names.values()),
      f"{list(df.columns)}")
df = load_raw_records(write_file('[{"SYN-\\u00e7-field": 1}]'))
check("5. \\u-escaped key decodes to the same name as written",
      list(df.columns) == ["SYN-ç-field"])

# -- 3: explicit null vs absent field ------------------------------------------
df = load_raw_records(write_json([
    {"SYN-field-A": None, "SYN-field-B": "SYN-value-1"},
    {"SYN-field-B": None},
    {"SYN-field-A": 0, "SYN-field-B": ""},
]))
a, b = df["SYN-field-A"], df["SYN-field-B"]
check("3. explicit JSON null is None", a[0] is None and b[1] is None,
      f"{a[0]!r}, {b[1]!r}")
check("3. absent field is pd.NA (distinct from None)", a[1] is pd.NA and a[1] is not None,
      f"{a[1]!r}")
check("3. both null and absent count as missing for isna(); 0 and '' do not",
      list(a.isna()) == [True, True, False] and list(b.isna()) == [False, True, False])
check("3. absent/null do not change other values or dtypes",
      a[2] == 0 and type(a[2]) is int and b[0] == "SYN-value-1" and b[2] == "")

# -- 4: scalar types and nested values preserved -------------------------------
nested_obj = {"SYN-inner-A": [1, {"SYN-inner-B": None}], "SYN-inner-C": {}}
typed = [
    {"SYN-int": 1, "SYN-float": 1.0, "SYN-str": "1", "SYN-bool": True,
     "SYN-obj": nested_obj, "SYN-list": [1, "SYN-x", None, [2.5]], "SYN-big": 2 ** 70},
    {"SYN-int": -7, "SYN-float": 2.5e-9, "SYN-str": "SYN-ü", "SYN-bool": False,
     "SYN-obj": {}, "SYN-list": [], "SYN-big": -(2 ** 70)},
    {"SYN-int": 0, "SYN-float": -0.0, "SYN-str": "", "SYN-bool": True,
     "SYN-obj": {"k": 1}, "SYN-list": [[]], "SYN-big": 10 ** 30},
]
df = load_raw_records(write_json(typed))
check("4. every column has object dtype", all(dt == object for dt in df.dtypes),
      f"{sorted({str(d) for d in df.dtypes})}")
type_ok = all(type(df.loc[i, k]) is type(typed[i][k]) and df.loc[i, k] == typed[i][k]
              for i in range(len(typed)) for k in typed[i])
check("4. every value equals the decoded JSON value and has the same Python type",
      type_ok)
check("4. int stays int, float stays float (1 vs 1.0 not merged), bool not turned into int",
      type(df.loc[0, "SYN-int"]) is int and type(df.loc[0, "SYN-float"]) is float
      and df.loc[0, "SYN-bool"] is True and df.loc[1, "SYN-bool"] is False
      and type(df.loc[0, "SYN-str"]) is str and df.loc[0, "SYN-str"] == "1")
check("4. integers beyond 64 bits are exact Python ints",
      df.loc[0, "SYN-big"] == 2 ** 70 and df.loc[2, "SYN-big"] == 10 ** 30
      and type(df.loc[2, "SYN-big"]) is int)
check("4. nested objects and arrays stay dict / list, not flattened",
      df.loc[0, "SYN-obj"] == nested_obj and isinstance(df.loc[0, "SYN-obj"], dict)
      and df.loc[0, "SYN-list"] == [1, "SYN-x", None, [2.5]]
      and isinstance(df.loc[0, "SYN-list"], list)
      and df.loc[2, "SYN-list"] == [[]]
      and not any("." in c for c in df.columns) and len(df.columns) == len(typed[0]))
check("4. nested null inside an object stays None (not pd.NA)",
      df.loc[0, "SYN-obj"]["SYN-inner-A"][1]["SYN-inner-B"] is None)
check("4. non-ASCII string values round-trip from a UTF-8 file",
      df.loc[1, "SYN-str"] == "SYN-ü"
      and load_raw_records(write_json(typed, ensure_ascii=False)).equals(df))
df = load_raw_records(write_file('[{"SYN-nan": NaN, "SYN-inf": Infinity, "SYN-ninf": -Infinity}]'))
check("4. json.dumps' non-standard NaN/Infinity tokens load as floats, NaN is not None/pd.NA",
      df.loc[0, "SYN-nan"] != df.loc[0, "SYN-nan"] and type(df.loc[0, "SYN-nan"]) is float
      and df.loc[0, "SYN-inf"] == float("inf") and df.loc[0, "SYN-ninf"] == float("-inf"))
df = load_raw_records(write_json(typed, indent=1))
check("same records written with indent=1 (fetch_to_raw's layout) load identically",
      df.equals(load_raw_records(write_json(typed))))

# -- 6: empty array ------------------------------------------------------------
df = load_raw_records(write_file("[]"))
check("6. empty array -> zero rows, zero columns, RangeIndex(0)",
      df.shape == (0, 0) and isinstance(df.index, pd.RangeIndex) and len(df.index) == 0,
      f"shape {df.shape}")
df = load_raw_records(write_file("  \n[ ]\n"))
check("6. empty array with surrounding whitespace -> zero rows", df.shape == (0, 0))
df = load_raw_records(write_file("[{}, {}, {}]"))
check("6. array of empty objects -> one row each, zero columns",
      df.shape == (3, 0) and list(df.index) == [0, 1, 2], f"shape {df.shape}")

# -- 7: top level that is not an array -----------------------------------------
for text, jtype in [('{"SYN-field-A": 1}', "an object"), ('"SYN-record-1"', "a string"),
                    ("1", "a number"), ("true", "a boolean"), ("null", "null")]:
    e = expect_error(lambda t=text: load_raw_records(write_file(t)))
    check(f"7. top-level {jtype} -> ValueError naming the type",
          type(e) is ValueError and f"top-level JSON value is {jtype}" in str(e)
          and "expected an array" in str(e), f"{type(e).__name__}: {e}")

# -- 8: non-object elements, with exact offending index ------------------------
pos_re = re.compile(r"array element at position (\d+) is (.+?), not an object; "
                    r"(\d+) non-object element\(s\) at position\(s\) (\[[^\]]*\])")


def parse_bad(e):
    m = pos_re.search(str(e)) if e is not None else None
    return (int(m.group(1)), m.group(2), int(m.group(3)), json.loads(m.group(4))) if m else None


for elem, jtype in [('"SYN-record-2"', "a string"), ("2", "a number"), ("null", "null"),
                    ("[1]", "an array"), ("false", "a boolean")]:
    p = write_file(f'[{{"SYN-field-A": 0}}, {{"SYN-field-A": 1}}, {elem}, {{"SYN-field-A": 3}}]')
    e = expect_error(lambda p=p: load_raw_records(p))
    check(f"8. element 2 is {jtype} -> ValueError at exactly position 2",
          type(e) is ValueError and parse_bad(e) == (2, jtype, 1, [2]), f"{e}")
e = expect_error(lambda: load_raw_records(write_file('["SYN-x"]')))
check("8. a single non-object element at position 0 is reported as position 0",
      type(e) is ValueError and parse_bad(e) == (0, "a string", 1, [0]), f"{e}")
mixed = [{"SYN-field-A": i} if i not in (4, 7, 9) else f"SYN-record-{i}" for i in range(12)]
e = expect_error(lambda: load_raw_records(write_json(mixed)))
check("8. several non-object elements -> first position, all positions and the total count",
      type(e) is ValueError and parse_bad(e) == (4, "a string", 3, [4, 7, 9]), f"{e}")
many = ["SYN-x"] * 25
e = expect_error(lambda: load_raw_records(write_json(many)))
check("8. many non-object elements -> total count exact, listing capped at 10",
      type(e) is ValueError and parse_bad(e) == (0, "a string", 25, list(range(10)))
      and "(first 10 listed)" in str(e), f"{e}")

# -- 9: missing file, unreadable or malformed content --------------------------
missing = TMP / "SYN-does-not-exist.json"
e = expect_error(lambda: load_raw_records(missing))
check("9. missing file -> FileNotFoundError naming the path",
      type(e) is FileNotFoundError and "SYN-does-not-exist.json" in str(e), f"{e!r}")
e = expect_error(lambda: load_raw_records(TMP))
check("9. a directory instead of a file -> IsADirectoryError", type(e) is IsADirectoryError,
      f"{e!r}")
malformed = {
    "empty file": "",
    "whitespace only": "   \n",
    "truncated array": '[{"SYN-field-A": 1}',
    "trailing comma": '[{"SYN-field-A": 1},]',
    "single quotes": "[{'SYN-field-A': 1}]",
    "unquoted key": "[{SYN: 1}]",
    "two top-level values": "[] []",
    "garbage after array": '[{"SYN-field-A": 1}] SYN',
}
for label, text in malformed.items():
    p = write_file(text)
    e = expect_error(lambda p=p: load_raw_records(p))
    check(f"9. malformed JSON ({label}) -> ValueError naming file, line and column",
          type(e) is ValueError and "is not valid JSON" in str(e) and p.name in str(e)
          and re.search(r"line \d+, column \d+", str(e)) is not None, f"{e}")
p = write_file(b'[{"SYN-field-A": "SYN-\xff"}]', raw_bytes=True)
e = expect_error(lambda: load_raw_records(p))
check("9. bytes that are not UTF-8 -> ValueError naming the file and byte offset",
      type(e) is ValueError and "is not valid UTF-8" in str(e) and p.name in str(e)
      and "byte offset 22" in str(e), f"{e}")
p = write_file('﻿[{"SYN-field-A": 1}]')
e = expect_error(lambda: load_raw_records(p))
check("9. UTF-8 byte-order mark -> ValueError (not silently stripped)",
      type(e) is ValueError and "is not valid JSON" in str(e), f"{e}")
for label, text in {"top-level record": '[{"SYN-field-A": 1, "SYN-field-A": 2}]',
                    "nested object": '[{"SYN-field-A": {"k": 1, "k": 2}}]'}.items():
    e = expect_error(lambda t=text: load_raw_records(write_file(t)))
    check(f"duplicate key in a {label} -> ValueError, not a silently kept last value",
          type(e) is ValueError and "duplicate key" in str(e), f"{e}")

# -- decoder ValueErrors other than duplicate keys are not mislabelled ---------
# A duplicate key must be the only ValueError reported as one. The first check
# isolates the loader's classification with a mocked decoder failure, so it does
# not depend on any interpreter limit; the second uses a real decoder ValueError
# (an integer over a digit limit this test sets itself, then restores).
e = expect_error(lambda: load_raw_records(write_file('[{"SYN-field-A": 1, "SYN-field-A": 2}]')))
check("duplicate key error is chained from the dedicated _DuplicateJSONKeyError",
      type(e) is ValueError and type(e.__cause__) is raw_loader._DuplicateJSONKeyError,
      f"cause {type(e.__cause__).__name__}")

p = write_json([{"SYN-field-A": 1}])
mock_err = ValueError("SYN-synthetic decoder failure")
with mock.patch.object(raw_loader.json, "loads", side_effect=mock_err):
    e = expect_error(lambda: load_raw_records(p))
check("mocked non-duplicate decoder ValueError -> ValueError with path and reason, "
      "not labelled as a duplicate key",
      type(e) is ValueError and "duplicate key" not in str(e)
      and "could not be decoded as JSON (ValueError): SYN-synthetic decoder failure" in str(e)
      and p.name in str(e) and e.__cause__ is mock_err, f"{e}")

mock_dec = json.JSONDecodeError("SYN-synthetic syntax error", "SYN\nSYN", 5)
with mock.patch.object(raw_loader.json, "loads", side_effect=mock_dec):
    e = expect_error(lambda: load_raw_records(p))
check("mocked JSONDecodeError still takes the invalid-JSON path with line and column",
      type(e) is ValueError and "is not valid JSON (line 2, column 2): SYN-synthetic syntax error"
      in str(e) and e.__cause__ is mock_dec, f"{e}")
check("json.loads is restored after mocking", raw_loader.json.loads is json.loads
      and not isinstance(json.loads, mock.Mock))

if hasattr(sys, "set_int_max_str_digits"):
    old_limit = sys.get_int_max_str_digits()
    p = write_file('[{"SYN-field-A": 1' + "0" * 700 + "}]")
    try:
        sys.set_int_max_str_digits(640)
        e = expect_error(lambda: load_raw_records(p))
    finally:
        sys.set_int_max_str_digits(old_limit)
    check("real decoder ValueError (701-digit integer, limit 640) -> not a duplicate key, "
          "path and underlying reason kept",
          type(e) is ValueError and "duplicate key" not in str(e)
          and "could not be decoded as JSON (ValueError)" in str(e) and p.name in str(e)
          and "digits" in str(e) and type(e.__cause__) is ValueError
          and not isinstance(e.__cause__, raw_loader._DuplicateJSONKeyError), f"{e}")
    check("interpreter digit limit restored", sys.get_int_max_str_digits() == old_limit)
else:
    check("real digit-limit case skipped: interpreter has no int max-str-digits limit", True)

# -- provenance sidecar stays separate; nothing is added -----------------------
side_records = [{"SYN-field-A": 1}, {"SYN-field-A": 2}]
data_p = write_json(side_records)
sidecar = data_p.with_name(data_p.stem + ".provenance.json")
sidecar.write_text(json.dumps({"SYN-prov-field": "SYN-prov-value", "n_records": 999}),
                   encoding="utf-8")
before_bytes = data_p.read_bytes()
df_with = load_raw_records(data_p)
sidecar.unlink()
df_without = load_raw_records(data_p)
check("provenance sidecar next to the file is not read: same frame with or without it",
      df_with.equals(df_without) and list(df_with.columns) == ["SYN-field-A"])
check("no metadata columns or attrs are added (no file name, release or provenance fields)",
      list(df_with.columns) == ["SYN-field-A"] and df_with.attrs == {}
      and not any(c in df_with.columns for c in ("raw_file", "chembl_release", "n_records")))
check("loading does not modify the file", data_p.read_bytes() == before_bytes)
sidecar.write_text(json.dumps({"SYN-prov-field": 1}), encoding="utf-8")
e = expect_error(lambda: load_raw_records(sidecar))
check("a sidecar-shaped file (a JSON object) is rejected as a record file",
      type(e) is ValueError and "top-level JSON value is an object" in str(e), f"{e}")

# -- independence of the returned frame ----------------------------------------
recs = [{"SYN-field-A": [1, 2]}, {"SYN-field-A": [3]}]
p = write_json(recs)
d1 = load_raw_records(p)
d1.loc[0, "SYN-field-A"].append(99)
d2 = load_raw_records(p)
check("each call decodes the file afresh (no shared state between calls)",
      d2.loc[0, "SYN-field-A"] == [1, 2])

tmp_ctx.cleanup()
check("temporary directory removed", not TMP.exists())

n_pass = sum(results)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if n_pass == len(results) else 1)
