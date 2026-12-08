"""
Row accounting and measurement validity (T5), provenance, id format and
representative metadata (T6) for
src/preprocess/standardize.py::aggregate_duplicates / parse_measurement,
using SYNTHETIC fixtures.

IMPORTANT: the records below are invented test fixtures with opaque made-up
keys (SYN-...). They are NOT ChEMBL data, not structures and not activity
values, and must never be used as such. Expected reasons and statistics are
written down from the contract (or computed with the statistics module), not
read back from the code under test.

Run:  python3 -I -B scripts/test_aggregate_duplicates_accounting.py
"""
import math
import pathlib
import statistics
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.preprocess.standardize import (  # noqa: E402
    ACCOUNTING_COLUMNS, EXCLUSION_REASONS, aggregate_duplicates, parse_measurement,
)

results = []
USED = None
MK, MM, IM = "missing_molecular_key", "missing_measurement", "invalid_measurement"


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


def run(df, **kw):
    kw.setdefault("assay_col", None)
    kw.setdefault("doc_col", None)
    return aggregate_duplicates(df, value_col="pX", key_col="key", return_accounting=True, **kw)


def accounting_ok(df, acc, expected):
    """Identity-level accounting check against an expected {position: reason or USED} map."""
    n = len(df)
    pos = list(acc["row_position"])
    used = {p for p, s in zip(acc["row_position"], acc["status"]) if s == "used"}
    excl = {p for p, s in zip(acc["row_position"], acc["status"]) if s == "excluded"}
    got = {p: (None if s == "used" else r) for p, s, r in zip(acc["row_position"], acc["status"], acc["reason"])}
    problems = []
    if tuple(acc.columns) != ACCOUNTING_COLUMNS:
        problems.append(f"columns={list(acc.columns)}")
    if pos != list(range(n)):
        problems.append(f"positions={pos}")
    if used & excl:
        problems.append(f"used&excluded={sorted(used & excl)}")
    if used | excl != set(range(n)):
        problems.append(f"uncovered={sorted(set(range(n)) - (used | excl))}")
    if len(used) + len(excl) != n:
        problems.append(f"N_input={n} != N_used+N_excluded={len(used)}+{len(excl)}")
    if any(s not in ("used", "excluded") for s in acc["status"]):
        problems.append("bad status")
    if any((s == "used") != (r is None) for s, r in zip(acc["status"], acc["reason"])):
        problems.append("reason/status mismatch")
    if any(r is not None and r not in EXCLUSION_REASONS for r in acc["reason"]):
        problems.append("unknown reason")
    if list(acc["row_index"]) != list(df.index):
        problems.append("row_index differs from input index")
    if got != expected:
        problems.append(f"reasons got={got} expected={expected}")
    return not problems, "; ".join(problems) or f"N={n} used={len(used)} excluded={len(excl)}"


def frame(rows, endpoint="IC50", index=None, object_values=False):
    data = [dict(key=k, pX=v) for k, v in rows]
    df = pd.DataFrame(data, index=index)
    if object_values:  # keep each value's own type (pandas would otherwise promote e.g. [6.0, 1+2j] to complex128)
        df["pX"] = pd.Series([v for _, v in rows], index=df.index, dtype=object)
    if endpoint is not None:
        df["standard_type"] = endpoint
    return df


# ---------------------------------------------------------------------------
# parse_measurement: the validity contract on single values
# ---------------------------------------------------------------------------
accept = [(6.0, 6.0), (7, 7.0), (np.float32(2.5), 2.5), (np.int64(3), 3.0), ("6.5", 6.5), ("  6.5\t", 6.5),
          ("1e1", 10.0), ("-1.5E-1", -0.15), (".5", 0.5), ("+3", 3.0)]
for v, want in accept:
    got = parse_measurement(v)
    check(f"T5-p accept {v!r}", got[1] is None and abs(got[0] - want) < 1e-12, f"{got}")
reject = [(None, MM), (np.nan, MM), (float("nan"), MM), (pd.NA, MM), (pd.NaT, MM),
          ("SYN-NOT-A-NUMBER", IM), ("", IM), ("   ", IM), ("6,5", IM), ("inf", IM), ("-inf", IM), ("nan", IM),
          ("1_000", IM), ("1e999", IM), (np.inf, IM), (-np.inf, IM), (float("inf"), IM),
          (True, IM), (False, IM), (np.bool_(True), IM), (1 + 2j, IM), (np.complex128(1 + 0j), IM),
          ([6.0], IM), ({"v": 6.0}, IM)]
for v, want in reject:
    got = parse_measurement(v)
    check(f"T5-p reject {v!r} as {want}", got == (None, want), f"{got}")

# ---------------------------------------------------------------------------
# keys
# ---------------------------------------------------------------------------
for label, missing in (("None", None), ("np.nan", np.nan), ("pd.NA", pd.NA)):
    df = frame([("SYN-K", 6.0), (missing, 7.0)])
    agg, _, acc = run(df)
    ok, d = accounting_ok(df, acc, {0: USED, 1: MK})
    check(f"T5-k missing key {label} (object dtype) is excluded as {MK}",
          ok and list(agg["key"]) == ["SYN-K"] and list(agg["n_records"]) == [1], d)
df = frame([("SYN-K", 6.0), (pd.NA, 7.0)])
df["key"] = df["key"].astype("string")
agg, _, acc = run(df)
ok, d = accounting_ok(df, acc, {0: USED, 1: MK})
check("T5-k missing key pd.NA (string dtype) is excluded as missing_molecular_key", ok, d)
df = frame([("SYN-K", 6.0), ("", 7.0)])
agg, _, acc = run(df)
ok, d = accounting_ok(df, acc, {0: USED, 1: USED})
check("T5-k empty-string key stays a real key (no normalisation)", ok and sorted(agg["key"]) == ["", "SYN-K"], d)

# ---------------------------------------------------------------------------
# measurements inside a group (companion valid value 6.0 at position 0)
# ---------------------------------------------------------------------------
cases = [("None", None, MM), ("np.nan", np.nan, MM), ("pd.NA", pd.NA, MM),
         ("non-numeric text", "SYN-NOT-A-NUMBER", IM), ("empty text", "", IM),
         ("numeric text", "6.5", 6.5), ("whitespace numeric text", "  6.5 ", 6.5), ("scientific", "1e1", 10.0),
         ("decimal-comma text", "6,5", IM), ("+inf", np.inf, IM), ("-inf", -np.inf, IM),
         ("True", True, IM), ("False", False, IM), ("complex", 1 + 2j, IM)]
for label, v, want in cases:
    df = frame([("SYN-K", 6.0), ("SYN-K", v)], object_values=True)
    agg, _, acc = run(df)
    if isinstance(want, float):
        ok, d = accounting_ok(df, acc, {0: USED, 1: USED})
        stat_ok = int(agg["n_records"].iloc[0]) == 2 and abs(agg["pX"].iloc[0] - statistics.median([6.0, want])) < 1e-12
        check(f"T5-m {label} {v!r} is used", ok and stat_ok, d)
    else:
        ok, d = accounting_ok(df, acc, {0: USED, 1: want})
        stat_ok = int(agg["n_records"].iloc[0]) == 1 and agg["pX"].iloc[0] == 6.0
        check(f"T5-m {label} {v!r} is excluded as {want} and kept out of the statistics", ok and stat_ok, d)

df = frame([("SYN-K", 6.0), ("SYN-K", 1 + 2j)])  # pandas promotes the whole column to complex128
agg, _, acc = run(df)
ok, d = accounting_ok(df, acc, {0: IM, 1: IM})
check("T5-m complex128 column: every value is complex, none is reduced to its real part (all invalid)",
      ok and str(df["pX"].dtype) == "complex128" and len(agg) == 0, d)
df = frame([("SYN-K", 6.0), ("SYN-K", np.inf), ("SYN-K", None)])  # float64 column holding inf and NaN
agg, _, acc = run(df)
ok, d = accounting_ok(df, acc, {0: USED, 1: IM, 2: MM})
check("T5-m float64 column: inf is invalid, NaN (from None) is missing",
      ok and str(df["pX"].dtype) == "float64" and list(agg["n_records"]) == [1], d)

# ---------------------------------------------------------------------------
# groups
# ---------------------------------------------------------------------------
df = frame([("SYN-M", 5.0), ("SYN-M", "SYN-BAD"), ("SYN-M", None), ("SYN-M", 5.4)])
agg, _, acc = run(df)
ok, d = accounting_ok(df, acc, {0: USED, 1: IM, 2: MM, 3: USED})
check("T5-g mixed group: valid rows used, invalid rows excluded with their own reasons",
      ok and list(agg["n_records"]) == [2] and abs(agg["pX"].iloc[0] - 5.2) < 1e-12, d)

df = frame([("SYN-K", 6.0), ("SYN-X", None), ("SYN-X", "SYN-BAD")])
agg, _, acc = run(df)
ok, d = accounting_ok(df, acc, {0: USED, 1: MM, 2: IM})
check("T5-g all-invalid group: no aggregate row and exactly one record per row (no group-level record)",
      ok and list(agg["key"]) == ["SYN-K"] and len(acc) == 3, d)

reference_cols = list(run(frame([("SYN-K", 6.0)]))[0].columns)
df = frame([(None, 6.0), ("SYN-X", None), ("SYN-Y", "SYN-BAD")])
agg, fl, acc = run(df)
ok, d = accounting_ok(df, acc, {0: MK, 1: MM, 2: IM})
check("T5-g every row excluded: zero-row aggregated/flagged with the usual columns; accounting keeps all rows",
      ok and agg.shape == (0, len(reference_cols)) and list(agg.columns) == reference_cols
      and list(fl.columns) == reference_cols and str(agg["n_records"].dtype) == "int64", d)

empty = pd.DataFrame({"key": pd.Series(dtype=object), "pX": pd.Series(dtype=float),
                      "standard_type": pd.Series(dtype=object)})
agg, fl, acc = run(empty)
check("T5-g empty input: zero-row frames with the usual columns, empty accounting with its columns",
      list(agg.columns) == reference_cols and list(fl.columns) == reference_cols and len(acc) == 0
      and tuple(acc.columns) == ACCOUNTING_COLUMNS, f"agg cols={list(agg.columns)}")

wide_empty = pd.DataFrame({"key": [None], "pX": [6.0], "standard_type": ["IC50"], "assay_chembl_id": ["SYN-AS"],
                           "document_chembl_id": ["SYN-D"], "molecule_chembl_id": ["SYN-M"], "scaffold": ["SYN-S"]})
wide_ref = wide_empty.assign(key="SYN-K")
a_e, _ = aggregate_duplicates(wide_empty, value_col="pX", key_col="key")
a_r, _ = aggregate_duplicates(wide_ref, value_col="pX", key_col="key")
check("T5-g zero-row schema includes the optional columns a non-empty result would have",
      list(a_e.columns) == list(a_r.columns) and len(a_e) == 0, f"{list(a_e.columns)}")

df = frame([("SYN-D", 6.0), ("SYN-D", "SYN-BAD"), (None, 7.0), ("SYN-D", 6.4)], index=["IDX", "IDX", "IDX", 7])
agg, _, acc = run(df)
ok, d = accounting_ok(df, acc, {0: USED, 1: IM, 2: MK, 3: USED})
check("T5-g duplicate index labels: rows told apart by row_position, original labels kept in row_index",
      ok and list(acc["row_index"]) == ["IDX", "IDX", "IDX", 7] and list(agg["n_records"]) == [2], d)

df = frame([(None, None), (np.nan, "SYN-BAD"), ("SYN-K", 6.0)])
agg, _, acc = run(df)
ok, d = accounting_ok(df, acc, {0: MK, 1: MK, 2: USED})
check("T5-g priority: a missing key wins over a missing or invalid measurement (one reason per row)", ok, d)

df = frame([("SYN-K", 6.0), ("SYN-K", "SYN-BAD")])
before = df.copy()
run(df)
check("T5-g the input frame is not modified", df.equals(before) and list(df.index) == list(before.index))

# ---------------------------------------------------------------------------
# endpoint paths
# ---------------------------------------------------------------------------
rows = [("SYN-A", "IC50", 6.0), ("SYN-A", "Ki", 7.2), ("SYN-A", "IC50", "SYN-BAD"), (None, "Ki", 7.0),
        ("SYN-A", "Ki", 7.6)]
df = pd.DataFrame([dict(key=k, standard_type=e, pX=v) for k, e, v in rows])
agg, _, acc = run(df)
ok, d = accounting_ok(df, acc, {0: USED, 1: USED, 2: IM, 3: MK, 4: USED})
by = {(k, e): n for k, e, n in zip(agg["key"], agg["standard_type"], agg["n_records"])}
used_pairs = [(k, e) for k, e, s in zip(acc["key"], acc["endpoint"], acc["status"]) if s == "used"]
check("T5-e default endpoint-aware path: accounting and per-(key, endpoint) n_records agree",
      ok and by == {("SYN-A", "IC50"): 1, ("SYN-A", "Ki"): 2}
      and all(used_pairs.count(p) == n for p, n in by.items()), d)

df2 = df.drop(columns=["standard_type"])
agg, _, acc = run(df2, endpoint_col=None)
ok, d = accounting_ok(df2, acc, {0: USED, 1: USED, 2: IM, 3: MK, 4: USED})
check("T5-e endpoint_col=None path: same reasons, key-only group, endpoint recorded as None",
      ok and list(agg["n_records"]) == [3] and acc["endpoint"].isna().all(), d)

df3 = df.rename(columns={"standard_type": "endpoint"})
agg, _, acc = run(df3, endpoint_col="endpoint")
ok, d = accounting_ok(df3, acc, {0: USED, 1: USED, 2: IM, 3: MK, 4: USED})
check("T5-e custom endpoint column path: same reasons, endpoint values recorded",
      ok and list(acc["endpoint"]) == ["IC50", "Ki", "IC50", "Ki", "Ki"], d)

bad = df.copy()
bad.loc[0, "standard_type"] = None
try:
    run(bad)
    raised = False
except ValueError as exc:
    raised = "missing 'standard_type'" in str(exc)
check("T5-e T3 regression: a missing endpoint value still raises ValueError (not a T5 exclusion)", raised)
try:
    run(df2)
    raised = False
except ValueError as exc:
    raised = "'standard_type' not found" in str(exc)
check("T5-e T3 regression: a missing endpoint column still raises ValueError", raised)

# ---------------------------------------------------------------------------
# API compatibility
# ---------------------------------------------------------------------------
df = frame([("SYN-K", 6.0), ("SYN-K", "SYN-BAD"), ("SYN-K", 6.4)])
two = aggregate_duplicates(df, value_col="pX", key_col="key", assay_col=None, doc_col=None)
three = aggregate_duplicates(df, value_col="pX", key_col="key", assay_col=None, doc_col=None, return_accounting=True)
check("T5-a return_accounting=False (default) returns the original 2-tuple (aggregated, flagged)",
      isinstance(two, tuple) and len(two) == 2)
check("T5-a return_accounting=True returns (aggregated, flagged, accounting) with identical first two items",
      len(three) == 3 and three[0].equals(two[0]) and three[1].equals(two[1]))
n_in = len(df)
acc = three[2]
check("T5-a N_input = N_used + N_excluded and N_used = sum(n_records)",
      n_in == (acc["status"] == "used").sum() + (acc["status"] == "excluded").sum()
      and (acc["status"] == "used").sum() == int(three[0]["n_records"].sum()),
      f"N_input={n_in}, used={(acc['status'] == 'used').sum()}, excluded={(acc['status'] == 'excluded').sum()}")

# ===========================================================================
# T6 provenance, id format and representative metadata
# (expected strings, counts and positions are written by hand from the T6 contract)
# ===========================================================================
PROV_COLS = ("key", "pX", "assay_chembl_id", "document_chembl_id", "molecule_chembl_id")
PATHS = (("default endpoint path", {}, True), ("endpoint_col=None", {"endpoint_col": None}, False))


def prov_frame(rows, with_endpoint, index=None):
    df = pd.DataFrame(rows, columns=list(PROV_COLS), index=index)
    if with_endpoint:
        df["standard_type"] = "IC50"
    return df


def run_prov(df, **kw):
    return aggregate_duplicates(df, value_col="pX", key_col="key", return_accounting=True, **kw)


def prov_by_key(agg):
    return {k: (a, na, d, nd, m, int(rp)) for k, a, na, d, nd, m, rp in
            zip(agg["key"], agg["assay_ids"], agg["n_assays"], agg["document_ids"], agg["n_documents"],
                agg["contributing_molecule_ids"], agg["representative_row_position"])}


PROV_ROWS = [
    # pos key       pX         assay          document       molecule
    ("SYN-G1", 6.0,       "SYN-A1", "SYN-D1", "SYN-M1"),   # 0 used
    ("SYN-G1", None,      "SYN-A3", "SYN-D3", "SYN-M3"),   # 1 excluded: own ids only (cases 1-3)
    ("SYN-G1", "SYN-BAD", "SYN-A1", "SYN-D1", "SYN-M1"),   # 2 excluded: ids shared with used row 0 (case 4)
    ("SYN-G1", 6.2,       "SYN-A1", "SYN-D2", "SYN-M2"),   # 3 used: repeats A1 (case 5)
    ("SYN-G1", 6.4,       None,     np.nan,   "SYN-M2"),   # 4 used: missing assay / document (cases 6-7)
    ("SYN-G1", "6,5",     "SYN-A4", "SYN-D4", "SYN-M4"),   # 5 excluded
    ("SYN-G2", 7.0,       pd.NA,    None,     None),       # 6 used: no ids at all (cases 8-9)
    ("SYN-G2", None,      "SYN-A5", "SYN-D5", "SYN-M5"),   # 7 excluded: must not fill the gap
    (None,     6.0,       "SYN-A6", "SYN-D6", "SYN-M6"),   # 8 missing key (case 10)
    ("SYN-G3", None,      "SYN-A7", "SYN-D7", "SYN-M7"),   # 9 all-invalid group (case 11)
    ("SYN-G3", "SYN-X",   "SYN-A8", "SYN-D8", "SYN-M8"),   # 10 all-invalid group
]
PROV_WANT = {
    #          assay_ids  n_assays  document_ids        n_documents  contributing_molecule_ids  representative
    "SYN-G1": ("SYN-A1", 1, "SYN-D1|SYN-D2", 2, "SYN-M1|SYN-M2", 0),
    "SYN-G2": ("", 0, "", 0, "", 6),
}
PROV_USED = {0, 3, 4, 6}
for label, kw, with_ep in PATHS:
    df = prov_frame(PROV_ROWS, with_ep)
    agg_, _, acc_ = run_prov(df, **kw)
    got = prov_by_key(agg_)
    used = {p for p, s in zip(acc_["row_position"], acc_["status"]) if s == "used"}
    check(f"T6-p [{label}] accounting: used rows are exactly {sorted(PROV_USED)}", used == PROV_USED, f"{sorted(used)}")
    check(f"T6-p [{label}] G1: exact provenance strings and counts from used rows only "
          f"(distinct/shared/repeated/missing ids)", got.get("SYN-G1") == PROV_WANT["SYN-G1"], f"{got.get('SYN-G1')}")
    check(f"T6-p [{label}] G2: used row has no ids -> empty lists and zero counts; excluded ids do not fill the gap",
          got.get("SYN-G2") == PROV_WANT["SYN-G2"], f"{got.get('SYN-G2')}")
    check(f"T6-p [{label}] missing-key row and all-invalid group: no aggregate row, their ids nowhere",
          sorted(got) == ["SYN-G1", "SYN-G2"]
          and not any(t in "|".join(agg_[c]) for t in ("SYN-A6", "SYN-A7", "SYN-A8", "SYN-D6", "SYN-D7", "SYN-D8",
                                                      "SYN-M6", "SYN-M7", "SYN-M8")
                      for c in ("assay_ids", "document_ids", "contributing_molecule_ids")), f"{sorted(got)}")
    check(f"T6-p [{label}] n_assays / n_documents equal the number of listed ids",
          all(n == (len(s.split("|")) if s else 0) for s, n in zip(agg_["assay_ids"], agg_["n_assays"]))
          and all(n == (len(s.split("|")) if s else 0) for s, n in zip(agg_["document_ids"], agg_["n_documents"])))

# the contract's own example: used A1, A1, A2; excluded A3, A4 -> "A1|A2", 2
ex = prov_frame([("SYN-K", 6.0, "SYN-A1", "SYN-D1", "SYN-M1"), ("SYN-K", 6.1, "SYN-A1", "SYN-D1", "SYN-M1"),
                 ("SYN-K", 6.2, "SYN-A2", "SYN-D1", "SYN-M1"), ("SYN-K", None, "SYN-A3", "SYN-D1", "SYN-M1"),
                 ("SYN-K", "SYN-BAD", "SYN-A4", "SYN-D1", "SYN-M1")], True)
a_ex = run_prov(ex)[0]
check("T6-p contract example: used A1, A1, A2 + excluded A3, A4 -> assay_ids 'SYN-A1|SYN-A2', n_assays 2",
      list(a_ex["assay_ids"]) == ["SYN-A1|SYN-A2"] and list(a_ex["n_assays"]) == [2])

# ---------------------------------------------------------------------------
# T6 id format contract
# ---------------------------------------------------------------------------
def one_assay(values, excluded_tail=None, col="assay_chembl_id", index=None):
    rows = [dict(key="SYN-K", pX=6.0 + i / 10, standard_type="IC50", assay_chembl_id="SYN-A0",
                 document_chembl_id="SYN-D0", molecule_chembl_id="SYN-M0") for i in range(len(values))]
    for r, v in zip(rows, values):
        r[col] = v
    if excluded_tail is not None:
        tail = dict(key="SYN-K", pX="SYN-BAD", standard_type="IC50", assay_chembl_id="SYN-A0",
                    document_chembl_id="SYN-D0", molecule_chembl_id="SYN-M0")
        tail[col] = excluded_tail
        rows.append(tail)
    df = pd.DataFrame(rows, index=index)
    if col == "assay_chembl_id":   # keep object dtype so the raw value reaches the check unchanged
        df[col] = pd.Series([r[col] for r in rows], index=df.index, dtype=object)
    return df


def raises(df, *needles):
    try:
        aggregate_duplicates(df, value_col="pX", key_col="key")
    except ValueError as exc:
        return all(n in str(exc) for n in needles), str(exc)
    return False, "no ValueError"


for label, v in (("None", None), ("NaN", np.nan), ("pd.NA", pd.NA)):
    a = aggregate_duplicates(one_assay(["SYN-A1", v]), value_col="pX", key_col="key")[0]
    check(f"T6-i null id {label} is ignored", list(a["assay_ids"]) == ["SYN-A1"] and list(a["n_assays"]) == [1],
          f"{list(a['assay_ids'])}")
for label, v, why in (("''", "", "empty or whitespace-only"), ("'   '", "   ", "empty or whitespace-only"),
                      ("'SYN-A|B'", "SYN-A|B", "contains the list separator"), ("int 7", 7, "not a string (int)"),
                      ("float 7.0", 7.0, "not a string (float)"), ("np.int64 7", np.int64(7), "not a string"),
                      ("bool True", True, "not a string (bool)")):
    ok, msg = raises(one_assay(["SYN-A1", v]), "'assay_chembl_id'", "row_position=1", why)
    check(f"T6-i id {label} raises ValueError naming the column, row and rule", ok, msg)
a = aggregate_duplicates(one_assay(["7"]), value_col="pX", key_col="key")[0]
check("T6-i string id '7' is accepted as given", list(a["assay_ids"]) == ["7"] and list(a["n_assays"]) == [1])
a = aggregate_duplicates(one_assay(["SYN-a", "SYN-A"]), value_col="pX", key_col="key")[0]
check("T6-i ids differing only in case stay distinct",
      list(a["assay_ids"]) == ["SYN-A|SYN-a"] and list(a["n_assays"]) == [2], f"{list(a['assay_ids'])}")
a = aggregate_duplicates(one_assay([" SYN-A", "SYN-A", "SYN-A "]), value_col="pX", key_col="key")[0]
check("T6-i surrounding whitespace is kept, not stripped or merged",
      list(a["assay_ids"]) == [" SYN-A|SYN-A|SYN-A "] and list(a["n_assays"]) == [3], f"{list(a['assay_ids'])}")
ok, msg = raises(one_assay(["SYN-A1", "", "SYN-A2", 7], index=["X", "X", "X", "X"]), "2 invalid id(s)",
                 "row_position=1 (index 'X')", "row_position=3 (index 'X')")
check("T6-i mixed valid and invalid ids: one ValueError listing every bad row by position and index label", ok, msg)
ok, msg = raises(one_assay(["SYN-A1"], excluded_tail="SYN-A|B"), "row_position=1")
check("T6-i an invalid id on an EXCLUDED row also raises (ids are checked on every input row)", ok, msg)
ok, msg = raises(one_assay(["SYN-D1", ""], col="document_chembl_id"), "'document_chembl_id'", "row_position=1")
check("T6-i the same contract applies to document ids", ok, msg)
ok, msg = raises(one_assay(["SYN-M1", 7], col="molecule_chembl_id"), "'molecule_chembl_id'", "not a string")
check("T6-i the same contract applies to molecule ids", ok, msg)
ok, msg = raises(one_assay(["SYN-A1", "SYN-A|B"], col="assay_chembl_id").assign(standard_type=None),
                 "missing 'standard_type'")
check("T6-i T3 endpoint errors still come first", ok, msg)

# ---------------------------------------------------------------------------
# T6 representative metadata: first USED row in input order
# ---------------------------------------------------------------------------
META = ("molecule_chembl_id", "canonical_smiles", "scaffold", "std_mw", "std_smiles_no_stereo")


def meta_row(tag, pX, missing=False, key="SYN-K"):
    if missing:
        return dict(key=key, pX=pX, molecule_chembl_id=None, canonical_smiles=None, scaffold=None,
                    std_mw=np.nan, std_smiles_no_stereo=None)
    return dict(key=key, pX=pX, molecule_chembl_id=f"SYN-M-{tag}", canonical_smiles=f"SYN-S-{tag}",
                scaffold=f"SYN-F-{tag}", std_mw=float(100 + int(tag[1:])), std_smiles_no_stereo=f"SYN-N-{tag}")


def meta_ok(rec, tag=None, missing=False):
    if missing:
        return all(rec[c] is None for c in META if c != "std_mw") and math.isnan(rec["std_mw"])
    want = meta_row(tag, 0)
    return all(rec[c] == want[c] for c in META)


REP_CASES = [
    # name, rows, expected representative position, expected tag (None = missing metadata kept)
    ("1 first used, second excluded", [meta_row("R0", 6.0), meta_row("R1", "SYN-BAD")], 0, "R0"),
    ("2 first excluded, second used", [meta_row("R0", "SYN-BAD"), meta_row("R1", 6.0)], 1, "R1"),
    ("3 two used rows with different metadata", [meta_row("R0", 6.0), meta_row("R1", 6.2)], 0, "R0"),
    ("4 first used row has missing metadata, later used row filled",
     [meta_row("R0", 6.0, missing=True), meta_row("R1", 6.2)], 0, None),
    ("5 first row excluded with missing metadata, next used row filled",
     [meta_row("R0", None, missing=True), meta_row("R1", 6.2)], 1, "R1"),
    ("6 single used row in the middle", [meta_row("R0", None), meta_row("R1", 6.0), meta_row("R2", "SYN-BAD")],
     1, "R1"),
    ("8 reversed input order of case 3", [meta_row("R1", 6.2), meta_row("R0", 6.0)], 0, "R1"),
]
for label, kw, with_ep in PATHS:
    for name, rows, want_pos, tag in REP_CASES:
        df = pd.DataFrame(rows)
        if with_ep:
            df["standard_type"] = "IC50"
        a = aggregate_duplicates(df, value_col="pX", key_col="key", assay_col=None, doc_col=None, **kw)[0]
        rec = a.iloc[0]
        check(f"T6-r [{label}] case {name}: representative_row_position={want_pos}, all five fields from it",
              len(a) == 1 and int(rec["representative_row_position"]) == want_pos
              and meta_ok(rec, tag, missing=tag is None),
              f"pos={rec['representative_row_position']}; " + ", ".join(f"{c}={rec[c]!r}" for c in META))
    # case 7: duplicate index labels; selection is by position and the label is reported by the accounting
    df = pd.DataFrame([meta_row("R0", "SYN-BAD"), meta_row("R1", 6.0), meta_row("R2", 6.2)], index=[5, 5, 5])
    if with_ep:
        df["standard_type"] = "IC50"
    a, _, acc_ = aggregate_duplicates(df, value_col="pX", key_col="key", assay_col=None, doc_col=None,
                                      return_accounting=True, **kw)
    rec = a.iloc[0]
    pos = int(rec["representative_row_position"])
    check(f"T6-r [{label}] case 7 duplicate index labels: position 1 chosen (first used), not a label lookup",
          pos == 1 and meta_ok(rec, "R1") and acc_.loc[acc_["row_position"] == pos, "row_index"].tolist() == [5]
          and acc_.loc[acc_["row_position"] == pos, "status"].tolist() == ["used"], f"pos={pos}")

# representative_row_position in empty schemas
e_all = pd.DataFrame([meta_row("R0", None), meta_row("R1", "SYN-BAD")]).assign(standard_type="IC50")
a_all, f_all = aggregate_duplicates(e_all, value_col="pX", key_col="key")
a_one, _ = aggregate_duplicates(e_all.assign(pX=6.0), value_col="pX", key_col="key")
check("T6-r all rows excluded: zero-row output has representative_row_position (int64) and the non-empty columns",
      len(a_all) == 0 and list(a_all.columns) == list(a_one.columns) and list(f_all.columns) == list(a_one.columns)
      and str(a_all["representative_row_position"].dtype) == "int64", f"{list(a_all.columns)}")
a_e, _ = aggregate_duplicates(e_all.iloc[0:0], value_col="pX", key_col="key")
check("T6-r empty input: zero-row output has representative_row_position and the non-empty columns",
      list(a_e.columns) == list(a_one.columns), f"{list(a_e.columns)}")

print(f"{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
