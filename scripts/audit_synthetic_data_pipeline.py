"""
Synthetic baseline contract audit of the data-pipeline helpers.

SYNTHETIC, DATA-INDEPENDENT. Every record is an invented placeholder with an
opaque identifier (SYN-..., STRUCT-..., SCAF-...). No record represents or
imitates a compound, a structure, a target or an activity measurement. The
only domain strings used are the endpoint labels "IC50" and "Ki" and the field
names the code itself reads, because the functions under test compare against
them. No network access, no RDKit call, no file is read or written.

This script records the CURRENT behaviour of existing code against its
intended contract. It does not change production code, and a known gap is
never turned into a pass by asserting the current behaviour.

Classes
-------
PASS       the current implementation satisfies the intended contract
KNOWN_GAP  the current implementation demonstrably violates it
SPEC_ONLY  no implementation contract exists yet (not a pass)
BLOCKED    cannot be tested within the permitted scope (not a pass)
ERROR      the check itself raised unexpectedly (never a pass, never a gap)

Exit: 1 if any KNOWN_GAP, ERROR, missing check or failed self-test, otherwise
0. SPEC_ONLY and BLOCKED are reported but never counted as passes.

Scope: src/preprocess/filters.py, src/preprocess/standardize.py (pandas-only
functions; RDKit is never called), the pure D-005 decision function
d005_decision, and read-only scans of src/, scripts/ and docs/ source text.
The offline ChEMBL-client checks (T9) were audited separately.

Version 2 (test-quality hardening): T5 tracks every input row by its own
identifier; T6 separates measurement provenance (T6M) from representative
metadata (T6R); T7f observes the grouping of missing labels through a
separation property that is itself checked by controls; T10b measures unit
logging over six input shapes; T3 no longer turns an unexpected exception
into a pass; T7e scans only the function's own definition (AST).

Version 3 (false-positive / false-negative guards for future code changes):
missing-key-aware key comparison in T5; T5g accepts exclusion identities only
through an agreed production API contract (none exists) and checks them
identity-by-identity; T3's pass path requires preserved, single endpoints;
every check runs inside its own error boundary; T7h states its exact AST
scope; the T10b mechanism note is printed only on a gap. Audit self-tests
exercise these helpers on synthetic inputs and are reported separately from
the checks.

Version 4 (T5 production accounting): aggregate_duplicates(...,
return_accounting=True) is the agreed exclusion contract. T5 reads used and
excluded row identities and reasons from it, cross-checks the used rows against
the aggregates themselves, and runs on both the endpoint_col=None and the
default endpoint-aware path.

Version 5 (T6 provenance contract): T6 identifies used rows through the T5
accounting (row_position), compares every provenance string and count with
values computed independently from the used rows (completeness, leaks,
shared ids, masking, counts), checks the representative policy (first used
row in input order, representative_row_position) and the id format
contract, on both the default endpoint path and endpoint_col=None. 52 checks.

Version 6 (T7e seed contract, T10 unit logging): T7e checks the signature,
the body, an explicit docstring statement and the split for several seeds,
separately. T10b2/b3/b6 compare the unit-step detail, counts and survivors
with expectations written from the original units; T10d-f check the
separation of unsupported units, missing units and invalid values, and that
n_removed counts distinct rows. 55 checks.

Version 7 (remaining SPEC_ONLY items): T10c checks the explicit U+00B5/U+03BC
micro aliases separately and that no general Unicode normalisation is
applied; T7f checks that missing, empty and non-string scaffold labels are
rejected with their positions and that valid splits match hand-written folds;
T7h scans src/ and scripts/ for calls, imports and references and states the
pipeline-integration status; T8 checks d005_decision against the D-005 table
parsed from docs/SCIENTIFIC_DECISIONS.md, its purity and that D-005 is still
OPEN; T1c records that no attrs contract exists. The third T7e fixture no
longer holds None/"" labels (they are rejected since T7f). 55 checks.

Version 8 (fold-count contract, attrs policy, D-005 doc alignment): T7g now
checks the cross-validation input contract of the splitter (n_folds integer
>= 2, bool rejected, groups >= n_folds, no silent empty fold); T1c records
the decided policy that DataFrame.attrs is not a supported carrier of
critical metadata (loss is not a violation) and passes when that is
documented and no production code relies on attrs; T8b checks that the D-005
decision table in SCIENTIFIC_DECISIONS.md (canonical) and
LOCAL_EXECUTION_GUIDE section 4.5 do not conflict. A fourth T7e fixture gives
three equal non-empty groups. 56 checks.

Version 9 (T8 integer API persisted): T8c calls d005_decision directly across the full
integer matrix (Python int, large int, np.int64/int32/uint8/uint64 accepted with the
documented band and canonical action; negatives ValueError; bool/np.bool_/float/str/None/
NaN/pd.NA TypeError). T8b now also compares each band's recommended action between the
canonical register and the guide, not only the numeric thresholds. 57 checks.

Run:  python -I -B scripts/audit_synthetic_data_pipeline.py
"""
from __future__ import annotations

import ast
import math
import numbers
import pathlib
import re
import sys
import warnings
from collections import Counter

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from src.preprocess.filters import FilterLog, basic_activity_filters, d005_decision, to_nM  # noqa: E402
from src.preprocess.standardize import aggregate_duplicates, scaffold_split_indices  # noqa: E402

FILTERS = ROOT / "src" / "preprocess" / "filters.py"
STANDARDIZE = ROOT / "src" / "preprocess" / "standardize.py"
CLIENT = ROOT / "src" / "chembl" / "client.py"
DECISIONS = ROOT / "docs" / "SCIENTIFIC_DECISIONS.md"
GUIDE = ROOT / "docs" / "LOCAL_EXECUTION_GUIDE.md"

EXPECTED_IDS = (
    "T1a", "T1b", "T1c", "T2a", "T2b", "T2c", "T3", "T4a", "T4b", "T4c", "T4d", "T4e",
    "T5a", "T5b", "T5c", "T5d", "T5e", "T5f", "T5g",
    "T6Ma", "T6Mb", "T6Mc", "T6Md", "T6Me", "T6Mf", "T6Mg", "T6Mh", "T6Mi", "T6Mj",
    "T6Ra", "T6Rb", "T6Rc", "T6Rd", "T6Ia", "T6Ib",
    "T7a", "T7b", "T7c", "T7d", "T7e", "T7f", "T7g", "T7h", "T8", "T8b", "T8c",
    "T10a", "T10b1", "T10b2", "T10b3", "T10b4", "T10b5", "T10b6", "T10d", "T10e", "T10f", "T10c",
)
CLASSES = ("PASS", "KNOWN_GAP", "SPEC_ONLY", "BLOCKED")

RESULTS: list[dict] = []


def line_of(path: pathlib.Path, needle: str) -> str:
    """'file:line' of the first source line containing `needle` (evidence only)."""
    for i, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if needle in line:
            return f"{path.relative_to(ROOT)}:{i}"
    return f"{path.relative_to(ROOT)}:?"


def record(tid, contract, observed, cls, evidence, limitation=""):
    assert cls in CLASSES
    RESULTS.append(dict(tid=tid, contract=contract, observed=observed, cls=cls,
                        evidence=evidence, limitation=limitation))


def record_error(tid, message):
    RESULTS.append(dict(tid=tid, cls="ERROR", contract="", observed=message, evidence="", limitation=""))


def _has_entry(tid) -> bool:
    return any(r["tid"] == tid for r in RESULTS)


class check:
    """Error boundary of ONE check: an exception inside becomes [ERROR] <tid>; later checks still run."""

    def __init__(self, tid):
        self.tid = tid

    def __enter__(self):
        return self

    def __exit__(self, et, ev, tb):
        if et is None:
            if not _has_entry(self.tid):
                record_error(self.tid, "check finished without recording a result")
            return False
        if issubclass(et, Exception):
            record_error(self.tid, f"{et.__name__}: {ev}")
            return True
        return False


class group:
    """Boundary of a check group's shared setup: if the setup raises, every check of the
    group that has no entry yet becomes [ERROR]; a check that never recorded is also [ERROR]."""

    def __init__(self, tids):
        self.tids = tuple(tids)

    def __enter__(self):
        return self

    def __exit__(self, et, ev, tb):
        if et is not None and not issubclass(et, Exception):
            return False
        msg = f"setup failed: {et.__name__}: {ev}" if et is not None else "check was never run"
        for t in self.tids:
            if not _has_entry(t):
                record_error(t, msg)
        return True


def row(i, endpoint="IC50", value=50.0, units="nM", relation="=", struct="STRUCT-A", **extra):
    base = dict(id=f"SYN-{i:03d}", standard_type=endpoint, standard_relation=relation,
                standard_value=value, standard_units=units, data_validity_comment=None,
                canonical_smiles=struct)
    base.update(extra)
    return base


# ---------------------------------------------------------------------------
# T1 metadata preservation through the filter chain
# ---------------------------------------------------------------------------
def t1():
    with group(("T1a", "T1b", "T1c")):
        rows = [row(1, meta_assay="SYN-ASSAY-1", meta_doc="SYN-DOC-1", meta_note="SYN-NOTE-A", meta_num=1.5),
                row(2, value=2.0, units="uM", meta_assay="SYN-ASSAY-2", meta_doc="SYN-DOC-2",
                    meta_note="SYN-NOTE-B", meta_num=2.5),
                row(3, relation=">", meta_assay="SYN-ASSAY-3", meta_doc="SYN-DOC-3",
                    meta_note="SYN-NOTE-C", meta_num=3.5),                       # removed
                row(4, value=None, meta_assay="SYN-ASSAY-4", meta_doc="SYN-DOC-4",
                    meta_note="SYN-NOTE-D", meta_num=4.5)]                       # removed
        df = pd.DataFrame(rows, index=[f"IDX-{k}" for k in range(len(rows))])
        df.attrs["synthetic_source"] = "SYN-ATTR"
        out = basic_activity_filters(df, FilterLog(), endpoint="IC50", confidence_field=None)
        with check("T1a"):
            added = sorted(set(out.columns) - set(df.columns))
            missing = sorted(set(df.columns) - set(out.columns))
            record("T1a", "every input column survives filtering; only derived columns are added",
                   f"missing={missing}; added={added}",
                   "PASS" if not missing and set(added) <= {"value_nM", "pIC50"} else "KNOWN_GAP",
                   line_of(FILTERS, "d = df.copy()"))
        with check("T1b"):
            ok = True
            diffs = []
            for idx in out.index:
                for c in df.columns:
                    a, b = df.at[idx, c], out.at[idx, c]
                    same = (a == b) or (pd.isna(a) and pd.isna(b))
                    if not same:
                        ok = False
                        diffs.append((idx, c, a, b))
            record("T1b", "surviving rows keep their index labels and every original value unchanged",
                   f"survivors={list(out.index)} ids={list(out['id'])}; changed cells={diffs}",
                   "PASS" if ok and list(out["id"]) == ["SYN-001", "SYN-002"] else "KNOWN_GAP",
                   line_of(FILTERS, "out = df[mask].copy()"))
        with check("T1c"):
            # Decided policy (option B): DataFrame.attrs is NOT a supported carrier of critical
            # metadata; critical metadata travels in explicit columns or a managed sidecar. The
            # audit does not force attrs to be kept or cleared; it only verifies the policy is
            # documented and that no production code depends on attrs, so losing attrs is not a
            # contract violation. The incidental pandas runtime value is reported, never a pass test.
            prod = [q for q in sorted((ROOT / "src").rglob("*.py")) + sorted((ROOT / "scripts").rglob("*.py"))
                    if not (q.parent.name == "scripts" and (q.name.startswith("test_")
                                                            or q.name.startswith("audit_")))]
            consumers = [f"{q.relative_to(ROOT)}:{i}" for q in prod
                         for i, ln in enumerate(q.read_text(encoding="utf-8").splitlines(), 1)
                         if re.search(r"\.attrs\b", ln)]
            dd = (ROOT / "docs" / "DATA_DICTIONARY.md").read_text(encoding="utf-8")
            documented = bool(re.search(r"attrs", dd) and re.search(r"not a (supported|guaranteed) "
                              r"(carrier|metadata)", dd, re.I))
            # demonstrate attrs is not reliably carried: aggregate_duplicates builds a fresh frame
            demo = pd.DataFrame([row(1, canonical_smiles="SYN-K"), row(2, value=2.0, units="uM",
                                 canonical_smiles="SYN-K")])
            demo["std_smiles"] = ["SYN-K", "SYN-K"]
            demo.attrs["synthetic_source"] = "SYN-ATTR"
            agg = aggregate_duplicates(demo, value_col="standard_value", endpoint_col=None,
                                       assay_col=None, doc_col=None)
            agg_frame = agg[0] if isinstance(agg, tuple) else agg
            attrs_dropped = dict(agg_frame.attrs) == {}
            problems = []
            if consumers:
                problems.append(f"production code reads/writes .attrs: {consumers}")
            if not documented:
                problems.append("DATA_DICTIONARY.md does not state that attrs is not a supported carrier")
            if not attrs_dropped:
                problems.append("expected attrs to be dropped by aggregate_duplicates (fresh frame)")
            record("T1c", "DataFrame.attrs is not a supported carrier of critical metadata (policy B): "
                   "losing attrs is not a contract violation, and no production code may depend on it; "
                   "critical metadata must travel in explicit columns or a managed sidecar",
                   f"attrs after filters (incidental, pandas {pd.__version__})={dict(out.attrs)}; attrs "
                   f"dropped by aggregate_duplicates={attrs_dropped}; production .attrs consumers="
                   f"{consumers or 'none'}; policy documented in DATA_DICTIONARY.md={documented}; "
                   f"problems={problems}",
                   "PASS" if not problems else "KNOWN_GAP",
                   f"{line_of(ROOT / 'docs' / 'DATA_DICTIONARY.md', 'not a supported carrier')}",
                   "PASS rests on the written policy and the absence of a production attrs consumer, not on "
                   "pandas' incidental propagation, which is version-dependent and is only reported")


# ---------------------------------------------------------------------------
# T2 endpoint separation at filter level
# ---------------------------------------------------------------------------
def t2():
    with group(("T2a", "T2b", "T2c")):
        rows = ([row(i, endpoint="IC50", value=10.0 * i) for i in range(1, 4)]
                + [row(i, endpoint="Ki", value=10.0 * i) for i in range(4, 7)])
        df = pd.DataFrame(rows)
        out_i = basic_activity_filters(df, FilterLog(), endpoint="IC50")
        out_k = basic_activity_filters(df, FilterLog(), endpoint="Ki")
        with check("T2a"):
            only_i = set(out_i["standard_type"]) == {"IC50"}
            only_k = set(out_k["standard_type"]) == {"Ki"}
            record("T2a", "the IC50 output holds only IC50 rows and the Ki output only Ki rows",
                   f"IC50 types={sorted(set(out_i['standard_type']))}; Ki types={sorted(set(out_k['standard_type']))}",
                   "PASS" if only_i and only_k else "KNOWN_GAP",
                   line_of(FILTERS, "standard_type matches endpoint"))
        with check("T2b"):
            ids_i, ids_k = set(out_i["id"]), set(out_k["id"])
            record("T2b", "surviving identifiers of the two outputs are disjoint and complete",
                   f"IC50 ids={sorted(ids_i)}; Ki ids={sorted(ids_k)}; overlap={sorted(ids_i & ids_k)}",
                   "PASS" if not (ids_i & ids_k) and ids_i == {"SYN-001", "SYN-002", "SYN-003"}
                   and ids_k == {"SYN-004", "SYN-005", "SYN-006"} else "KNOWN_GAP",
                   line_of(FILTERS, "standard_type matches endpoint"))
        with check("T2c"):
            record("T2c", "each output carries only its own pX column (pIC50 vs pKi)",
                   f"IC50 cols p*={[c for c in out_i.columns if c.startswith('p')]}; "
                   f"Ki cols p*={[c for c in out_k.columns if c.startswith('p')]}",
                   "PASS" if "pIC50" in out_i and "pKi" not in out_i and "pKi" in out_k and "pIC50" not in out_k
                   else "KNOWN_GAP", line_of(FILTERS, 'd[f"p{endpoint}"]'))


# ---------------------------------------------------------------------------
# T3 aggregation endpoint guard
# ---------------------------------------------------------------------------
T3_INPUT = (("IC50", 6.0), ("Ki", 7.5))
# Refusal hook: DISABLED. aggregate_duplicates groups by (key, endpoint) by default
# (endpoint_col="standard_type") and keeps IC50 and Ki apart instead of refusing them;
# its documented refusals (missing endpoint column, missing endpoint value: ValueError)
# do not apply to this input. Any exception from the T3 call is unexpected -> [ERROR] T3.
T3_DOCUMENTED_REFUSAL: tuple[type, str] | None = None


def t3_refusal_accepted(exc: BaseException, contract) -> bool:
    if contract is None:
        return False
    exc_type, pattern = contract
    return isinstance(exc, exc_type) and re.search(pattern, str(exc)) is not None


def classify_t3(agg: pd.DataFrame) -> tuple[str, str]:
    """Classify the aggregate of the two-endpoint input; raise on any unrecognised shape."""
    n = [int(x) for x in agg["n_records"]]
    if len(agg) == 1 and n == [2]:
        return "KNOWN_GAP", "IC50 and Ki merged into one group"
    if len(agg) == 2 and n == [1, 1]:
        if "standard_type" not in agg.columns:
            return "KNOWN_GAP", "separate groups, but the endpoint label is lost from the output"
        eps = [str(x) for x in agg["standard_type"]]
        if not all(e in ("IC50", "Ki") for e in eps) or sorted(eps) != ["IC50", "Ki"]:
            raise AssertionError(f"T3 unexpected endpoint labels in separate groups: {eps}")
        got = {e: float(v) for e, v in zip(eps, agg["pX"])}
        if got != dict(T3_INPUT):
            raise AssertionError(f"T3 unexpected group values: {got}")
        return "PASS", "IC50 and Ki in separate single-endpoint groups with their own values"
    raise AssertionError(f"T3 unexpected output shape: groups={len(agg)}, n_records={n}")


def t3():
    with group(("T3",)):
        with check("T3"):
            df = pd.DataFrame([dict(key="STRUCT-A", standard_type=e, pX=v) for e, v in T3_INPUT])
            try:
                agg, _ = aggregate_duplicates(df, value_col="pX", key_col="key",
                                              assay_col=None, doc_col=None)
            except Exception as exc:  # noqa: BLE001
                if not t3_refusal_accepted(exc, T3_DOCUMENTED_REFUSAL):
                    raise
                record("T3", "records of different endpoints under one key are kept in separate groups (D-006)",
                       f"documented refusal: {type(exc).__name__}: {exc}", "PASS",
                       line_of(STANDARDIZE, "g = df.groupby(key_col"))
                return
            n = [int(x) for x in agg["n_records"]]
            outcome = (f"no error; groups={len(agg)}; n_records={n}; "
                       f"median={[float(x) for x in agg['pX']]}; "
                       f"standard_type column kept={'standard_type' in agg.columns}")
            cls, why = classify_t3(agg)
            record("T3", "records of different endpoints under one key are kept in separate groups (D-006)",
                   f"{outcome}; {why}", cls, line_of(STANDARDIZE, "g = df.groupby(key_col"),
                   "a pass requires separate groups that keep a single endpoint label each, with each "
                   "endpoint's own value; the default call requires the 'standard_type' column (key-only "
                   "grouping only via an explicit endpoint_col=None); the refusal hook is disabled, so "
                   "any exception or other output shape is an [ERROR]")


# ---------------------------------------------------------------------------
# T4 spread rule and summary statistics
# ---------------------------------------------------------------------------
def t4():
    with group(("T4a", "T4b", "T4c", "T4d", "T4e")):
        df = pd.DataFrame([
            dict(key="STRUCT-G1", pX=5.0), dict(key="STRUCT-G1", pX=6.5),            # spread 1.5
            dict(key="STRUCT-G2", pX=5.0), dict(key="STRUCT-G2", pX=6.0),            # spread exactly 1.0
            dict(key="STRUCT-G3", pX=7.0),                                            # single
            dict(key="STRUCT-G4", pX=5.0), dict(key="STRUCT-G4", pX="SYN-INVALID"),
            dict(key="STRUCT-G4", pX=5.4),                                            # one invalid value
            dict(key="STRUCT-G5", pX=4.0), dict(key="STRUCT-G5", pX=5.0), dict(key="STRUCT-G5", pX=9.0),
        ])
        agg, flagged = aggregate_duplicates(df, value_col="pX", key_col="key", assay_col=None, doc_col=None,
                                            endpoint_col=None)  # single-endpoint synthetic frame
        a = agg.set_index("key")
        fl = set(flagged["key"])

        def g(k, c):
            return a.at[k, c]

        ev = line_of(STANDARDIZE, "flagged = agg[")
        with check("T4a"):
            record("T4a", "spread > 1.0 is flagged and the group is NOT dropped (D-009)",
                   f"G1 spread={g('STRUCT-G1', 'pX_spread')}, flagged={'STRUCT-G1' in fl}, "
                   f"in aggregate={'STRUCT-G1' in a.index}",
                   "PASS" if "STRUCT-G1" in fl and "STRUCT-G1" in a.index else "KNOWN_GAP", ev)
        with check("T4b"):
            record("T4b", "spread exactly 1.0: measured behaviour (rule is 'more than 1 log unit')",
                   f"G2 spread={float(g('STRUCT-G2', 'pX_spread'))!r}, flagged={'STRUCT-G2' in fl}",
                   "PASS" if g("STRUCT-G2", "pX_spread") == 1.0 and "STRUCT-G2" not in fl else "KNOWN_GAP", ev,
                   "strict '>' comparison; boundary depends on exact float spread")
        with check("T4c"):
            record("T4c", "a single valid record: n_records 1, aggregation 'single', not flagged",
                   f"G3 n={g('STRUCT-G3', 'n_records')}, aggregation={g('STRUCT-G3', 'aggregation')!r}, "
                   f"value={g('STRUCT-G3', 'pX')}, flagged={'STRUCT-G3' in fl}",
                   "PASS" if g("STRUCT-G3", "n_records") == 1 and g("STRUCT-G3", "aggregation") == "single"
                   and g("STRUCT-G3", "pX") == 7.0 and "STRUCT-G3" not in fl else "KNOWN_GAP",
                   line_of(STANDARDIZE, '"aggregation": "median"'))
        with check("T4d"):
            med_ok = (abs(g("STRUCT-G1", "pX") - 5.75) < 1e-12 and abs(g("STRUCT-G5", "pX") - 5.0) < 1e-12
                      and abs(g("STRUCT-G5", "pX_mean") - 6.0) < 1e-12)
            record("T4d", "the aggregate value is the median (not the mean); n_records counts valid values",
                   f"G1 median={g('STRUCT-G1', 'pX')}, G5 median={g('STRUCT-G5', 'pX')} "
                   f"mean={g('STRUCT-G5', 'pX_mean')}, "
                   f"n G1/G5={g('STRUCT-G1', 'n_records')}/{g('STRUCT-G5', 'n_records')}",
                   "PASS" if med_ok and g("STRUCT-G1", "n_records") == 2 and g("STRUCT-G5", "n_records") == 3
                   else "KNOWN_GAP", line_of(STANDARDIZE, "value_col: float(vals.median())"))
        with check("T4e"):
            record("T4e", "an invalid value is excluded from the statistics of its group",
                   f"G4 n={g('STRUCT-G4', 'n_records')}, median={float(g('STRUCT-G4', 'pX'))!r}, "
                   f"min/max={g('STRUCT-G4', 'pX_min')}/{g('STRUCT-G4', 'pX_max')}",
                   "PASS" if g("STRUCT-G4", "n_records") == 2 and abs(g("STRUCT-G4", "pX") - 5.2) < 1e-12
                   else "KNOWN_GAP", line_of(STANDARDIZE, ".dropna()"),
                   "whether the excluded row is ACCOUNTED for is tested in T5")


# ---------------------------------------------------------------------------
# T5 input-row accounting, tracked by row identity
# ---------------------------------------------------------------------------
T5_ROWS = [
    # rid       grouping key   measurement           category
    ("SYN-001", None,          6.01,                 "missing key (None)"),
    ("SYN-002", float("nan"),  6.02,                 "missing key (NaN)"),
    ("SYN-003", "STRUCT-N",    "SYN-NOT-A-NUMBER",   "non-numeric measurement"),
    ("SYN-004", "STRUCT-N",    6.04,                 "valid (companion of SYN-003)"),
    ("SYN-005", "STRUCT-C",    None,                 "all-invalid group"),
    ("SYN-006", "STRUCT-C",    "SYN-BAD",            "all-invalid group"),
    ("SYN-007", "STRUCT-D",    5.07,                 "valid group"),
    ("SYN-008", "STRUCT-D",    5.08,                 "valid group"),
    ("SYN-012", "STRUCT-S",    7.12,                 "valid single-row group"),
    ("SYN-009", "STRUCT-M",    None,                 "mixed group: invalid (missing measurement)"),
    ("SYN-010", "STRUCT-M",    6.10,                 "mixed group: valid"),
    ("SYN-011", "STRUCT-M",    6.11,                 "mixed group: valid"),
]

MISSING_KEY = ("<missing grouping key>",)


def norm_key(k):
    """Comparison class of a grouping key. None, float NaN and pandas NA all mean 'missing'
    and form ONE class (pandas treats them alike when grouping). Every other value, the
    empty string included, is compared by ordinary equality."""
    if k is None:
        return MISSING_KEY
    try:
        if pd.isna(k):
            return MISSING_KEY
    except (TypeError, ValueError):
        pass
    return ("value", k)


def same_key(a, b) -> bool:
    return norm_key(a) == norm_key(b)


def _is_valid_number(v) -> bool:
    return isinstance(v, float) and not math.isnan(v)


def recover_used(agg: pd.DataFrame, numeric: dict, key_of: dict) -> tuple[list[str], list[str]]:
    """Rows a group used, recovered from its own min/max/n_records. Requires unique valid values
    and at most two valid values per group; anything else raises instead of guessing."""
    used: list[str] = []
    misattributed: list[str] = []
    for _, g in agg.iterrows():
        n = int(g["n_records"])
        if n > 2:
            raise AssertionError(f"T5 design limit: group {g['key']!r} has {n} > 2 values; not recoverable")
        vals = {float(g["pX_min"]), float(g["pX_max"])}
        cands = sorted(r for r, v in numeric.items() if v in vals)
        if len(cands) != n:
            raise AssertionError(f"T5 recovery failed for {g['key']!r}: n_records={n}, candidates={cands}")
        med = sum(numeric[r] for r in cands) / n
        if abs(med - float(g["pX"])) > 1e-12:
            raise AssertionError(f"T5 recovery inconsistent with median for {g['key']!r}")
        misattributed += [r for r in cands if not same_key(key_of[r], g["key"])]
        used += cands
    return used, misattributed


# Expected outcome of every T5 row, written down from the T5 contract (not read from the code):
# None = used; otherwise its single exclusion reason (priority: missing key > missing measurement
# > invalid measurement).
T5_EXPECTED = {
    "SYN-001": "missing_molecular_key", "SYN-002": "missing_molecular_key",
    "SYN-003": "invalid_measurement", "SYN-004": None,
    "SYN-005": "missing_measurement", "SYN-006": "invalid_measurement",
    "SYN-007": None, "SYN-008": None, "SYN-012": None,
    "SYN-009": "missing_measurement", "SYN-010": None, "SYN-011": None,
}

# The agreed production API contract (T5): aggregate_duplicates(..., return_accounting=True)
# returns (aggregated, flagged, accounting). `accounting` has exactly one row per input row and
# these columns; row_position is the row's 0-based input position (its identity, also when index
# labels repeat), status is "used" or "excluded", reason is None for used rows.
ACCOUNTING_CONTRACT = ("row_position", "row_index", "key", "endpoint", "status", "reason")
T5_REASONS = ("missing_molecular_key", "missing_measurement", "invalid_measurement")


def read_accounting(result, input_ids) -> dict:
    """Used ids, exclusion records (id, key), reasons and endpoints, read from the production
    accounting output and mapped from input position to the fixture's own row ids. Anything
    outside the agreed shape is reported as a violation; nothing is repaired or filled in."""
    out = dict(violations=[], used=[], excluded=[], reasons={}, endpoints={})
    if not isinstance(result, tuple) or len(result) != 3:
        out["violations"].append(f"result is not a 3-tuple: {type(result).__name__} "
                                 f"len={len(result) if isinstance(result, tuple) else '?'}")
        return out
    acc = result[2]
    if not isinstance(acc, pd.DataFrame) or tuple(acc.columns) != ACCOUNTING_CONTRACT:
        out["violations"].append(f"accounting columns={list(getattr(acc, 'columns', []))}")
        return out
    n = len(input_ids)
    positions = list(acc["row_position"])
    if Counter(positions) != Counter(range(n)):
        out["violations"].append(f"row_position is not exactly 0..{n - 1} once each: {positions}")
    for p, k, e, s, r in zip(acc["row_position"], acc["key"], acc["endpoint"], acc["status"], acc["reason"]):
        if isinstance(p, bool) or not isinstance(p, numbers.Integral) or not 0 <= p < n:
            out["violations"].append(f"bad row_position {p!r}")
            continue
        rid = input_ids[int(p)]
        out["endpoints"][rid] = e
        if s == "used" and r is None:
            out["used"].append(rid)
        elif s == "excluded" and r in T5_REASONS:
            out["excluded"].append((rid, k))
            out["reasons"][rid] = r
        else:
            out["violations"].append(f"{rid}: status={s!r} reason={r!r}")
    return out


def evaluate_exclusions(records, input_ids, key_of, used) -> dict:
    """Identity-by-identity check of exclusion records (row id, key) reported by the code."""
    ids = [r for r, _ in records]
    c = Counter(ids)
    return dict(
        duplicated=sorted(r for r, n in c.items() if n > 1),
        unknown=sorted(r for r in c if r not in key_of),
        wrong_group=sorted(r for r, k in records if r in key_of and not same_key(k, key_of[r])),
        also_used=sorted(r for r in c if r in used),
        missing=sorted(r for r in input_ids if r not in used and r not in c),
    )


# Both public grouping paths are audited: key-only (explicit opt-out) and the default
# endpoint-aware path (T3), on a single-endpoint copy of the same frame.
T5_PATHS = (("endpoint_col=None", dict(endpoint_col=None), None),
            ("default endpoint path", {}, "IC50"))


def t5_run(input_ids, key_of, numeric, kw, endpoint):
    df = pd.DataFrame([dict(rid=r, key=k, pX=v, molecule_chembl_id=r) for r, k, v, _ in T5_ROWS])
    if endpoint is not None:
        df["standard_type"] = endpoint
    common = dict(value_col="pX", key_col="key", assay_col=None, doc_col=None, **kw)
    plain = aggregate_duplicates(df, **common)
    result = aggregate_duplicates(df, **common, return_accounting=True)
    agg, flagged = result[0], result[1]
    recovered, misattributed = recover_used(agg, numeric, key_of)
    acc = read_accounting(result, input_ids)
    used = acc["used"]
    excluded = [r for r, _ in acc["excluded"]]

    def state(r):
        if used.count(r) != recovered.count(r):
            return "USED-MISMATCH(accounting vs aggregate)"
        u, e = used.count(r), excluded.count(r)
        if u + e > 1:
            return "DOUBLE"
        return "used" if u else ("excluded:" + acc["reasons"][r] if e else "UNACCOUNTED")

    def row_ok(r):
        want = T5_EXPECTED[r]
        return state(r) == ("used" if want is None else "excluded:" + want)

    return dict(df=df, plain=plain, result=result, agg=agg, flagged=flagged, recovered=recovered,
                misattributed=misattributed, acc=acc, used=used, excluded=excluded, state=state,
                row_ok=row_ok, endpoint=endpoint)


def t5():
    tids = ("T5a", "T5b", "T5c", "T5d", "T5e", "T5f", "T5g")
    with group(tids):
        input_ids = [r for r, *_ in T5_ROWS]
        assert len(set(input_ids)) == len(input_ids) and set(T5_EXPECTED) == set(input_ids)
        value_of = {r: v for r, _, v, _ in T5_ROWS}
        key_of = {r: k for r, k, _, _ in T5_ROWS}
        numeric = {r: v for r, v in value_of.items() if _is_valid_number(v)}
        # design guard: valid values are unique, so a value identifies its row
        assert len(set(numeric.values())) == len(numeric), "T5 design error: valid values must be unique"
        runs = [(label, t5_run(input_ids, key_of, numeric, kw, ep)) for label, kw, ep in T5_PATHS]

        def per_path(ids):
            return " | ".join(f"[{label}] " + ", ".join(f"{r}={run['state'](r)}" for r in ids)
                              for label, run in runs)

        def all_ok(ids):
            return all(run["row_ok"](r) for _, run in runs for r in ids)

        ev_reason = line_of(STANDARDIZE, "reasons = [\"missing_molecular_key\" if km else reason")
        ev_parse = line_of(STANDARDIZE, "def parse_measurement")
        ev_skip = line_of(STANDARDIZE, "if vals.empty:")
        ev_acc = line_of(STANDARDIZE, "return agg, flagged, accounting")
        expect = lambda ids: ", ".join(f"{r}={T5_EXPECTED[r] or 'used'}" for r in ids)  # noqa: E731

        with check("T5a"):
            ids = ["SYN-001", "SYN-002"]
            record("T5a", "a row with a missing grouping key (None, NaN) is explicitly excluded as "
                   "missing_molecular_key", f"{per_path(ids)}; expected {expect(ids)}",
                   "PASS" if all_ok(ids) else "KNOWN_GAP", ev_reason)
        with check("T5b"):
            ids = ["SYN-003", "SYN-004"]
            record("T5b", "a non-numeric measurement is explicitly excluded as invalid_measurement; "
                   "its valid companion is used", f"{per_path(ids)}; expected {expect(ids)}",
                   "PASS" if all_ok(ids) else "KNOWN_GAP", ev_parse)
        with check("T5c"):
            ids = ["SYN-005", "SYN-006"]
            in_agg = [f"[{label}] STRUCT-C in aggregate={'STRUCT-C' in list(run['agg']['key'])}"
                      for label, run in runs]
            no_group_row = not any("STRUCT-C" in list(run["agg"]["key"]) for _, run in runs)
            record("T5c", "every row of a group with no valid value is explicitly excluded with its own "
                   "reason, and the group gets no aggregate row and no second (group-level) record",
                   f"{per_path(ids)}; expected {expect(ids)}; {'; '.join(in_agg)}",
                   "PASS" if all_ok(ids) and no_group_row else "KNOWN_GAP", ev_skip)
        with check("T5d"):
            ids = ["SYN-007", "SYN-008", "SYN-012"]
            record("T5d", "every valid row of an all-valid group is used (by identity, not by count)",
                   per_path(ids), "PASS" if all_ok(ids) else "KNOWN_GAP",
                   line_of(STANDARDIZE, '"n_records": int(len(vals))'))
        with check("T5e"):
            ids = ["SYN-009", "SYN-010", "SYN-011"]
            record("T5e", "mixed group: its valid rows are used and its invalid row is explicitly excluded "
                   "as missing_measurement", f"{per_path(ids)}; expected {expect(ids)}",
                   "PASS" if all_ok(ids) else "KNOWN_GAP", ev_reason)
        with check("T5f"):
            parts, good = [], True
            for label, run in runs:
                used, excluded = run["used"], run["excluded"]
                accounted = Counter(used) + Counter(excluded)
                unaccounted = sorted(r for r in input_ids if accounted[r] == 0)
                double = sorted(r for r in input_ids if accounted[r] > 1)
                unknown = sorted(r for r in accounted if r not in input_ids)
                exact = accounted == Counter(input_ids)
                agree = Counter(used) == Counter(run["recovered"])
                n_used_agg = int(run["agg"]["n_records"].sum()) if len(run["agg"]) else 0
                n_eq = len(input_ids) == len(used) + len(excluded) and n_used_agg == len(used)
                overlap = sorted(set(used) & set(excluded))
                claimed = (sorted(set("|".join(run["agg"]["contributing_molecule_ids"]).split("|")) - {""})
                           if len(run["agg"]) else [])
                ok_path = (exact and agree and n_eq and not overlap and not run["misattributed"]
                           and not run["acc"]["violations"])
                good = good and ok_path
                parts.append(f"[{label}] N_input={len(input_ids)} N_used={len(used)} "
                             f"N_excluded={len(excluded)} sum(n_records)={n_used_agg}; used={sorted(used)}; "
                             f"excluded={sorted(excluded)}; used∩excluded={overlap}; "
                             f"unaccounted={unaccounted}; double-counted={double}; unknown={unknown}; "
                             f"accounting-used == aggregate-recovered used={agree}; "
                             f"misattributed={run['misattributed']}; multiset equal={exact}; "
                             f"contract violations={run['acc']['violations']}; "
                             f"[for comparison only] contributing_molecule_ids lists={claimed}")
            record("T5f", "identity accounting: every input row is in exactly one of {used, explicitly excluded}; "
                   "N_input = N_used + N_excluded; the used rows are exactly the rows behind the aggregates",
                   " || ".join(parts), "PASS" if good else "KNOWN_GAP",
                   f"{ev_reason}, {ev_skip}, {ev_acc}",
                   "used ids are read from the accounting output AND independently recovered from each "
                   "group's min/max/n_records (values are unique per row, at most two per group); the two must "
                   "agree; keys are compared with None/NaN as one 'missing' class; contributing_molecule_ids is "
                   "not used as the 'used' set because it also lists invalid rows (T6M)")
        with check("T5g"):
            parts, good = [], True
            for label, run in runs:
                acc = run["acc"]
                ev_x = evaluate_exclusions(acc["excluded"], input_ids, key_of, run["used"])
                wrong_reason = sorted(r for r, reason in acc["reasons"].items() if reason != T5_EXPECTED.get(r))
                wrong_ep = sorted(r for r, e in acc["endpoints"].items()
                                  if not (e == run["endpoint"] if run["endpoint"] is not None else e is None))
                same_frames = (run["plain"][0].equals(run["agg"]) and run["plain"][1].equals(run["flagged"])
                               and len(run["plain"]) == 2)
                ok_path = (not acc["violations"] and not any(ev_x.values()) and not wrong_reason
                           and not wrong_ep and same_frames)
                good = good and ok_path
                parts.append(f"[{label}] returned objects={len(run['result'])} (default call: {len(run['plain'])}); "
                             f"first two items equal to the default call={same_frames}; "
                             f"contract violations={acc['violations']}; identity check of reported exclusions: "
                             f"{ev_x}; wrong reasons={wrong_reason}; wrong endpoint labels={wrong_ep}")
            record("T5g", "the production code reports the identities of the rows it excludes (agreed contract: "
                   "return_accounting=True), each exactly once, under its own grouping key, with the "
                   "contract's reason; the default call keeps its 2-tuple",
                   " || ".join(parts), "PASS" if good else "KNOWN_GAP", ev_acc,
                   "row identity is the accounting's row_position mapped to this fixture's input order; "
                   "the audit reads the agreed accounting columns only and never builds the list itself")


# ---------------------------------------------------------------------------
# T6 provenance (T6M), representative metadata (T6R) and id format (T6I),
# tracked by input row identity through the T5 accounting output
# ---------------------------------------------------------------------------
T6_COLS = ("rid", "key", "standard_type", "pX", "assay_chembl_id", "document_chembl_id", "molecule_chembl_id",
           "canonical_smiles", "scaffold", "std_mw", "std_smiles_no_stereo")
T6_ROWS = [
    # rid       key          endpoint  pX         assay           document        molecule        representative fields
    ("SYN-601", "STRUCT-E", "IC50", "SYN-BAD", "SYN-ASSAY-2", "SYN-DOC-2", "SYN-MOL-2", "SYN-REP-2", "SYN-SCAF-2", 102.0, "SYN-NS-2"),
    ("SYN-602", "STRUCT-E", "IC50", 6.0,       "SYN-ASSAY-1", "SYN-DOC-1", "SYN-MOL-1", "SYN-REP-1", "SYN-SCAF-1", 101.0, "SYN-NS-1"),
    ("SYN-603", "STRUCT-E", "IC50", None,      "SYN-ASSAY-1", "SYN-DOC-4", "SYN-MOL-4", "SYN-REP-4", "SYN-SCAF-4", 104.0, "SYN-NS-4"),
    ("SYN-604", "STRUCT-E", "IC50", 6.4,       "SYN-ASSAY-3", "SYN-DOC-3", "SYN-MOL-3", "SYN-REP-3", "SYN-SCAF-3", 103.0, "SYN-NS-3"),
    ("SYN-605", "STRUCT-E", "IC50", 6.2,       "SYN-ASSAY-3", None,        "SYN-MOL-1", "SYN-REP-5", "SYN-SCAF-5", 105.0, "SYN-NS-5"),
    ("SYN-606", "STRUCT-G", "IC50", 7.0,       None,          None,        None,        None,        "SYN-SCAF-6", float("nan"), None),
    ("SYN-607", "STRUCT-G", "IC50", "SYN-X",   "SYN-ASSAY-7", "SYN-DOC-7", "SYN-MOL-7", "SYN-REP-7", "SYN-SCAF-7", 107.0, "SYN-NS-7"),
    ("SYN-608", None,       "IC50", 6.0,       "SYN-ASSAY-8", "SYN-DOC-8", "SYN-MOL-8", "SYN-REP-8", "SYN-SCAF-8", 108.0, "SYN-NS-8"),
    ("SYN-609", "STRUCT-C", "IC50", None,      "SYN-ASSAY-9", "SYN-DOC-9", "SYN-MOL-9", "SYN-REP-9", "SYN-SCAF-9", 109.0, "SYN-NS-9"),
    ("SYN-610", "STRUCT-E", "Ki",   7.5,       "SYN-ASSAY-10", "SYN-DOC-1", "SYN-MOL-10", "SYN-REP-10", "SYN-SCAF-10", 110.0, "SYN-NS-10"),
    ("SYN-611", "STRUCT-E", "Ki",   None,      "SYN-ASSAY-11", "SYN-DOC-11", "SYN-MOL-11", "SYN-REP-11", "SYN-SCAF-11", 111.0, "SYN-NS-11"),
]
# written down from the T5/T6 contracts, not read from the code: the rows whose value is used,
# and each group's representative (its first used row in input order)
T6_USED = {"SYN-602", "SYN-604", "SYN-605", "SYN-606", "SYN-610"}
T6_REPRESENTATIVE = {("STRUCT-E", "IC50"): "SYN-602", ("STRUCT-G", "IC50"): "SYN-606", ("STRUCT-E", "Ki"): "SYN-610"}
T6_PROV = (("assay_ids", "assay_chembl_id", "n_assays"), ("document_ids", "document_chembl_id", "n_documents"),
           ("contributing_molecule_ids", "molecule_chembl_id", None))
T6_META = ("molecule_chembl_id", "canonical_smiles", "scaffold", "std_mw", "std_smiles_no_stereo")
# key-only path: a single-endpoint frame (the IC50 rows), endpoint column dropped
T6_PATHS = (("default endpoint path", {}, None), ("endpoint_col=None", {"endpoint_col": None}, "IC50"))


def _present(v) -> bool:
    if v is None:
        return False
    try:
        return not bool(pd.isna(v))
    except (TypeError, ValueError):
        return True


def t6_expected(rows: list[dict], used: set, by_endpoint: bool) -> dict:
    """Expected provenance per group, computed from the fixture values of the used rows only."""
    out: dict = {}
    for r in rows:
        if r["rid"] not in used:
            continue
        g = (r["key"], r["standard_type"]) if by_endpoint else (r["key"],)
        e = out.setdefault(g, {col: set() for _, col, _ in T6_PROV})
        for _, col, _ in T6_PROV:
            if _present(r[col]):
                e[col].add(r[col])
    return out


def t6_split(listed: str) -> list[str]:
    return [] if listed == "" else listed.split("|")


def t6_compare(listed: str, want: set, source_of: dict) -> dict:
    """Production list vs the expected id set: missing ids, leaked ids (with the rows that hold
    them), repeated entries and order."""
    items = t6_split(listed)
    return dict(missing=sorted(want - set(items)),
                leaked={i: source_of.get(i, ["<no input row>"]) for i in sorted(set(items) - want)},
                repeated=sorted(i for i, n in Counter(items).items() if n > 1),
                unsorted=items != sorted(items))


def t6_run(kw, only_endpoint):
    rows = [dict(zip(T6_COLS, r)) for r in T6_ROWS if only_endpoint is None or r[2] == only_endpoint]
    df = pd.DataFrame(rows)
    if only_endpoint is not None:
        df = df.drop(columns=["standard_type"])
    agg, _, acc = aggregate_duplicates(df, value_col="pX", key_col="key", return_accounting=True, **kw)
    rids = [r["rid"] for r in rows]
    # row identity comes from row_position (input order), never from index labels
    used = {rids[p] for p, s in zip(acc["row_position"], acc["status"]) if s == "used"}
    if used != {r for r in T6_USED if r in rids}:
        raise AssertionError(f"T6 design error: accounting used rows {sorted(used)} differ from the fixture's")
    by_ep = only_endpoint is None
    groups = []
    for rec in agg.to_dict("records"):
        g = (rec["key"], rec["standard_type"]) if by_ep else (rec["key"],)
        groups.append((g, rec))
    exp = t6_expected(rows, used, by_ep)
    if sorted(g for g, _ in groups) != sorted(exp):
        raise AssertionError(f"T6 design error: groups {[g for g, _ in groups]} differ from {sorted(exp)}")
    return dict(rows=rows, rids=rids, used=used, groups=groups, exp=exp, by_ep=by_ep)


def t6_sources(rows, col, used):
    src: dict = {}
    for r in rows:
        if _present(r[col]):
            src.setdefault(r[col], []).append(f"{r['rid']}({'used' if r['rid'] in used else 'excluded'})")
    return src


def t6():
    tids = ("T6Ma", "T6Mb", "T6Mc", "T6Md", "T6Me", "T6Mf", "T6Mg", "T6Mh", "T6Mi", "T6Mj",
            "T6Ra", "T6Rb", "T6Rc", "T6Rd", "T6Ia", "T6Ib")
    with group(tids):
        assert len({r[0] for r in T6_ROWS}) == len(T6_ROWS)
        runs = [(label, t6_run(kw, ep)) for label, kw, ep in T6_PATHS]

        def per_group(run, fn):
            return "; ".join(f"{g}: {fn(g, rec)}" for g, rec in run["groups"])

        fields = (("T6Ma", "T6Mb", "assay_ids", "assay_chembl_id", 'rec["assay_ids"]'),
                  ("T6Mc", "T6Md", "document_ids", "document_chembl_id", 'rec["document_ids"]'),
                  ("T6Me", "T6Mf", "contributing_molecule_ids", "molecule_chembl_id",
                   'rec["contributing_molecule_ids"]'))
        for t_full, t_clean, out_col, in_col, needle in fields:
            ev = line_of(STANDARDIZE, needle)
            with check(t_full):
                obs, good = [], True
                for label, run in runs:
                    res = {g: t6_compare(rec[out_col], run["exp"][g][in_col], {})["missing"] for g, rec in run["groups"]}
                    good = good and not any(res.values())
                    obs.append(f"[{label}] " + per_group(run, lambda g, rec: f"{out_col}={rec[out_col]!r} "
                                                         f"missing used ids={res[g]}"))
                record(t_full, f"[T6M] {out_col} lists every distinct id of the group's used rows",
                       " | ".join(obs), "PASS" if good else "KNOWN_GAP", ev)
            with check(t_clean):
                obs, good = [], True
                for label, run in runs:
                    src = t6_sources(run["rows"], in_col, run["used"])
                    res = {g: t6_compare(rec[out_col], run["exp"][g][in_col], src)["leaked"]
                           for g, rec in run["groups"]}
                    good = good and not any(res.values())
                    obs.append(f"[{label}] " + per_group(run, lambda g, rec: f"leaked ids (source rows)={res[g]}"))
                record(t_clean, f"[T6M] {out_col} holds no id that is absent from the group's used rows "
                       f"(excluded rows, other groups)", " | ".join(obs), "PASS" if good else "KNOWN_GAP", ev)

        with check("T6Mg"):
            obs, good = [], True
            for label, run in runs:
                for g, rec in run["groups"]:
                    for out_col, in_col, cnt in T6_PROV:
                        if cnt is None:
                            continue
                        n_list = len(set(t6_split(rec[out_col])))
                        n_exp = len(run["exp"][g][in_col])
                        ok_ = int(rec[cnt]) == n_list == n_exp
                        good = good and ok_
                        obs.append(f"[{label}] {g} {cnt}={int(rec[cnt])} listed={n_list} expected={n_exp}")
            record("T6Mg", "[T6M] n_assays / n_documents equal the number of distinct listed ids, which equals the "
                   "number of distinct used-row ids", "; ".join(obs), "PASS" if good else "KNOWN_GAP",
                   line_of(STANDARDIZE, 'rec["n_assays"] = len(ids)'))
        with check("T6Mh"):
            obs, good = [], True
            for label, run in runs:
                rec = dict(run["groups"])[("STRUCT-E", "IC50") if run["by_ep"] else ("STRUCT-E",)]
                items = t6_split(rec["assay_ids"])
                ok_ = items.count("SYN-ASSAY-1") == 1 and int(rec["n_assays"]) == 2 and "SYN-ASSAY-2" not in items
                good = good and ok_
                obs.append(f"[{label}] assay_ids={rec['assay_ids']!r} n_assays={int(rec['n_assays'])} "
                           f"(SYN-ASSAY-1 on used SYN-602 and excluded SYN-603; expected 'SYN-ASSAY-1|SYN-ASSAY-3', 2)")
            record("T6Mh", "[T6M] an id shared by a used and an excluded row is listed once and counted once; the "
                   "excluded row adds nothing", "; ".join(obs), "PASS" if good else "KNOWN_GAP",
                   line_of(STANDARDIZE, 'rec["assay_ids"]'))
        with check("T6Mi"):
            obs, good = [], True
            for label, run in runs:
                rec = dict(run["groups"])[("STRUCT-G", "IC50") if run["by_ep"] else ("STRUCT-G",)]
                got = (rec["assay_ids"], int(rec["n_assays"]), rec["document_ids"], int(rec["n_documents"]),
                       rec["contributing_molecule_ids"])
                e_rec = dict(run["groups"])[("STRUCT-E", "IC50") if run["by_ep"] else ("STRUCT-E",)]
                ok_ = got == ("", 0, "", 0, "") and "SYN-DOC-4" not in t6_split(e_rec["document_ids"])
                good = good and ok_
                obs.append(f"[{label}] STRUCT-G (used SYN-606 has no ids, excluded SYN-607 has ids): {got}; "
                           f"STRUCT-E document_ids={e_rec['document_ids']!r} (used SYN-605 has no document id)")
            record("T6Mi", "[T6M] missing ids are not listed; when no used row has an id the list is '' and the "
                   "count 0, and no excluded row's id fills the gap (masking)", "; ".join(obs),
                   "PASS" if good else "KNOWN_GAP", line_of(STANDARDIZE, "used_pos = list(vals.index)"))
        with check("T6Mj"):
            obs, good = [], True
            for label, run in runs:
                for g, rec in run["groups"]:
                    for out_col, in_col, cnt in T6_PROV:
                        want = "|".join(sorted(run["exp"][g][in_col]))
                        ok_ = rec[out_col] == want and (cnt is None or int(rec[cnt]) == len(run["exp"][g][in_col]))
                        good = good and ok_
                        if not ok_:
                            obs.append(f"[{label}] {g} {out_col}={rec[out_col]!r} expected {want!r}")
            record("T6Mj", "[T6M] every provenance string and count equals the one computed independently from "
                   "the fixture values of the used rows (exact, sorted, distinct)",
                   "; ".join(obs) or "all groups, both paths: exact match", "PASS" if good else "KNOWN_GAP",
                   line_of(STANDARDIZE, "def _id_list"))

        ev_r = line_of(STANDARDIZE, "rep_pos = used_pos[0]")
        for tid, col in (("T6Ra", "molecule_chembl_id"), ("T6Rb", "canonical_smiles"), ("T6Rc", "scaffold")):
            with check(tid):
                obs, good = [], True
                for label, run in runs:
                    by_rid = {r["rid"]: r for r in run["rows"]}
                    for g, rec in run["groups"]:
                        want_rid = T6_REPRESENTATIVE[g if run["by_ep"] else (g[0], "IC50")]
                        want = by_rid[want_rid][col]
                        same = (rec[col] == want) if _present(want) else not _present(rec[col])
                        holders = [r["rid"] for r in run["rows"] if _present(r[col]) and r[col] == rec[col]]
                        good = good and same
                        obs.append(f"[{label}] {g} {col}={rec[col]!r} expected from {want_rid} ({want!r}); "
                                   f"rows holding it={holders}")
                record(tid, f"[T6R] {col} is copied as stored from the group's first used row in input order",
                       "; ".join(obs), "PASS" if good else "KNOWN_GAP", ev_r)
        with check("T6Rd"):
            obs, good = [], True
            for label, run in runs:
                by_rid = {r["rid"]: r for r in run["rows"]}
                for g, rec in run["groups"]:
                    want_rid = T6_REPRESENTATIVE[g if run["by_ep"] else (g[0], "IC50")]
                    pos = rec.get("representative_row_position")
                    pos_ok = pos is not None and 0 <= int(pos) < len(run["rids"]) and run["rids"][int(pos)] == want_rid
                    src = by_rid[want_rid]
                    fields_ok = all(((rec[c] == src[c]) if _present(src[c]) else not _present(rec[c]))
                                    for c in T6_META)
                    good = good and pos_ok and fields_ok
                    obs.append(f"[{label}] {g} representative_row_position={pos} -> "
                               f"{run['rids'][int(pos)] if pos_ok else '?'} (expected {want_rid}); "
                               f"all five fields from it, missing kept={fields_ok}")
            record("T6Rd", "[T6R] representative_row_position is the input position of the first used row, and "
                   "all five carried fields (std_mw, std_smiles_no_stereo included) come from that row, missing "
                   "values kept, nothing filled from other rows", "; ".join(obs), "PASS" if good else "KNOWN_GAP",
                   line_of(STANDARDIZE, 'rec["representative_row_position"]'))

        ev_i = line_of(STANDARDIZE, "def _validate_ids")

        def id_frame(col, values):
            rows = [dict(key="STRUCT-I", standard_type="IC50", pX=6.0 + i / 10, assay_chembl_id="SYN-ASSAY-I",
                         document_chembl_id="SYN-DOC-I", molecule_chembl_id="SYN-MOL-I") for i in range(len(values))]
            df = pd.DataFrame(rows)
            df[col] = pd.Series(list(values), dtype=object)
            return df

        with check("T6Ia"):
            bad = (("empty", ""), ("whitespace", "   "), ("separator", "SYN-A|B"), ("int", 7), ("float", 7.5),
                   ("bool", True))
            obs, good = [], True
            for col in ("assay_chembl_id", "document_chembl_id", "molecule_chembl_id"):
                for name, v in bad:
                    try:
                        aggregate_duplicates(id_frame(col, ["SYN-OK", v]), value_col="pX", key_col="key")
                        outcome, ok_ = "accepted", False
                    except ValueError as exc:
                        ok_ = f"'{col}'" in str(exc) and "row_position=1" in str(exc)
                        outcome = "ValueError naming column and row" if ok_ else f"ValueError without diagnosis: {exc}"
                    good = good and ok_
                    if not ok_ or col == "assay_chembl_id":
                        obs.append(f"{col} {name} {v!r}: {outcome}")
            record("T6Ia", "[T6I] an empty, whitespace-only, separator-containing or non-string id is refused "
                   "with a ValueError naming the column and the row", "; ".join(obs) +
                   ("; document/molecule columns: same" if good else ""), "PASS" if good else "KNOWN_GAP", ev_i)
        with check("T6Ib"):
            cases = (("null ids ignored", ["SYN-A", None, float("nan"), pd.NA], "SYN-A", 1),
                     ("string '7' kept", ["7"], "7", 1),
                     ("case kept", ["SYN-a", "SYN-A"], "SYN-A|SYN-a", 2),
                     ("whitespace kept", [" SYN-A", "SYN-A"], " SYN-A|SYN-A", 2))
            obs, good = [], True
            for name, vals, want, n in cases:
                try:
                    a, _ = aggregate_duplicates(id_frame("assay_chembl_id", vals), value_col="pX", key_col="key")
                    got = (a["assay_ids"].iloc[0], int(a["n_assays"].iloc[0]))
                except ValueError as exc:
                    got = f"ValueError: {exc}"
                ok_ = got == (want, n)
                good = good and ok_
                obs.append(f"{name}: {got} (expected {(want, n)})")
            record("T6Ib", "[T6I] valid ids are kept exactly as given (no conversion, case or whitespace "
                   "normalisation); null ids are ignored", "; ".join(obs), "PASS" if good else "KNOWN_GAP", ev_i)


# ---------------------------------------------------------------------------
# T7e helpers: the seed contract of scaffold_split_indices, checked statically
# (signature, body, docstring) and dynamically (same split for every seed)
# ---------------------------------------------------------------------------
T7E_SEEDS = (0, 1, 2, 42, 12345)
T7E_FIXTURES = (
    ["SCAF-1", "SCAF-2", "SCAF-1", "SCAF-3", "SCAF-2", "SCAF-1", "SCAF-4", "SCAF-2", "SCAF-3", "SCAF-1", "SCAF-5"],
    ["SCAF-A", "SCAF-B", "SCAF-C", "SCAF-D"],                      # all ties
    # ties; the former None/"" entries are replaced because missing/empty labels are rejected (T7f)
    ["SCAF-Z", "SCAF-Y", "SCAF-Z", "SCAF-Y", "SCAF-X", "SCAF-W", "SCAF-V"],
    # three equal-sized non-empty groups (replaces the equal-group scenario the old None/"" fixture gave);
    # all valid under T7f, exercises deterministic tie-breaking with n_folds 2 and 3
    ["SCAF-P", "SCAF-Q", "SCAF-R", "SCAF-P", "SCAF-Q", "SCAF-R"],
)
# a statement that the parameter is deliberately without effect; the bare word "seed" is not enough
T7E_INEFFECTIVE = re.compile(r"no effect|not used|unused|does not use|does not affect|ignored")


def seed_contract_static(source: str, fname: str = "scaffold_split_indices") -> dict:
    fdef = next(n for n in ast.walk(ast.parse(source)) if isinstance(n, ast.FunctionDef) and n.name == fname)
    params = [a.arg for a in fdef.args.args + fdef.args.kwonlyargs]
    doc = ast.get_docstring(fdef) or ""
    body = fdef.body[1:] if doc else fdef.body
    uses = sorted({n.lineno for stmt in body for n in ast.walk(stmt) if isinstance(n, ast.Name) and n.id == "seed"})
    sentences = re.split(r"(?<=\.)\s+", " ".join(doc.split()))
    explicit = [s for s in sentences if re.search(r"\bseed\b", s) and T7E_INEFFECTIVE.search(s)]
    return dict(in_signature="seed" in params, body_uses=uses, documented_ineffective=bool(explicit),
                statement=explicit[0] if explicit else "", lines=(fdef.lineno, fdef.end_lineno))


def seed_contract_dynamic(fn) -> dict:
    differing, unstable = [], []
    for k, labels in enumerate(T7E_FIXTURES):
        for n_folds in (2, 3):
            ref = fn(list(labels), n_folds=n_folds, seed=0)
            if fn(list(labels), n_folds=n_folds, seed=0) != ref:
                unstable.append((k, n_folds))
            if fn(list(labels), n_folds=n_folds) != ref:
                differing.append((k, n_folds, "default"))
            differing += [(k, n_folds, s) for s in T7E_SEEDS if fn(list(labels), n_folds=n_folds, seed=s) != ref]
    return dict(same_for_all_seeds=not differing, repeat_identical=not unstable, differing=differing,
                unstable=unstable)


# ---------------------------------------------------------------------------
# T10 helpers: parse the unit-step detail and compare it with an expectation
# written by hand from the ORIGINAL unit/value of every fixture row
# ---------------------------------------------------------------------------
def parse_unit_detail(detail: str):
    """Agreed format: "unsupported units: [names] (N row(s)); missing units: N row(s);
    invalid values with a supported unit: N row(s)", non-empty parts only, in that order.
    Returns the parts, or None when the text does not follow the format."""
    out = dict(unsupported=[], n_unsupported=0, n_missing=0, n_invalid=0)
    rest = detail
    m = re.match(r"unsupported units: (\[.*\]) \((\d+) row\(s\)\)(?:; |$)", rest)
    if m:
        try:
            out["unsupported"] = ast.literal_eval(m.group(1))
        except (ValueError, SyntaxError):
            return None
        out["n_unsupported"] = int(m.group(2))
        rest = rest[m.end():]
    m = re.match(r"missing units: (\d+) row\(s\)(?:; |$)", rest)
    if m:
        out["n_missing"] = int(m.group(1))
        rest = rest[m.end():]
    m = re.match(r"invalid values with a supported unit: (\d+) row\(s\)$", rest)
    if m:
        out["n_invalid"] = int(m.group(1))
        rest = rest[m.end():]
    return out if rest == "" else None


def t10_problems(detail, n_removed, survivors, value_nM, exp) -> list[str]:
    parsed = parse_unit_detail(detail)
    if parsed is None:
        return [f"detail does not follow the agreed format: {detail!r}"]
    problems = [f"{k}: got {parsed[k]!r}, expected {exp[k]!r}"
                for k in ("unsupported", "n_unsupported", "n_missing", "n_invalid") if parsed[k] != exp[k]]
    total = parsed["n_unsupported"] + parsed["n_missing"] + parsed["n_invalid"]
    if total != n_removed:
        problems.append(f"category counts add up to {total}, but the step removed {n_removed}")
    want_removed = exp["n_unsupported"] + exp["n_missing"] + exp["n_invalid"]
    if n_removed != want_removed:
        problems.append(f"removed {n_removed} rows, expected {want_removed} distinct rejected rows")
    if survivors != exp["survivors"]:
        problems.append(f"survivors {survivors}, expected {exp['survivors']}")
    if value_nM != exp["value_nM"]:
        problems.append(f"value_nM {value_nM}, expected {exp['value_nM']}")
    return problems


def t10_unit_step(rows):
    df = pd.DataFrame(rows)
    for c in ("standard_units", "standard_value"):     # keep every raw value as given
        df[c] = pd.Series([r[c] for r in rows], dtype=object)
    log = FilterLog()
    out = basic_activity_filters(df, log, endpoint="IC50")
    step = [s for s in log.steps if s.name == "convertible concentration unit"][0]
    return step, out


def t10_exp(unsupported, n_unsupported, n_missing, n_invalid, survivors, value_nM):
    return dict(unsupported=unsupported, n_unsupported=n_unsupported, n_missing=n_missing, n_invalid=n_invalid,
                survivors=survivors, value_nM=value_nM)


# T10b2/b3/b6: hand-written expectation from the original units of the existing fixtures
T10B_EXPECTED = {
    "T10b2": t10_exp(["SYN-UNIT-X"], 1, 0, 0, ["SYN-001"], [1.0]),
    "T10b3": t10_exp(["SYN-UNIT-X"], 1, 0, 0, ["SYN-001"], [1000.0]),
    "T10b6": t10_exp(["SYN-UNIT-X", "SYN-UNIT-Y"], 2, 0, 0, ["SYN-001"], [1.0]),
}
# new T10 checks: (rows, expectation); every row's category is written next to it
T10_NEW = {
    "T10d": ([row(1, value=50.0),                             # valid -> survives, 50 nM
              row(2, units="SYN-UNIT-X"),                     # unsupported unit
              row(3, value=0.0), row(4, value=-2.0),          # invalid values (not positive)
              row(5, value="SYN-NOT-A-NUMBER"),               # invalid value (not numeric)
              row(6, value=float("inf"))],                    # invalid value (not finite)
             t10_exp(["SYN-UNIT-X"], 1, 0, 4, ["SYN-001"], [50.0])),
    "T10e": ([row(1, value=50.0),                             # valid
              row(2, units=None), row(3, units=float("nan")), row(4, units=pd.NA),
              row(5, units=""), row(6, units="   "),          # five missing units
              row(7, units="None")],                          # the TEXT "None": a real, unsupported unit
             t10_exp(["None"], 1, 5, 0, ["SYN-001"], [50.0])),
    "T10f": ([row(1, value=50.0), row(2, value=2.0, units="uM"),   # two valid rows
              row(3, units="SYN-UNIT-X"), row(4, units="SYN-UNIT-X"),  # one name, two rows
              row(5, value=-1.0, units="SYN-UNIT-Y"),         # bad unit AND bad value: one row, unit reason
              row(6, units=None, value="SYN-NOT-A-NUMBER"),   # missing unit AND bad value: one row, unit reason
              row(7, value=0.0)],                             # invalid value
             t10_exp(["SYN-UNIT-X", "SYN-UNIT-Y"], 3, 1, 1, ["SYN-001", "SYN-002"], [50.0, 2000.0])),
}


# ---------------------------------------------------------------------------
# T7f helpers: missing/empty scaffold labels must be rejected with their positions
# ---------------------------------------------------------------------------
T7F_MISSING = (("None", None), ("np.nan", np.nan), ("pd.NA", pd.NA), ("pd.NaT", pd.NaT),
               ("''", ""), ("' '", " "), ("'\\t\\n'", "\t\n"), ("int 7 (non-string)", 7))
T7F_WORDING = re.compile(r"missing\s*(/|or)\s*empty", re.I)
# valid inputs with folds written by hand (greedy largest-first, ties by label, labels used as given)
T7F_VALID = (
    (["SCAF-1", "SCAF-2", "SCAF-1", "SCAF-3", "SCAF-2", "SCAF-1", "SCAF-4", "SCAF-2", "SCAF-3", "SCAF-1",
      "SCAF-5"], 3, [[0, 2, 5, 9], [1, 4, 7, 10], [3, 8, 6]]),
    (["SCAF-B", "SCAF-A", "SCAF-B", " SCAF-A"], 2, [[0, 2], [3, 1]]),   # " SCAF-A" is its own label
    (["SCAF-A", "SCAF-B", "SCAF-C", "SCAF-D"], 2, [[0, 2], [1, 3]]),
)


def t7f_positions(msg: str):
    """Integers named after the word 'position' in an error message, or None."""
    m = re.search(r"position", msg, re.I)
    return None if not m else {int(x) for x in re.findall(r"(?<![\w.\-])(\d+)(?![\w.])", msg[m.end():])}


def t7f_rejection(fn, labels, bad: set) -> str:
    """'ok' when fn raises ValueError saying a missing/empty scaffold was found, naming every bad
    position and no good one; otherwise a description of what happened."""
    try:
        res = fn(list(labels), n_folds=3)
    except ValueError as exc:
        msg = str(exc)
        pos = t7f_positions(msg)
        good = set(range(len(labels))) - bad
        if not (T7F_WORDING.search(msg) and "scaffold" in msg.lower()):
            return f"ValueError without missing/empty scaffold wording: {msg!r}"
        if pos is None or not bad <= pos or pos & good:
            return f"positions named {sorted(pos) if pos is not None else None}, expected {sorted(bad)}: {msg!r}"
        return "ok"
    except Exception as exc:  # noqa: BLE001
        return f"wrong exception {type(exc).__name__}: {exc}"
    return f"accepted, returned {res}"


def t7f_evaluate(fn) -> dict:
    per_kind = {name: t7f_rejection(fn, ["SCAF-1", v, "SCAF-2"], {1}) for name, v in T7F_MISSING}
    combined = t7f_rejection(fn, ["SCAF-1", None, "SCAF-2", "", "SCAF-3", " ", np.nan], {1, 3, 5, 6})
    valid = {}
    for k, (labels, n, want) in enumerate(T7F_VALID):
        try:
            got = fn(list(labels), n_folds=n)
        except Exception as exc:  # noqa: BLE001
            got = f"{type(exc).__name__}: {exc}"
        valid[k] = "ok" if got == want else f"got {got}, expected {want}"
    problems = [f"{k}: {v}" for k, v in per_kind.items() if v != "ok"]
    problems += [] if combined == "ok" else [f"combined: {combined}"]
    problems += [f"valid fixture {k}: {v}" for k, v in valid.items() if v != "ok"]
    return dict(per_kind=per_kind, combined=combined, valid=valid, problems=problems)


# ---------------------------------------------------------------------------
# T7h helpers: who calls, imports or references the splitter
# ---------------------------------------------------------------------------
T7H_NAME = "scaffold_split_indices"


def t7h_scan(sources: dict) -> dict:
    """sources: {path: text}. Calls (direct, attribute, through an import alias), from-imports and
    other references (name used as a value, attribute access, string constants such as getattr
    arguments). The function definition itself, including its own body (for example its error
    message), is not a reference."""
    found = dict(calls=[], imports=[], refs=[])
    for path, text in sources.items():
        tree = ast.parse(text)
        aliases = {T7H_NAME}
        for n in ast.walk(tree):
            if isinstance(n, ast.ImportFrom):
                for a in n.names:
                    if a.name == T7H_NAME:
                        found["imports"].append(f"{path}:{n.lineno}")
                        aliases.add(a.asname or a.name)
        call_funcs = set()
        for n in ast.walk(tree):
            if isinstance(n, ast.Call):
                f = n.func
                if (isinstance(f, ast.Name) and f.id in aliases) or (isinstance(f, ast.Attribute)
                                                                     and f.attr == T7H_NAME):
                    found["calls"].append(f"{path}:{n.lineno}")
                    call_funcs.add(id(f))
        docs = {id(b[0].value) for b in [getattr(n, "body", None) for n in ast.walk(tree)]
                if isinstance(b, list) and b and isinstance(b[0], ast.Expr)
                and isinstance(b[0].value, ast.Constant)}
        own = {id(m) for d in ast.walk(tree) if isinstance(d, ast.FunctionDef) and d.name == T7H_NAME
               for m in ast.walk(d)}
        for n in ast.walk(tree):
            if id(n) in call_funcs or id(n) in own:
                continue
            if (isinstance(n, ast.Name) and n.id in aliases and isinstance(n.ctx, ast.Load)) or \
               (isinstance(n, ast.Attribute) and n.attr == T7H_NAME) or \
               (isinstance(n, ast.Constant) and isinstance(n.value, str) and T7H_NAME in n.value
                    and id(n) not in docs):
                found["refs"].append(f"{path}:{n.lineno}")
    return found


def t7h_contract(fn) -> dict:
    """Independent check of the fold-count (cross-validation) contract of a scaffold splitter.
    Every expectation is written here, not read back from fn. Returns {problems, numpy_accepted, valid_ok}."""
    g3 = ["SCAF-A", "SCAF-B", "SCAF-C"]            # three distinct groups

    def kind(labels, n):
        try:
            return "ok", fn(list(labels), n_folds=n)
        except TypeError as e:
            return "TypeError", str(e)
        except ValueError as e:
            return "ValueError", str(e)
        except Exception as e:  # noqa: BLE001
            return f"wrong {type(e).__name__}", str(e)

    problems = []
    for name, n in (("float 2.0", 2.0), ("fraction 2.5", 2.5), ("str '2'", "2"), ("None", None),
                    ("bool True", True), ("bool False", False), ("np.bool_", np.bool_(True))):
        k, _ = kind(g3, n)
        if k != "TypeError":
            problems.append(f"n_folds {name}: {k} (expected TypeError)")
    for n in (0, -1, 1):
        k, info = kind(g3, n)
        if k != "ValueError" or str(n) not in info:
            problems.append(f"n_folds {n}: {k} / {info!r} (expected ValueError naming {n})")
    numpy_accepted = {}
    for name, n in (("np.int64", np.int64(2)), ("np.int32", np.int32(3)), ("np.uint8", np.uint8(2))):
        k, folds = kind(g3, n)
        numpy_accepted[name] = k
        if k != "ok" or len(folds) != int(n):
            problems.append(f"n_folds {name}: {k}, folds={folds}")
    k, info = kind([], 2)
    if k != "ValueError" or "0 distinct scaffold group" not in info:
        problems.append(f"empty input: {k} / {info!r}")
    for labels, n in ((["SCAF-A", "SCAF-A"], 2), (["SCAF-A", "SCAF-B"], 3)):
        k, info = kind(labels, n)
        ng = len(set(labels))
        if k != "ValueError" or str(n) not in info or str(ng) not in info:
            problems.append(f"{ng} group(s), n_folds {n}: {k} / {info!r} (expected ValueError naming both)")
    valid_ok = True
    for labels, n in ((["SCAF-A", "SCAF-B", "SCAF-C"], 3),
                      ([f"SCAF-{i}" for i in range(7)] + ["SCAF-0", "SCAF-1"], 3),
                      (["SCAF-1", "SCAF-1", "SCAF-2"], 2)):
        k, folds = kind(labels, n)
        if k != "ok":
            valid_ok = False
            problems.append(f"valid (groups>=n_folds={n}): raised {k} / {folds!r}")
        elif len(folds) != n or any(not f for f in folds) or \
                sorted(i for f in folds for i in f) != list(range(len(labels))):
            valid_ok = False
            problems.append(f"valid n_folds={n}: folds={folds} (need {n} non-empty, full coverage)")
    return dict(problems=problems, numpy_accepted=numpy_accepted, valid_ok=valid_ok)


# ---------------------------------------------------------------------------
# T8b helpers: the two D-005 tables (canonical register + execution guide) must not conflict
# ---------------------------------------------------------------------------
def _d005_table_numbers(section: str) -> set:
    """Threshold boundary integers from the markdown table rows of a section. Only threshold
    expressions (>= N / <= N / < N / N-N) on table lines ('|' rows) are read, so a header label
    such as 'KPC-2', prose like 'Phases 3-12', and nearby parameter counts never leak in."""
    nums = set()
    for ln in section.splitlines():
        if not ln.lstrip().startswith("|"):
            continue
        nums |= {int(x) for x in re.findall(r"(?:>=|≥|<=|≤|<|>)\s*(\d+)", ln)}
        for a, b in re.findall(r"(\d+)\s*[-–]\s*(\d+)", ln):
            nums |= {int(a), int(b)}
    return nums


# per-band action keywords: for each band, every group must have one member present in BOTH documents.
# This compares the MEANING of each band's recommended action, not its wording, so a band whose action
# is rewritten into a different action (or a band that is dropped) is caught without a byte comparison.
# Per-band action contract, checked on the SAME TABLE ROW as the band (not section-wide):
#   require -- a list of groups; each group needs at least one member present in the action cell;
#   forbid  -- regexes that must NOT match the action cell (negations / opposite-meaning / "automatic"
#              phrasing). The two "proceed" bands forbid negations so an action cannot keep the
#              keyword "proceed" while saying "do not proceed"; the "<150" band legitimately contains
#              "not defensible", so instead it REQUIRES a conditional marker (consider / contingency /
#              "or reframe") and forbids unconditional/automatic pooling. This is a small, deterministic
#              contract, not a general NLU system.
_D005_NEG = (r"\bnot\b", r"\bnever\b", r"\bcannot\b", r"can't", r"\bno longer\b", r"\bwithout\b",
             r"do not", r"don't", r"\bavoid\b", r"\binstead of\b")
D005_BAND_SPEC = {
    ">=300": dict(require=[("proceed",), ("single-target", "single target")], forbid=list(_D005_NEG)),
    "150-299": dict(require=[("proceed",), ("reduce", "reduced"), ("capacity",), ("limitation",)],
                    forbid=list(_D005_NEG)),
    "<150": dict(require=[("not defensible",), ("d-004", "d004"),
                          ("consider", "contingency", "conditional", "or reframe", " or ", "reframe")],
                 forbid=[r"is the next step", r"is the only", r"will pool", r"must pool", r"\bmust\b",
                         r"\bautomatically\b", r"\bmandatory\b", r"unconditional", r"regardless"]),
}


def _d005_band_rows(section: str) -> list:
    """Ordered (normalised band, lower-case action cell) pairs from a section's markdown table rows,
    with repeats kept so a duplicated band can be detected."""
    rows = []
    for ln in section.splitlines():
        if not ln.lstrip().startswith("|"):
            continue
        cells = [c.strip() for c in ln.split("|")[1:-1]]
        if len(cells) < 2:
            continue
        key = (cells[0].replace(" ", "").replace("≥", ">=").replace("≤", "<=").replace("–", "-")
               .replace("—", "-"))
        if re.fullmatch(r">=\d+|<=\d+|<\d+|>\d+|\d+-\d+", key):
            rows.append((key, cells[1].lower()))
    return rows


def _d005_band_actions(section: str) -> dict:
    """{normalised band -> lower-case action cell}; last row wins if a band repeats."""
    return dict(_d005_band_rows(section))


def d005_align_problems(register_text: str, guide_text: str) -> dict:
    reg = d005_doc(register_text)
    reg_sec = register_text.split("## D-005", 1)[1].split("\n## ", 1)[0] if "## D-005" in register_text else ""
    guide_sec = guide_text.split("### 4.5", 1)[1].split("\n## ", 1)[0] if "### 4.5" in guide_text else ""
    reg_nums, guide_nums = _d005_table_numbers(reg_sec), _d005_table_numbers(guide_sec)
    reg_rows, guide_rows = _d005_band_rows(reg_sec), _d005_band_rows(guide_sec)
    reg_actions, guide_actions = dict(reg_rows), dict(guide_rows)
    problems = []
    if reg["status"] != "OPEN":
        problems.append(f"register D-005 status {reg['status']!r} != OPEN")
    if not reg_nums:
        problems.append("no D-005 table found in the register")
    if not guide_nums:
        problems.append("no section 4.5 table found in the execution guide")
    if reg_nums and guide_nums and reg_nums != guide_nums:
        problems.append(f"threshold boundaries differ: register={sorted(reg_nums)}, guide={sorted(guide_nums)}")
    # each table must list every band exactly once (a repeated band row is ambiguous)
    for name, rows in (("register", reg_rows), ("guide", guide_rows)):
        seen = [b for b, _ in rows]
        dups = sorted({b for b in seen if seen.count(b) > 1})
        if dups:
            problems.append(f"{name} lists the band(s) {dups} more than once")
    # each band's action is checked on its OWN row: required meaning present, forbidden meaning absent
    for band, spec in D005_BAND_SPEC.items():
        for name, actions in (("register", reg_actions), ("guide", guide_actions)):
            act = actions.get(band)
            if act is None:
                problems.append(f"{name} is missing the {band} decision band")
                continue
            for group in spec["require"]:
                if not any(tok in act for tok in group):
                    problems.append(f"{name} {band} action lacks any of {group}: {act!r}")
            for pat in spec["forbid"]:
                if re.search(pat, act):
                    problems.append(f"{name} {band} action contains the forbidden pattern {pat!r}: {act!r}")
    # belt-and-suspenders at section scope (the row checks above are the primary guard)
    if "D-004" not in guide_sec:
        problems.append("guide 4.5 does not reference the D-004 contingency")
    return dict(problems=problems, register_status=reg["status"], register_boundaries=sorted(reg_nums),
                guide_boundaries=sorted(guide_nums), register_bands=sorted(reg_actions),
                guide_bands=sorted(guide_actions))


# ---------------------------------------------------------------------------
# T8 helpers: the D-005 table parsed from the decision log, and the decision function
# ---------------------------------------------------------------------------
T8_COUNTS = {0: "<150", 149: "<150", 150: "150-299", 299: "150-299", 300: ">=300", 10000: ">=300"}
T8_INVALID = (("True", True, TypeError), ("False", False, TypeError), ("300.0", 300.0, TypeError),
              ("'300'", "300", TypeError), ("None", None, TypeError), ("NaN", float("nan"), TypeError),
              ("-1", -1, ValueError), ("-150", -150, ValueError))
T8_ALLOWED_CALLS = {"isinstance", "type", "TypeError", "ValueError", "D005Decision"}


def d005_doc(text: str) -> dict:
    sec = text.split("## D-005", 1)[1].split("\n## ", 1)[0]
    status = re.search(r"\*\*Status:\s*([A-Z_]+)\*\*", sec)
    rows = {}
    for ln in sec.splitlines():
        m = re.match(r"\|\s*(>=\s*\d+|\d+\s*-\s*\d+|<\s*\d+)\s*\|\s*(.+?)\s*\|\s*$", ln)
        if m:
            rows[re.sub(r"\s+", "", m.group(1))] = m.group(2)
    return dict(status=status.group(1) if status else None, rows=rows)


def d005_band_from_doc(rows: dict, n: int) -> str:
    """Expected band from the thresholds written in the parsed table (independent of the code)."""
    for band in rows:
        if band.startswith(">=") and n >= int(band[2:]):
            return band
        if band.startswith("<") and n < int(band[1:]):
            return band
        if "-" in band:
            lo, hi = (int(x) for x in band.split("-"))
            if lo <= n <= hi:
                return band
    return "no band"


def t8_purity(func_source: str) -> list[str]:
    fdef = next(n for n in ast.walk(ast.parse(func_source)) if isinstance(n, ast.FunctionDef))
    bad = []
    for n in ast.walk(fdef):
        if isinstance(n, ast.Call):
            name = n.func.id if isinstance(n.func, ast.Name) else ast.unparse(n.func)
            if name not in T8_ALLOWED_CALLS:
                bad.append(f"call {name}()")
        elif isinstance(n, (ast.Import, ast.ImportFrom, ast.Global, ast.Nonlocal)):
            bad.append(type(n).__name__)
    return bad


def t8_evaluate(fn, func_source: str, doc: dict) -> dict:
    rows = doc["rows"]
    problems = []
    if set(rows) != {">=300", "150-299", "<150"}:
        problems.append(f"documented bands parsed as {sorted(rows)}")
    fixture_vs_doc = {n: d005_band_from_doc(rows, n) for n in T8_COUNTS}
    if fixture_vs_doc != T8_COUNTS:
        problems.append(f"hand-written count fixture disagrees with the documented thresholds: {fixture_vs_doc}")
    got = {}
    for n, band in T8_COUNTS.items():
        try:
            r = fn(n)
            got[n] = (r.band, r.action == rows.get(band))
            if r.band != band or r.action != rows.get(band) or fn(n) != r:
                problems.append(f"{n}: band {r.band!r} (expected {band!r}), action matches doc={got[n][1]}")
        except Exception as exc:  # noqa: BLE001
            problems.append(f"{n}: raised {type(exc).__name__}: {exc}")
    try:
        r = fn(np.int64(300))
        if r.band != ">=300":
            problems.append(f"numpy int64 300 gave {r.band!r}")
    except Exception as exc:  # noqa: BLE001
        problems.append(f"numpy int64 300 raised {type(exc).__name__}")
    invalid = {}
    for name, v, exc_type in T8_INVALID:
        try:
            r = fn(v)
            invalid[name] = f"accepted -> {r}"
        except exc_type:
            invalid[name] = exc_type.__name__
        except Exception as exc:  # noqa: BLE001
            invalid[name] = f"wrong exception {type(exc).__name__}"
        if invalid[name] != exc_type.__name__:
            problems.append(f"invalid {name}: {invalid[name]} (expected {exc_type.__name__})")
    impure = t8_purity(func_source)
    if impure:
        problems.append(f"not pure: {impure}")
    return dict(bands={n: b for n, (b, _) in got.items()}, invalid=invalid, impure=impure, problems=problems)


def t8_guarded(fn, *args):
    """Run fn with socket connections and builtins.open replaced by recorders."""
    import builtins
    import socket
    attempts = []
    real_open, real_connect = builtins.open, socket.socket.connect

    def no_open(*a, **k):
        attempts.append("open")
        raise OSError("blocked by the audit")

    def no_connect(self, *a, **k):
        attempts.append("connect")
        raise OSError("blocked by the audit")
    builtins.open, socket.socket.connect = no_open, no_connect
    try:
        for a in args:
            try:
                fn(a)
            except OSError:   # raised by the recorders above; the attempt is already recorded
                pass
    finally:
        builtins.open, socket.socket.connect = real_open, real_connect
    return attempts


# ---------------------------------------------------------------------------
# T10c helpers: the two micro characters are explicit aliases; nothing is normalised
# ---------------------------------------------------------------------------
T10C_MICRO = (("U+00B5", "\u00b5M"), ("U+03BC", "\u03bcM"))
T10C_NOT_UNITS = (("fullwidth n U+FF4E + M (NFKC -> nM)", "\uff4eM"),
                  ("capital MU U+039C + M (lower() -> U+03BC)", "\u039cM"),
                  ("SQUARE MU M U+339B (NFKC -> U+03BC m)", "\u339b"),
                  ("U+00B5 + lower-case m (case kept)", "\u00b5m"),
                  ("U+03BC + lower-case m (case kept)", "\u03bcm"))


def t10c_conversion_problems(conv) -> list[str]:
    problems = []
    if [ord(u[0]) for _, u in T10C_MICRO] != [0xB5, 0x3BC]:
        problems.append("fixture codepoints are wrong")
    for v in (1.0, 0.5, 2.5, 1e-3, 7):
        got = {name: conv(v, u) for name, u in T10C_MICRO}
        for name, g in got.items():
            if g is None or not math.isclose(g, v * 1000.0, rel_tol=1e-12):
                problems.append(f"{name}: to_nM({v}) = {g!r}, expected {v * 1000.0!r}")
        if len(set(got.values())) != 1:
            problems.append(f"{v}: U+00B5 and U+03BC differ: {got}")
    for name, u in T10C_MICRO:
        for bad in (0.0, -1.0, "SYN-NOT-A-NUMBER", float("nan")):
            if conv(bad, u) is not None:
                problems.append(f"{name}: invalid value {bad!r} was converted")
    for name, u in T10C_NOT_UNITS:
        if conv(1.0, u) is not None:
            problems.append(f"{name} was converted (normalisation or case folding applied)")
    if conv(1.0, "uM") != 1000.0 or conv(1.0, "nM") != 1.0:
        problems.append("uM/nM changed")
    return problems


# ---------------------------------------------------------------------------
# T7 scaffold splitter (opaque labels only; RDKit is never called)
# ---------------------------------------------------------------------------
def t7():
    with group(("T7a", "T7b", "T7c", "T7d", "T7e", "T7f", "T7g", "T7h")):
        labels = ["SCAF-1", "SCAF-2", "SCAF-1", "SCAF-3", "SCAF-2", "SCAF-1", "SCAF-4",
                  "SCAF-2", "SCAF-3", "SCAF-1", "SCAF-5"]
        ev = line_of(STANDARDIZE, "def scaffold_split_indices")
        folds = scaffold_split_indices(labels, n_folds=3)
        flat = [i for f in folds for i in f]
        with check("T7a"):
            record("T7a", "every index is assigned exactly once (complete coverage)",
                   f"assigned={sorted(flat)}; n={len(labels)}",
                   "PASS" if sorted(flat) == list(range(len(labels))) else "KNOWN_GAP", ev)
        with check("T7b"):
            record("T7b", "no index appears twice",
                   f"duplicates={len(flat) - len(set(flat))}",
                   "PASS" if len(flat) == len(set(flat)) else "KNOWN_GAP", ev)
        with check("T7c"):
            where = {}
            for fi, f in enumerate(folds):
                for i in f:
                    where.setdefault(labels[i], set()).add(fi)
            crossing = {k: sorted(v) for k, v in where.items() if len(v) > 1}
            record("T7c", "no scaffold group is split across folds",
                   f"folds per group={ {k: sorted(v) for k, v in sorted(where.items())} }; crossing={crossing}",
                   "PASS" if not crossing else "KNOWN_GAP", ev)
        with check("T7d"):
            again = scaffold_split_indices(list(labels), n_folds=3)
            record("T7d", "identical input gives identical folds",
                   f"folds={folds}; repeat identical={again == folds}",
                   "PASS" if again == folds else "KNOWN_GAP", ev)
        with check("T7e"):
            st = seed_contract_static(STANDARDIZE.read_text(encoding="utf-8"))
            dy = seed_contract_dynamic(scaffold_split_indices)
            parts = dict(signature_keeps_seed=st["in_signature"], body_does_not_use_seed=not st["body_uses"],
                         documented_as_ineffective=st["documented_ineffective"],
                         same_split_for_seeds=dy["same_for_all_seeds"], repeat_identical=dy["repeat_identical"])
            record("T7e", "seed contract: the parameter stays in the signature, the body never uses it, the "
                   "docstring states that it has no effect, and every seed gives the same split",
                   f"{parts}; seed uses in the body (lines {st['lines'][0]}-{st['lines'][1]})="
                   f"{st['body_uses'] or 'none'}; documenting sentence={st['statement']!r}; seeds={T7E_SEEDS} "
                   f"on {len(T7E_FIXTURES)} fixtures x n_folds 2,3; differing={dy['differing']}",
                   "PASS" if all(parts.values()) else "KNOWN_GAP",
                   f"{line_of(STANDARDIZE, 'seed: int = 0')}, {line_of(STANDARDIZE, 'has no effect on the result')}",
                   "static scan: direct uses of the name 'seed' in the body (indirect access such as locals() "
                   "is not searched); the docstring must state ineffectiveness, the bare word 'seed' is not "
                   "enough")
        with check("T7f"):
            ev7f = t7f_evaluate(scaffold_split_indices)
            record("T7f", "missing or empty scaffold labels (None, NaN, NA, NaT, '', whitespace-only) and "
                   "non-string labels are rejected with a ValueError that says a missing/empty scaffold was "
                   "found and names its positions; no folds are returned; valid inputs give the hand-written "
                   "expected folds",
                   f"per kind={ev7f['per_kind']}; combined [None, '', ' ', NaN at 1,3,5,6]={ev7f['combined']}; "
                   f"valid fixtures={ev7f['valid']}; problems={ev7f['problems']}",
                   "PASS" if not ev7f["problems"] else "KNOWN_GAP",
                   f"{line_of(STANDARDIZE, 'missing/empty scaffold')}, {line_of(STANDARDIZE, 'bad = [i for i')}",
                   "positions are read as the integers after the word 'position' in the message; the "
                   "valid-input folds are hand-written for three fixtures, not proven for every input")
        with check("T7g"):
            c = t7h_contract(scaffold_split_indices)
            record("T7g", "fold-count contract: n_folds is an integer >= 2 (bool and np.bool_ raise "
                   "TypeError; 0/-1/1 raise ValueError naming the value; float/str/None raise TypeError); "
                   "the number of distinct scaffold groups must be >= n_folds, else a ValueError names both "
                   "counts; an empty input is rejected; on success exactly n_folds folds are returned and no "
                   "fold is empty; the valid-input distribution is unchanged",
                   f"numpy integer types accepted={c['numpy_accepted']}; valid split returns n_folds "
                   f"non-empty folds with full coverage={c['valid_ok']}; problems={c['problems']}",
                   "PASS" if not c["problems"] else "KNOWN_GAP",
                   f"{line_of(STANDARDIZE, 'n_folds must be an integer')}, "
                   f"{line_of(STANDARDIZE, 'distinct scaffold group(s) from')}",
                   "this is the function's input/output contract; whether a production step calls it and "
                   "reports fold sizes is a separate question, kept NOT CONFIRMED by T7h")
        with check("T7h"):
            files = sorted((ROOT / "src").rglob("*.py")) + sorted((ROOT / "scripts").rglob("*.py"))
            test_like = [q for q in files if q.parent.name == "scripts"
                         and (q.name.startswith("test_") or q.name.startswith("audit_"))]
            prod = [q for q in files if q not in test_like]
            scan_prod = t7h_scan({str(q.relative_to(ROOT)): q.read_text(encoding="utf-8") for q in prod})
            scan_test = t7h_scan({str(q.relative_to(ROOT)): q.read_text(encoding="utf-8") for q in test_like})
            n_prod = sum(len(v) for v in scan_prod.values())
            status = ("NOT CONFIRMED (no production caller, import or reference found)" if n_prod == 0
                      else "callers found; whether they report empty folds is not checked")
            record("T7h", "empty folds are reported to the user (needs a production caller and a reporting "
                   "contract)",
                   f"production scope=src/**/*.py + scripts/**/*.py without test_*/audit_* ({len(prod)} files): "
                   f"calls={scan_prod['calls'] or 'none'}, imports={scan_prod['imports'] or 'none'}, "
                   f"other references={scan_prod['refs'] or 'none'}; test/audit scope ({len(test_like)} files): "
                   f"calls={len(scan_test['calls'])}, imports={scan_test['imports'] or 'none'}; "
                   f"pipeline integration: {status}; the splitter itself reports nothing",
                   "SPEC_ONLY", line_of(STANDARDIZE, "Reports nothing"),
                   "static scan of src/ and scripts/ only (notebooks, other repositories and code built at run "
                   "time are not searched); a synthetic test is not evidence of pipeline integration; no "
                   "reporting contract exists, so an empty fold is not treated as an error here")


# ---------------------------------------------------------------------------
# T8 D-005 decision function (pure lookup; the decision itself stays OPEN)
# ---------------------------------------------------------------------------
def t8():
    with group(("T8",)):
        with check("T8"):
            doc = d005_doc(DECISIONS.read_text(encoding="utf-8"))
            tree = ast.parse(FILTERS.read_text(encoding="utf-8"))
            fdef = next(n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef) and n.name == "d005_decision")
            ev8 = t8_evaluate(d005_decision, ast.unparse(fdef), doc)
            attempts = t8_guarded(d005_decision, *T8_COUNTS)
            problems = ev8["problems"] + ([f"IO attempted: {attempts}"] if attempts else [])
            if doc["status"] != "OPEN":
                problems.append(f"D-005 status is {doc['status']!r}, expected OPEN")
            record("T8", "a pure D-005 decision function maps a count to the documented action (thresholds "
                   "and texts from the D-005 table); invalid counts are refused; D-005 itself stays OPEN",
                   f"bands={ev8['bands']}; invalid inputs={ev8['invalid']}; non-allowed calls in the body="
                   f"{ev8['impure'] or 'none'}; open/connect attempts={attempts or 'none'}; documented bands="
                   f"{sorted(doc['rows'])}; D-005 status={doc['status']}; problems={problems}",
                   "PASS" if not problems else "KNOWN_GAP",
                   f"{line_of(FILTERS, 'def d005_decision')}, {line_of(DECISIONS, '## D-005')}",
                   "the function is a lookup only; it is not called by any pipeline step, fetches nothing and "
                   "does not decide D-005, which needs the real compound count")


def t8b():
    with group(("T8b",)):
        with check("T8b"):
            al = d005_align_problems(DECISIONS.read_text(encoding="utf-8"), GUIDE.read_text(encoding="utf-8"))
            record("T8b", "the D-005 decision table is consistent between the canonical register "
                   "(SCIENTIFIC_DECISIONS.md) and the execution guide section 4.5: same threshold boundaries, "
                   "the register stays OPEN, and the guide presents the D-004 class-A-pooling contingency as a "
                   "conditional option, not as an automatic next step",
                   f"register status={al['register_status']}; register boundaries={al['register_boundaries']}; "
                   f"guide 4.5 boundaries={al['guide_boundaries']}; register bands={al['register_bands']}; "
                   f"guide bands={al['guide_bands']}; problems={al['problems']}",
                   "PASS" if not al["problems"] else "KNOWN_GAP",
                   f"{line_of(DECISIONS, '## D-005')}, {line_of(GUIDE, '### 4.5')}",
                   "structural comparison, not a byte comparison: threshold boundaries, the presence of every "
                   "band in both tables and per-band action keywords, plus the OPEN status and the conditional "
                   "D-004 wording; the register is canonical and its thresholds/actions are unchanged")


T8C_ACCEPT = {0: "<150", 149: "<150", 150: "150-299", 299: "150-299", 300: ">=300", 10000: ">=300",
              10 ** 30: ">=300"}
T8C_ACCEPT_NUMPY = (("np.int64", np.int64(150)), ("np.int32", np.int32(150)), ("np.uint8", np.uint8(150)),
                    ("np.uint64", np.uint64(150)))
T8C_VALUEERR = (("-1", -1), ("np.int64(-1)", np.int64(-1)))
T8C_TYPEERR = (("True", True), ("False", False), ("np.bool_(True)", np.bool_(True)),
               ("np.bool_(False)", np.bool_(False)), ("2.0", 2.0), ("2.5", 2.5), ("'150'", "150"),
               ("None", None), ("np.nan", float("nan")), ("pd.NA", pd.NA))


def t8c_contract(fn, doc_rows: dict) -> dict:
    """Call the production decision function directly across the integer API matrix. Accepted counts
    must give the documented band AND the canonical action text; np integers behave like Python ints;
    bool/np.bool_ and non-integral values raise TypeError; negatives raise ValueError."""
    problems, accepted = [], {}
    for n, band in list(T8C_ACCEPT.items()) + [(v, "150-299") for _, v in T8C_ACCEPT_NUMPY]:
        try:
            r = fn(n)
            accepted[f"{type(n).__name__}({int(n)})"] = r.band
            if r.band != band:
                problems.append(f"{n!r} ({type(n).__name__}): band {r.band!r}, expected {band!r}")
            elif r.action != doc_rows.get(band):
                problems.append(f"{n!r}: action does not match the canonical table for {band}")
            elif fn(n) != r:
                problems.append(f"{n!r}: not deterministic")
        except Exception as exc:  # noqa: BLE001
            problems.append(f"{n!r} ({type(n).__name__}) raised {type(exc).__name__}: {exc}")
    kinds = {}
    for name, v in T8C_VALUEERR:
        try:
            fn(v)
            kinds[name] = "no error"
        except ValueError:
            kinds[name] = "ValueError"
        except Exception as exc:  # noqa: BLE001
            kinds[name] = f"wrong {type(exc).__name__}"
        if kinds[name] != "ValueError":
            problems.append(f"{name}: {kinds[name]} (expected ValueError)")
    for name, v in T8C_TYPEERR:
        try:
            fn(v)
            kinds[name] = "no error"
        except TypeError:
            kinds[name] = "TypeError"
        except Exception as exc:  # noqa: BLE001
            kinds[name] = f"wrong {type(exc).__name__}"
        if kinds[name] != "TypeError":
            problems.append(f"{name}: {kinds[name]} (expected TypeError)")
    return dict(problems=problems, accepted=accepted, invalid=kinds)


def t8c():
    with group(("T8c",)):
        with check("T8c"):
            doc = d005_doc(DECISIONS.read_text(encoding="utf-8"))
            c = t8c_contract(d005_decision, doc["rows"])
            record("T8c", "d005_decision integer API contract (called directly): Python int, large int and "
                   "the NumPy integer family (int64/int32/uint8/uint64) are accepted and give the documented "
                   "band and canonical action; negatives raise ValueError; bool, np.bool_, float, str, None, "
                   "NaN and pd.NA raise TypeError",
                   f"accepted bands={c['accepted']}; invalid-input exceptions={c['invalid']}; "
                   f"problems={c['problems']}",
                   "PASS" if not c["problems"] else "KNOWN_GAP",
                   f"{line_of(FILTERS, 'def d005_decision')}, {line_of(FILTERS, 'numbers.Integral')}",
                   "exercises the live function, not its docstring or tests; action texts are taken from the "
                   "canonical register, so a doc edit that is not mirrored in the function is caught")


# ---------------------------------------------------------------------------
# T10 micro-sign handling and unit logging
# ---------------------------------------------------------------------------
T10B_MECHANISM = ("general behaviour, not specific to U+03BC: when any value in the frame converts, pandas "
                  "stores failed conversions as NaN, so the 'v is None' test never matches and the unit "
                  "names are lost (the removal itself is still counted)")


def t10():
    tids = ("T10a", "T10b1", "T10b2", "T10b3", "T10b4", "T10b5", "T10b6", "T10d", "T10e", "T10f", "T10c")
    with group(tids):
        micro_sign, greek_mu = "µM", "μM"
        ev = line_of(FILTERS, '"µM": 1e3')
        with check("T10a"):
            v1 = to_nM(1.0, micro_sign)
            record("T10a", "U+00B5 'µM' converts 1 µM to 1000 nM",
                   f"to_nM(1, U+00B5 M)={v1!r}", "PASS" if v1 == 1000.0 else "KNOWN_GAP", ev)

        # T10b: every row removed by the unit step has its unit named in the step detail.
        # Which units are unconvertible is taken from to_nM itself, so no conversion
        # policy for U+03BC is assumed here (that question is T10c).
        unsupported_x, unsupported_y = "SYN-UNIT-X", "SYN-UNIT-Y"
        cases = (("T10b1", "only one unsupported unit", [unsupported_x]),
                 ("T10b2", "nM mixed with an unsupported unit", ["nM", unsupported_x]),
                 ("T10b3", "U+00B5 µM mixed with an unsupported unit", [micro_sign, unsupported_x]),
                 ("T10b4", "U+03BC μM mixed with an unsupported unit", [greek_mu, unsupported_x]),
                 ("T10b5", "two unsupported units, nothing convertible", [unsupported_x, unsupported_y]),
                 ("T10b6", "nM mixed with two unsupported units", ["nM", unsupported_x, unsupported_y]))
        ev_cause = line_of(FILTERS, "def _unit_rejection_reason")

        def show(u):
            return u.encode("unicode_escape").decode("ascii")

        for tid, desc, units in cases:
            with check(tid):
                df = pd.DataFrame([row(i + 1, value=1.0, units=u) for i, u in enumerate(units)])
                log = FilterLog()
                out = basic_activity_filters(df, log, endpoint="IC50")
                step = [s for s in log.steps if s.name == "convertible concentration unit"][0]
                rejected = [u for u in units if to_nM(1.0, u) is None]
                named = {u: (u in step.detail) for u in sorted(set(rejected))}
                ok = step.n_removed == len(rejected) and all(named.values())
                strict = ""
                if tid in T10B_EXPECTED:   # exact expectation from the original units (this task's contract)
                    probs = t10_problems(step.detail, step.n_removed, list(out["id"]), list(out["value_nM"]),
                                         T10B_EXPECTED[tid])
                    ok = ok and not probs
                    strict = f"; exact detail/count/survivor check problems={probs}"
                record(tid, f"unit logging, {desc}: every removed row is counted and its unit is named in "
                       f"the log detail",
                       f"units={[show(u) for u in units]}; unconvertible per to_nM={[show(u) for u in rejected]}; "
                       f"survivors={list(out['id'])}; step removed={step.n_removed}; "
                       f"unit named in detail={ {show(u): v for u, v in named.items()} }; "
                       f"detail={step.detail.encode('unicode_escape').decode('ascii')!r}{strict}",
                       "PASS" if ok else "KNOWN_GAP",
                       f"{ev_cause}, {line_of(FILTERS, 'detail=_unit_step_detail(units, reasons)')}",
                       "" if ok else T10B_MECHANISM)
        new_desc = {
            "T10d": "an unsupported unit and an invalid value with a supported unit are reported in separate "
                    "categories; a supported unit is never named as unsupported",
            "T10e": "missing units (None, NaN, NA, '', whitespace) are counted as missing, never logged as "
                    "'None'/'nan'/'<NA>'; the text 'None' stays an unsupported unit",
            "T10f": "n_removed equals the number of distinct rejected rows and the sum of the category counts; "
                    "a row with a bad unit and a bad value is counted once, under its unit reason",
        }
        for tid, (rows_, exp) in T10_NEW.items():
            with check(tid):
                step, out = t10_unit_step(rows_)
                probs = t10_problems(step.detail, step.n_removed, list(out["id"]), list(out["value_nM"]), exp)
                if tid == "T10f" and step.n_before - step.n_after != step.n_removed:
                    probs.append("n_before - n_after != n_removed")
                record(tid, f"[T10 unit/value classification] {new_desc[tid]}",
                       f"units (repr)={[repr(r['standard_units']) for r in rows_]}; "
                       f"values={[r['standard_value'] for r in rows_]}; detail={show(step.detail)!r}; "
                       f"removed={step.n_removed}; survivors={list(out['id'])}; value_nM={list(out['value_nM'])}; "
                       f"problems={probs}", "PASS" if not probs else "KNOWN_GAP",
                       f"{ev_cause}, {line_of(FILTERS, 'def _unit_step_detail')}")
        with check("T10c"):
            conv = t10c_conversion_problems(to_nM)
            frame = {}
            for name, u in T10C_MICRO:
                st1, out1 = t10_unit_step([row(1, value=1.0, units=u), row(2, value=1.0, units="SYN-UNIT-X")])
                p1 = t10_problems(st1.detail, st1.n_removed, list(out1["id"]), list(out1["value_nM"]),
                                  t10_exp(["SYN-UNIT-X"], 1, 0, 0, ["SYN-001"], [1000.0]))
                st2, out2 = t10_unit_step([row(1, value=1.0, units=u), row(2, value=0.0, units=u)])
                p2 = t10_problems(st2.detail, st2.n_removed, list(out2["id"]), list(out2["value_nM"]),
                                  t10_exp([], 0, 0, 1, ["SYN-001"], [1000.0]))
                frame[name] = dict(mixed_with_unknown=p1 or "ok", invalid_value_category=p2 or "ok",
                                   detail=st1.detail)
            problems = conv + [f"{n}/{k}: {v}" for n, d in frame.items() for k, v in d.items()
                               if k != "detail" and v != "ok"]
            record("T10c", "U+00B5 and U+03BC micro + M are the same supported unit (1 -> 1000 nM), each checked "
                   "separately; a mixed frame with an unknown unit removes and logs only the unknown row; "
                   "no general Unicode normalisation or case folding is applied",
                   f"conversion problems={conv}; frames={frame}; not converted (as required)="
                   f"{[n for n, u in T10C_NOT_UNITS if to_nM(1.0, u) is None]}",
                   "PASS" if not problems else "KNOWN_GAP",
                   f"{ev}, {line_of(FILTERS, chr(34) + chr(92) + 'u03bcM' + chr(34) + ': 1e3')}",
                   "explicit alias list only; other look-alike characters are refused by design")


# ---------------------------------------------------------------------------
# Audit self-tests: synthetic checks of the AUDIT's own helpers (not of production
# code). They are not among the checks; a failure makes the exit code non-zero.
# ---------------------------------------------------------------------------
def selftest_error_isolation():
    global RESULTS
    saved = RESULTS
    RESULTS = []
    try:
        with group(("SELF-1", "SELF-2", "SELF-3")):
            with check("SELF-1"):
                raise RuntimeError("intentional failure inside one check")
            with check("SELF-2"):
                record("SELF-2", "independent later check", "recorded", "PASS", "self-test")
            # SELF-3 is never run -> must be reported as an error, not silently dropped
        with group(("SELF-4", "SELF-5")):
            raise RuntimeError("intentional failure in shared setup")
        got = sorted((r["tid"], r["cls"]) for r in RESULTS)
    finally:
        RESULTS = saved
    want = sorted([("SELF-1", "ERROR"), ("SELF-2", "PASS"), ("SELF-3", "ERROR"),
                   ("SELF-4", "ERROR"), ("SELF-5", "ERROR")])
    return got == want, f"entries={got}"


def selftest_key_comparison():
    nan = float("nan")
    cases = [((None, None), True), ((nan, nan), True), ((None, nan), True), ((pd.NA, nan), True),
             (("STRUCT-A", "STRUCT-A"), True), (("STRUCT-A", "STRUCT-B"), False),
             ((None, "STRUCT-A"), False), ((nan, "STRUCT-A"), False),
             (("", None), False), (("", nan), False), (("", ""), True)]
    bad = [(repr(a), repr(b)) for (a, b), want in cases if same_key(a, b) != want]
    return not bad, f"{len(cases)} comparisons; mismatches={bad}"


def selftest_recovery():
    numeric = {"SYN-001": 6.01, "SYN-002": 6.02, "SYN-004": 6.04, "SYN-007": 5.07}
    key_of = {"SYN-001": None, "SYN-002": float("nan"), "SYN-004": "STRUCT-N", "SYN-007": "STRUCT-D"}

    def frame(key, vals):
        return pd.DataFrame([dict(key=key, pX=sum(vals) / len(vals), pX_min=min(vals), pX_max=max(vals),
                                  n_records=len(vals))])

    # a future implementation that keeps one missing-key group: rows are USED, not misattributed
    used, mis = recover_used(frame(float("nan"), [6.01, 6.02]), numeric, key_of)
    ok1 = sorted(used) == ["SYN-001", "SYN-002"] and mis == []
    # a row reported under the wrong key IS detected
    used2, mis2 = recover_used(frame("STRUCT-D", [5.07, 6.04]), numeric, key_of)
    ok2 = mis2 == ["SYN-004"]
    # more than two valid values: refuses instead of guessing
    try:
        recover_used(frame("STRUCT-D", [5.07, 6.04, 6.01]), numeric, key_of)
        ok3 = False
    except AssertionError:
        ok3 = True
    return ok1 and ok2 and ok3, (f"missing-key group used={sorted(used)} misattributed={mis}; "
                                 f"wrong-key misattributed={mis2}; n>2 refused={ok3}")


def selftest_exclusion_evaluator():
    ids = ["SYN-A", "SYN-B", "SYN-C"]
    key_of = {"SYN-A": "K1", "SYN-B": None, "SYN-C": "K2"}
    used = ["SYN-A"]
    ev = lambda recs: evaluate_exclusions(recs, ids, key_of, used)  # noqa: E731
    exact = ev([("SYN-B", float("nan")), ("SYN-C", "K2")])
    dup = ev([("SYN-B", None), ("SYN-C", "K2"), ("SYN-C", "K2")])
    unknown = ev([("SYN-B", None), ("SYN-C", "K2"), ("SYN-Z", "K9")])
    wrong = ev([("SYN-B", None), ("SYN-C", "K1")])
    missing = ev([("SYN-B", None)])
    overlap = ev([("SYN-A", "K1"), ("SYN-B", None), ("SYN-C", "K2")])
    ok = (not any(exact.values()) and dup["duplicated"] == ["SYN-C"] and unknown["unknown"] == ["SYN-Z"]
          and wrong["wrong_group"] == ["SYN-C"] and missing["missing"] == ["SYN-C"]
          and overlap["also_used"] == ["SYN-A"])
    return ok, (f"exact={exact}; duplicated={dup['duplicated']}; unknown={unknown['unknown']}; "
                f"wrong_group={wrong['wrong_group']}; missing={missing['missing']}; also_used={overlap['also_used']}")


def selftest_accounting_reader():
    ids = ["SYN-A", "SYN-B", "SYN-C"]

    def acc(rows, cols=ACCOUNTING_CONTRACT):
        return (pd.DataFrame(), pd.DataFrame(), pd.DataFrame(rows, columns=list(cols)))

    good = read_accounting(acc([(0, "x", "K1", None, "used", None),
                                (1, "x", None, None, "excluded", "missing_molecular_key"),
                                (2, "y", "K2", None, "excluded", "invalid_measurement")]), ids)
    ok1 = (not good["violations"] and good["used"] == ["SYN-A"]
           and good["excluded"] == [("SYN-B", None), ("SYN-C", "K2")]
           and good["reasons"] == {"SYN-B": "missing_molecular_key", "SYN-C": "invalid_measurement"})
    bad = {
        "2-tuple": read_accounting((pd.DataFrame(), pd.DataFrame()), ids),
        "renamed column": read_accounting(acc([(0, "x", "K1", None, "used", None)],
                                              cols=("row_id",) + ACCOUNTING_CONTRACT[1:]), ids),
        "repeated position": read_accounting(acc([(0, "x", "K1", None, "used", None),
                                                  (0, "x", "K1", None, "used", None),
                                                  (2, "y", "K2", None, "used", None)]), ids),
        "unknown reason": read_accounting(acc([(0, "x", "K1", None, "used", None),
                                               (1, "x", None, None, "excluded", "other"),
                                               (2, "y", "K2", None, "used", None)]), ids),
        "used with a reason": read_accounting(acc([(0, "x", "K1", None, "used", "invalid_measurement"),
                                                   (1, "x", "K1", None, "used", None),
                                                   (2, "y", "K2", None, "used", None)]), ids),
        "bool position": read_accounting(acc([(True, "x", "K1", None, "used", None),
                                              (0, "x", "K1", None, "used", None),
                                              (2, "y", "K2", None, "used", None)]), ids),
    }
    refused = {k: bool(v["violations"]) for k, v in bad.items()}
    return ok1 and all(refused.values()), f"well-formed accepted={ok1}; malformed refused={refused}"


def selftest_t6_comparison():
    rows = [dict(rid="SYN-U1", key="K", standard_type="IC50", assay_chembl_id="SYN-A1"),
            dict(rid="SYN-U2", key="K", standard_type="IC50", assay_chembl_id=None),
            dict(rid="SYN-X1", key="K", standard_type="IC50", assay_chembl_id="SYN-A9"),
            dict(rid="SYN-U3", key="K", standard_type="Ki", assay_chembl_id="SYN-A2")]
    for r in rows:
        r.update(document_chembl_id=None, molecule_chembl_id=None)
    exp = t6_expected(rows, {"SYN-U1", "SYN-U2", "SYN-U3"}, by_endpoint=True)
    ok1 = exp[("K", "IC50")]["assay_chembl_id"] == {"SYN-A1"} and exp[("K", "Ki")]["assay_chembl_id"] == {"SYN-A2"}
    src = t6_sources(rows, "assay_chembl_id", {"SYN-U1", "SYN-U2", "SYN-U3"})
    clean = t6_compare("SYN-A1", {"SYN-A1"}, src)
    leak = t6_compare("SYN-A1|SYN-A9", {"SYN-A1"}, src)
    other = t6_compare("SYN-A1|SYN-A2", {"SYN-A1"}, src)
    miss = t6_compare("", {"SYN-A1"}, src)
    dup = t6_compare("SYN-A1|SYN-A1", {"SYN-A1"}, src)
    order = t6_compare("SYN-B|SYN-A", {"SYN-A", "SYN-B"}, src)
    ok2 = (not clean["missing"] and not clean["leaked"] and leak["leaked"] == {"SYN-A9": ["SYN-X1(excluded)"]}
           and other["leaked"] == {"SYN-A2": ["SYN-U3(used)"]} and miss["missing"] == ["SYN-A1"]
           and dup["repeated"] == ["SYN-A1"] and order["unsorted"])
    return ok1 and ok2, (f"expected per (key, endpoint)={ok1}; leak={leak['leaked']}; other-group={other['leaked']}; "
                         f"missing={miss['missing']}; repeated={dup['repeated']}; unsorted={order['unsorted']}")


def selftest_t7e_seed_contract():
    good = ('def scaffold_split_indices(scaffolds, n_folds=5, seed=0):\n    """Folds. `seed` is kept for API '
            'compatibility only; it has no effect on the result."""\n    return [list(scaffolds)]\n')
    no_doc = good.replace("`seed` is kept for API compatibility only; it has no effect on the result.", "")
    word_only = good.replace("it has no effect on the result", "it selects the random stream")
    body_use = good.replace("return [list(scaffolds)]", "return [list(scaffolds)[seed:]]")
    no_param = good.replace(", seed=0):", "):")
    st = {k: seed_contract_static(v) for k, v in dict(good=good, no_doc=no_doc, word_only=word_only,
                                                       body_use=body_use, no_param=no_param).items()}

    def seeded(scaffolds, n_folds=5, seed=0):   # broken reference: the split depends on seed
        folds = scaffold_split_indices(scaffolds, n_folds=n_folds)
        k = seed % n_folds
        return folds[k:] + folds[:k]
    ok_good = (st["good"]["in_signature"] and not st["good"]["body_uses"] and st["good"]["documented_ineffective"]
               and seed_contract_dynamic(scaffold_split_indices)["same_for_all_seeds"])
    caught = dict(missing_doc=not st["no_doc"]["documented_ineffective"],
                  bare_word_doc=not st["word_only"]["documented_ineffective"],
                  body_uses_seed=bool(st["body_use"]["body_uses"]),
                  param_removed=not st["no_param"]["in_signature"],
                  seed_changes_split=not seed_contract_dynamic(seeded)["same_for_all_seeds"])
    return ok_good and all(caught.values()), f"good contract accepted={ok_good}; corruptions caught={caught}"


def selftest_t10_unit_log():
    exp = t10_exp(["SYN-UNIT-X"], 1, 1, 1, ["SYN-001"], [1.0])
    good = "unsupported units: ['SYN-UNIT-X'] (1 row(s)); missing units: 1 row(s); " \
           "invalid values with a supported unit: 1 row(s)"
    cases = dict(
        lost_unit_name="missing units: 1 row(s); invalid values with a supported unit: 1 row(s)",
        old_nan_bug="",
        missing_logged_as_None="unsupported units: ['None', 'SYN-UNIT-X'] (2 row(s)); "
                               "invalid values with a supported unit: 1 row(s)",
        value_error_as_unit="unsupported units: ['SYN-UNIT-X', 'nM'] (2 row(s)); missing units: 1 row(s)",
        counts_do_not_add_up=good.replace("missing units: 1", "missing units: 2"),
        unparseable="unconvertible units seen: ['SYN-UNIT-X']",
    )
    ok_good = t10_problems(good, 3, ["SYN-001"], [1.0], exp) == []
    caught = {k: bool(t10_problems(v, 3, ["SYN-001"], [1.0], exp)) for k, v in cases.items()}
    caught["double_counted_row"] = bool(t10_problems(good, 4, ["SYN-001"], [1.0], exp))
    caught["survivor_changed"] = bool(t10_problems(good, 3, ["SYN-001"], [2.0], exp))
    return ok_good and all(caught.values()), f"good detail accepted={ok_good}; corruptions caught={caught}"


def selftest_t3_classifier():
    def f(rows):
        return pd.DataFrame(rows)

    outcomes = {}
    outcomes["merged"] = classify_t3(f([dict(key="K", pX=6.75, n_records=2)]))[0]
    outcomes["separate+labels"] = classify_t3(f([dict(key="K", standard_type="IC50", pX=6.0, n_records=1),
                                                 dict(key="K", standard_type="Ki", pX=7.5, n_records=1)]))[0]
    outcomes["separate, label lost"] = classify_t3(f([dict(key="K", pX=6.0, n_records=1),
                                                      dict(key="K", pX=7.5, n_records=1)]))[0]
    for name, rows in (("group holding both endpoints", [dict(key="K", standard_type="IC50|Ki", pX=6.0, n_records=1),
                                                          dict(key="K", standard_type="Ki", pX=7.5, n_records=1)]),
                       ("values swapped", [dict(key="K", standard_type="IC50", pX=7.5, n_records=1),
                                           dict(key="K", standard_type="Ki", pX=6.0, n_records=1)]),
                       ("unknown shape", [dict(key="K", pX=6.0, n_records=3)])):
        try:
            outcomes[name] = classify_t3(f(rows))[0]
        except AssertionError:
            outcomes[name] = "ERROR"
    refusal = (t3_refusal_accepted(ValueError("mixed endpoints"), None),
               t3_refusal_accepted(ValueError("mixed endpoints"), (ValueError, "endpoint")),
               t3_refusal_accepted(RuntimeError("mixed endpoints"), (ValueError, "endpoint")))
    want = {"merged": "KNOWN_GAP", "separate+labels": "PASS", "separate, label lost": "KNOWN_GAP",
            "group holding both endpoints": "ERROR", "values swapped": "ERROR", "unknown shape": "ERROR"}
    ok = outcomes == want and refusal == (False, True, False)
    return ok, f"{outcomes}; refusal accepted (no contract / matching contract / wrong type)={refusal}"


def selftest_t7f_missing_labels():
    def old_merge(scaffolds, n_folds=5, seed=0):      # the former behaviour: merged into ""
        groups = {}
        for i, sc in enumerate(scaffolds):
            groups.setdefault(sc if isinstance(sc, str) else "", []).append(i)
        folds = [[] for _ in range(n_folds)]
        for _, idxs in sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[0])):
            min(folds, key=len).extend(idxs)
        return folds

    def no_positions(scaffolds, n_folds=5, seed=0):
        if any(not isinstance(x, str) or not x.strip() for x in scaffolds):
            raise ValueError("bad scaffold input")
        return old_merge(scaffolds, n_folds)

    def accepts_empty(scaffolds, n_folds=5, seed=0):
        bad = [i for i, x in enumerate(scaffolds) if not isinstance(x, str)]
        if bad:
            raise ValueError(f"missing/empty scaffold at position(s): {bad}")
        return old_merge(scaffolds, n_folds)

    def off_by_one(scaffolds, n_folds=5, seed=0):
        bad = [i + 1 for i, x in enumerate(scaffolds) if not isinstance(x, str) or not x.strip()]
        if bad:
            raise ValueError(f"missing/empty scaffold at position(s): {bad}")
        return old_merge(scaffolds, n_folds)

    def changed_valid(scaffolds, n_folds=5, seed=0):
        return scaffold_split_indices(scaffolds, n_folds=n_folds)[::-1]

    ok_good = not t7f_evaluate(scaffold_split_indices)["problems"]
    caught = {f.__name__: bool(t7f_evaluate(f)["problems"])
              for f in (old_merge, no_positions, accepts_empty, off_by_one, changed_valid)}
    return ok_good and all(caught.values()), f"real splitter accepted={ok_good}; corruptions caught={caught}"


def selftest_t7h_scanner():
    src = {"a.py": "from m import scaffold_split_indices as split\nsplit([])\n",
           "b.py": "import m as s\ns.scaffold_split_indices([])\n",
           "c.py": "import m\nf = getattr(m, 'scaffold_split_indices')\n",
           "d.py": "def scaffold_split_indices(x):\n    \"\"\"scaffold_split_indices docs\"\"\"\n"
                   "    raise ValueError(f'scaffold_split_indices: {x}')\n",
           "f.py": "split = 1\nOPTS = {'splitter': 'scaffold_split_indices'}\n",
           "e.py": "x = 1\n"}
    got = t7h_scan(src)
    want = dict(calls=["a.py:2", "b.py:2"], imports=["a.py:1"], refs=["c.py:2", "f.py:2"])
    return got == want, f"found={got}"


def selftest_t8_decision():
    doc = d005_doc(DECISIONS.read_text(encoding="utf-8"))
    tree = ast.parse(FILTERS.read_text(encoding="utf-8"))
    real_src = ast.unparse(next(n for n in ast.walk(tree)
                                if isinstance(n, ast.FunctionDef) and n.name == "d005_decision"))
    rows = doc["rows"]

    def make(lo=150, hi=300, check_bool=True, check_float=True, text=None):
        def fake(n):
            if check_bool and isinstance(n, bool):
                raise TypeError("bool")
            if check_float and not isinstance(n, numbers.Integral):
                raise TypeError("type")
            if n < 0:
                raise ValueError("negative")
            band = ">=300" if n >= hi else ("150-299" if n >= lo else "<150")
            return type("R", (), dict(band=band, action=text or rows[band],
                                      __eq__=lambda a, b: a.band == b.band))()
        return fake
    good_src = "def f(n):\n    return D005Decision(n, n)\n"
    ok_good = not t8_evaluate(d005_decision, real_src, doc)["problems"]
    caught = dict(
        boundary_151=bool(t8_evaluate(make(lo=151), good_src, doc)["problems"]),
        boundary_301=bool(t8_evaluate(make(hi=301), good_src, doc)["problems"]),
        accepts_bool=bool(t8_evaluate(make(check_bool=False), good_src, doc)["problems"]),
        accepts_float=bool(t8_evaluate(make(check_float=False), good_src, doc)["problems"]),
        wrong_text=bool(t8_evaluate(make(text="Proceed."), good_src, doc)["problems"]),
        network_call=bool(t8_evaluate(make(), "def f(n):\n    return urlopen(n)\n", doc)["problems"]),
        file_read=bool(t8_evaluate(make(), "def f(n):\n    import os\n    return n\n", doc)["problems"]),
        io_attempt=bool(t8_guarded(lambda n: open("/nonexistent"), 1)),
        status_parse=d005_doc("## D-005 x\n**Status: CLOSED**\n")["status"] == "CLOSED",
    )
    return ok_good and all(caught.values()), f"real function accepted={ok_good}; corruptions caught={caught}"


def selftest_t10c_aliases():
    import unicodedata
    table = {"nM": 1.0, "uM": 1e3, "\u00b5M": 1e3, "\u03bcM": 1e3, "mM": 1e6, "M": 1e9, "pM": 1e-3, "fM": 1e-6}

    def make(tbl, transform=lambda u: u):
        def conv(v, u):
            try:
                v = float(v)
            except (TypeError, ValueError):
                return None
            if u is None or not math.isfinite(v) or v <= 0:
                return None
            f = tbl.get(transform(str(u).strip()))
            return None if f is None else v * f
        return conv
    no_mu = {k: v for k, v in table.items() if k != "\u03bcM"}
    no_micro_sign = {k: v for k, v in table.items() if k != "\u00b5M"}
    caught = dict(
        mu_dropped=bool(t10c_conversion_problems(make(no_mu))),
        micro_sign_dropped=bool(t10c_conversion_problems(make(no_micro_sign))),
        wrong_factor=bool(t10c_conversion_problems(make({**table, "\u03bcM": 1e6}))),
        nfkc=bool(t10c_conversion_problems(make(table, lambda u: unicodedata.normalize("NFKC", u)))),
        lower=bool(t10c_conversion_problems(make({k.lower(): v for k, v in table.items()}, str.lower))),
    )
    ok_good = not t10c_conversion_problems(make(table)) and not t10c_conversion_problems(to_nM)
    return ok_good and all(caught.values()), f"reference and to_nM accepted={ok_good}; corruptions caught={caught}"


def selftest_t7g_fold_contract():
    real = scaffold_split_indices
    ok_good = not t7h_contract(real)["problems"]

    def accepts_bool(sc, n_folds=5, seed=0):        # treats True as a valid fold count
        if isinstance(n_folds, bool):
            n_folds = 2
        return real(sc, n_folds=n_folds)

    def allows_one(sc, n_folds=5, seed=0):          # permits n_folds == 1
        if not isinstance(n_folds, bool) and isinstance(n_folds, numbers.Integral) and int(n_folds) == 1:
            return [list(range(len(list(sc))))]
        return real(sc, n_folds=n_folds)

    def pads_empty(sc, n_folds=5, seed=0):          # the former behaviour: more folds than groups -> empty folds
        sc = list(sc)
        if any(not isinstance(x, str) or not x.strip() for x in sc):
            raise ValueError("missing/empty scaffold")
        groups = {}
        for i, x in enumerate(sc):
            groups.setdefault(x, []).append(i)
        folds = [[] for _ in range(int(n_folds))]
        for _, idxs in sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[0])):
            min(folds, key=len).extend(idxs)
        return folds

    def msg_without_counts(sc, n_folds=5, seed=0):  # rejects but hides the counts
        sc = list(sc)
        if len(set(sc)) < n_folds:
            raise ValueError("not enough scaffold groups")
        return real(sc, n_folds=n_folds)

    caught = dict(accepts_bool=bool(t7h_contract(accepts_bool)["problems"]),
                  allows_one=bool(t7h_contract(allows_one)["problems"]),
                  pads_empty_folds=bool(t7h_contract(pads_empty)["problems"]),
                  message_without_counts=bool(t7h_contract(msg_without_counts)["problems"]))
    return ok_good and all(caught.values()), f"real splitter accepted={ok_good}; corruptions caught={caught}"


def selftest_d005_alignment():
    reg = DECISIONS.read_text(encoding="utf-8")
    guide = GUIDE.read_text(encoding="utf-8")
    ok_good = not d005_align_problems(reg, guide)["problems"]
    good_guide = ("### 4.5 x\n\n| unique usable compounds | action |\n|---|---|\n"
                  "| >= 300 | proceed with single-target KPC-2 |\n"
                  "| 150-299 | proceed with reduced capacity; state the limitation prominently |\n"
                  "| < 150 | single-target modelling is not defensible; consider the D-004 contingency, "
                  "or reframe |\n\n## next\n")
    ok_good2 = not d005_align_problems(reg, good_guide)["problems"]
    bad = dict(
        boundary_moved=good_guide.replace("150-299", "160-299").replace("< 150", "< 160"),
        action_changed=good_guide.replace("proceed with single-target KPC-2",
                                          "stop the project and do not model"),
        # keywords kept but meaning negated (adversarial)
        negation_ge300=good_guide.replace("| >= 300 | proceed with single-target KPC-2 |",
                                          "| >= 300 | do not proceed with single-target KPC-2 |"),
        reversed_150_299=good_guide.replace(
            "| 150-299 | proceed with reduced capacity; state the limitation prominently |",
            "| 150-299 | do not proceed even with reduced capacity though the limitation is minor |"),
        d004_automatic=good_guide.replace("consider the D-004 contingency",
                                          "class A pooling (D-004) is the next step"),
        d004_unconditional=good_guide.replace(
            "| < 150 | single-target modelling is not defensible; consider the D-004 contingency, or reframe |",
            "| < 150 | single-target modelling is not defensible; apply the D-004 pooling |"),
        no_d004=good_guide.replace("consider the D-004 contingency", "stop the project"),
        band_missing="\n".join(ln for ln in good_guide.splitlines() if "< 150" not in ln) + "\n",
        band_twice=good_guide.replace(
            "| < 150 | single-target modelling is not defensible; consider the D-004 contingency, or reframe |",
            "| < 150 | single-target modelling is not defensible; consider the D-004 contingency, or reframe |"
            "\n| < 150 | proceed with single-target KPC-2 |"),
        empty_action=good_guide.replace(
            "| < 150 | single-target modelling is not defensible; consider the D-004 contingency, or reframe |",
            "| < 150 |  |"),
        keywords_wrong_row=good_guide.replace(
            "| >= 300 | proceed with single-target KPC-2 |",
            "| >= 300 | single-target modelling is not defensible; consider the D-004 contingency |").replace(
            "| < 150 | single-target modelling is not defensible; consider the D-004 contingency, or reframe |",
            "| < 150 | proceed with single-target KPC-2 |"),
        d004_condition_outside_row=good_guide.replace(
            "| < 150 | single-target modelling is not defensible; consider the D-004 contingency, or reframe |",
            "| < 150 | single-target modelling is not defensible; pool class A targets with D-004 |"),
    )
    caught = {k: bool(d005_align_problems(reg, v)["problems"]) for k, v in bad.items()}
    reg_closed = reg.replace("**Status: OPEN** — blocks Phases 3-12", "**Status: CLOSED**", 1)
    caught["register_not_open"] = bool(d005_align_problems(reg_closed, guide)["problems"])
    return ok_good and ok_good2 and all(caught.values()), \
        f"real docs aligned={ok_good}; synthetic good aligned={ok_good2}; conflicts caught={caught}"


def selftest_t8c_integer_contract():
    doc = d005_doc(DECISIONS.read_text(encoding="utf-8"))
    rows = doc["rows"]
    ok_good = not t8c_contract(d005_decision, rows)["problems"]

    def accepts_bool(n):
        if not isinstance(n, numbers.Integral):
            raise TypeError("x")
        if n < 0:
            raise ValueError("neg")
        band = ">=300" if n >= 300 else ("150-299" if n >= 150 else "<150")
        return D005Decision(band, rows[band])          # note: no bool rejection -> accepts True/np.bool_

    def rejects_numpy(n):
        if isinstance(n, bool) or type(n) not in (int,):   # rejects np.int*/uint*
            raise TypeError("only plain int")
        if n < 0:
            raise ValueError("neg")
        band = ">=300" if n >= 300 else ("150-299" if n >= 150 else "<150")
        return D005Decision(band, rows[band])

    def wrong_band(n):
        if isinstance(n, bool) or not isinstance(n, numbers.Integral):
            raise TypeError("x")
        if n < 0:
            raise ValueError("neg")
        band = ">=300" if n >= 150 else "<150"         # 150-299 collapsed into >=300
        return D005Decision(band, rows.get(band, ""))

    def negative_ok(n):
        if isinstance(n, bool) or not isinstance(n, numbers.Integral):
            raise TypeError("x")
        band = ">=300" if n >= 300 else ("150-299" if n >= 150 else "<150")
        return D005Decision(band, rows[band])          # no negative check

    caught = dict(accepts_bool=bool(t8c_contract(accepts_bool, rows)["problems"]),
                  rejects_numpy=bool(t8c_contract(rejects_numpy, rows)["problems"]),
                  wrong_band=bool(t8c_contract(wrong_band, rows)["problems"]),
                  negative_accepted=bool(t8c_contract(negative_ok, rows)["problems"]))
    return ok_good and all(caught.values()), f"real function accepted={ok_good}; corruptions caught={caught}"


SELFTESTS = (("error isolation", selftest_error_isolation),
             ("missing-key comparison", selftest_key_comparison),
             ("T5 used-row recovery", selftest_recovery),
             ("T5g exclusion evaluator", selftest_exclusion_evaluator),
             ("T5 accounting reader", selftest_accounting_reader),
             ("T6 provenance comparison", selftest_t6_comparison),
             ("T7e seed contract", selftest_t7e_seed_contract),
             ("T10 unit-step log", selftest_t10_unit_log),
             ("T3 classifier and refusal rule", selftest_t3_classifier),
             ("T7f missing-label rejection", selftest_t7f_missing_labels),
             ("T7h reference scanner", selftest_t7h_scanner),
             ("T8 D-005 decision evaluator", selftest_t8_decision),
             ("T10c micro aliases", selftest_t10c_aliases),
             ("T7g fold-count contract", selftest_t7g_fold_contract),
             ("D-005 register/guide alignment", selftest_d005_alignment),
             ("T8c integer API contract", selftest_t8c_integer_contract))


def main() -> int:
    print("=" * 78)
    print("SYNTHETIC DATA-PIPELINE BASELINE CONTRACT AUDIT (no biological data, no network)")
    print("=" * 78)
    print(f"python {sys.version.split()[0]}  pandas {pd.__version__}")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for fn in (t1, t2, t3, t4, t5, t6, t7, t8, t8b, t8c, t10):
            try:
                fn()
            except Exception as exc:  # noqa: BLE001  (last-resort boundary; groups normally catch)
                record_error(fn.__name__, f"{type(exc).__name__}: {exc}")
        selftests = []
        for name, fn in SELFTESTS:
            try:
                ok, detail = fn()
            except Exception as exc:  # noqa: BLE001
                ok, detail = False, f"{type(exc).__name__}: {exc}"
            selftests.append((name, ok, detail))
    for r in RESULTS:
        print(f"[{r['cls']}] {r['tid']}")
        if r["cls"] == "ERROR":
            print(f"    error:      {r['observed']}")
            continue
        print(f"    contract:   {r['contract']}")
        print(f"    observed:   {r['observed']}")
        print(f"    evidence:   {r['evidence']}")
        if r["limitation"]:
            print(f"    limitation: {r['limitation']}")
    print("-" * 78)
    print("audit self-tests (synthetic checks of this script's own helpers; not among the checks):")
    for name, ok, detail in selftests:
        print(f"  [{'OK' if ok else 'FAILED'}] {name}: {detail}")
    print("-" * 78)
    print("T9 (offline ChEMBL client) is not part of this script; it was audited separately.")
    errors = [r["tid"] for r in RESULTS if r["cls"] == "ERROR"]
    reported = [r["tid"] for r in RESULTS if r["cls"] in CLASSES]
    missing = [t for t in EXPECTED_IDS if t not in reported and t not in errors]
    unexpected = sorted(set(reported) - set(EXPECTED_IDS))
    dup = sorted(t for t, n in Counter(reported).items() if n > 1)
    failed_selftests = [n for n, ok, _ in selftests if not ok]
    print(f"warnings raised during the audit: {len(caught)}")
    counts = {c: sum(1 for r in RESULTS if r["cls"] == c) for c in CLASSES}
    print(f"summary: {counts}  checks reported={len(reported)}/{len(EXPECTED_IDS)}  errors={len(errors)}")
    print(f"error ids: {errors}; missing ids: {missing}; unexpected ids: {unexpected}; duplicate ids: {dup}")
    print(f"self-tests: {len(selftests) - len(failed_selftests)}/{len(selftests)} OK; failed: {failed_selftests}")
    print("SPEC_ONLY and BLOCKED are not passes.")
    gaps = [r["tid"] for r in RESULTS if r["cls"] == "KNOWN_GAP"]
    print(f"known gaps: {gaps}")
    return 1 if gaps or errors or missing or unexpected or dup or failed_selftests else 0


if __name__ == "__main__":
    sys.exit(main())
