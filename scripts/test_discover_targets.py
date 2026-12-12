"""
Offline regression test for scripts/01_discover_targets.py: candidates are deduplicated
globally by exact target_chembl_id, with every search term that returned a target
aggregated into one row.

The script is loaded from its file, and its ROOT, RAW, REPORTS and CONFIG paths are
pointed at a fresh temporary directory per case. ChemblClient is replaced by a fake
that serves synthetic SYN-* target records per search term, writes them (plus a
synthetic provenance sidecar) as JSON into the temporary raw directory, so the
script's normal file-reading path runs, and records every fetch_to_raw() call.
requests.Session.get and socket.socket.connect are fail-fast guards, and pathlib
read/write/open/mkdir are spied on so every path touched can be checked to lie in the
temporary directory.

WHAT THIS ESTABLISHES: one CSV row per distinct target ID; search_terms lists each
term that returned the target once, in SEARCH_TERMS order; first-seen metadata is kept
and conflicting later non-empty values are named in metadata_conflicts with a printed
warning; the printed candidate count equals the number of distinct IDs; every metadata
field is exported; each search term still gets its own retrieval and raw artifact;
malformed records (non-dict, missing/invalid ID) are skipped explicitly, never merged
into a shared "None" candidate; the no-candidates, policy and unavailable exits are
unchanged. Search completeness: every successful run writes reports/target_search_audit.csv
with one row per search (term, page_size, max_records, n_records, total_count_reported,
completeness_status); the status is COUNT_MATCH only for a valid (non-negative int, not
bool) API total equal to the retrieved count, and truncation, count mismatches and
unknown totals are classified and warned about; failed runs (exit 2/3) write no audit.
Search endpoint (V): with the real ChemblClient and fetch_to_raw over a mocked
requests.Session.get, every search goes to /target/search.json with its own q (first page
as params, later pages through the relative, URL-encoded page_meta.next link); the old
unfiltered /target.json list, which ignores q, is never requested; per-term results stay
per-term, so search_terms names only the searches that really returned a target.
Per-page totals: the audit also records page_count, every page's total_count observation
(compact JSON, page order, raw JSON types, absent kept apart from null) and a
page_total_consistency class (NO_OBSERVATIONS, SINGLE_PAGE, CONSISTENT, INCONSISTENT,
UNREPORTED, PARTIAL); disagreeing pages print a WARNING and partly reported pages a NOTE,
and neither changes the completeness status, the candidates or the exit code.

WHAT THIS DOES NOT ESTABLISH: anything about real ChEMBL targets, search behaviour or
which candidate is correct (that remains a human decision); nothing about T7h
(SPEC_ONLY / NOT CONFIRMED), D-005, Phase 2 or Phase 6.

Run:  python3 -I -B scripts/test_discover_targets.py   (needs `requests`, a declared
project dependency, because the script imports src.chembl.client; makes no network
call)
"""
import contextlib
import csv
import importlib.util
import io
import json
import pathlib
import socket
import sys
import tempfile
from unittest import mock

import requests

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from src.chembl.client import (  # noqa: E402
    ChemblPolicyError, ChemblUnavailableError, Provenance,
)

spec = importlib.util.spec_from_file_location("discover_targets_under_test",
                                              HERE / "01_discover_targets.py")
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""))


TERMS = list(mod.SEARCH_TERMS)
EXPECTED_TERMS = ["KPC-2", "KPC beta-lactamase", "carbapenemase", "NDM-1", "beta-lactamase NDM",
                  "TEM-1 beta-lactamase", "SHV-1 beta-lactamase", "CTX-M-15"]
META = ["pref_name", "target_type", "organism", "tax_id", "species_group_flag", "n_components",
        "component_accessions", "component_descriptions"]
real_client_cls = mod.ChemblClient
REAL = {name: getattr(pathlib.Path, name) for name in ("read_text", "write_text", "open", "mkdir")}
real_session_get, real_connect = requests.Session.get, socket.socket.connect

log = {}
touched = []


def tgt(i, **over):
    """A synthetic target record (no biological meaning)."""
    rec = {"target_chembl_id": f"SYN-T{i}", "pref_name": f"SYN pref {i}",
           "target_type": "SINGLE PROTEIN", "organism": f"SYN organism {i}", "tax_id": 900000 + i,
           "species_group_flag": False,
           "target_components": [{"accession": f"SYN-ACC-{i}",
                                  "component_description": f"SYN component {i}"}]}
    rec.update(over)
    return rec


ABSENT = object()  # a page whose page_meta has no total_count key


class FakeClient:
    responses = {}

    def __init__(self, *a, **k):
        log["constructed"] += 1

    def chembl_release(self):
        return "SYN-RELEASE-1"

    def fetch_to_raw(self, endpoint, params, out_dir, label, *, page_size=1000,
                     max_records=None):
        log["fetch"].append(dict(endpoint=endpoint, params=dict(params), out_dir=out_dir,
                                 label=label, page_size=page_size, max_records=max_records))
        item = FakeClient.responses.get(params.get("q"), [])
        if isinstance(item, BaseException):
            raise item
        # A plain list: the API total equals its length. A dict: {"records": [...],
        # "total": <any value; key absent = not reported>, "n_records": <override>,
        # "pages": [<raw per-page total_count, or ABSENT>, ...]}. Without "pages" a single
        # page reports the total (absent if "total" is absent).
        records, total = item, len(item)
        pages = [total]
        if isinstance(item, dict):
            records, total = item["records"], item.get("total", ABSENT)
            pages = item.get("pages", [total])
            if "total" not in item:  # legacy rule: first non-null page value
                total = next((v for v in pages if v is not ABSENT and v is not None), None)
        out_dir = pathlib.Path(out_dir)
        path = out_dir / f"{label}__SYN-STAMP.json"
        path.write_text(json.dumps(records, indent=1))
        prov = Provenance(endpoint=endpoint, params=dict(params))
        prov.n_records = item.get("n_records", len(records)) if isinstance(item, dict) else len(records)
        prov.total_count_reported = total
        prov.total_count_observations = [
            {"page": i, "url": f"https://SYN-host.invalid/api/data/{endpoint}.json?SYN-page={i}",
             "total_count_present": v is not ABSENT, "total_count": None if v is ABSENT else v}
            for i, v in enumerate(pages, 1)]
        (out_dir / f"{label}__SYN-STAMP.provenance.json").write_text(
            json.dumps(prov.to_dict(), indent=2))
        return path, prov


def guard(name):
    def g(*a, **k):
        log["net"].append(name)
        raise AssertionError(f"network access attempted via {name}")
    return g


def spy(name):
    real = REAL[name]

    def wrapper(self, *a, **k):
        touched.append((name, pathlib.Path(self)))
        return real(self, *a, **k)
    return wrapper


def run(responses):
    """responses: term -> list of records, or an exception to raise for that term."""
    log.update(constructed=0, fetch=[], net=[])
    FakeClient.responses = responses
    root = pathlib.Path(tempfile.mkdtemp(prefix="syn_discover_", dir=TMP))
    out = io.StringIO()
    err = io.StringIO()
    with contextlib.ExitStack() as st:
        st.enter_context(mock.patch.object(mod, "ROOT", root))
        st.enter_context(mock.patch.object(mod, "RAW", root / "data" / "raw" / "target_discovery"))
        st.enter_context(mock.patch.object(mod, "REPORTS", root / "reports"))
        st.enter_context(mock.patch.object(mod, "CONFIG", root / "config"))
        st.enter_context(mock.patch.object(mod, "ChemblClient", FakeClient))
        st.enter_context(mock.patch.object(requests.Session, "get", guard("Session.get")))
        st.enter_context(mock.patch.object(socket.socket, "connect", guard("socket.connect")))
        for name in REAL:
            st.enter_context(mock.patch.object(pathlib.Path, name, spy(name)))
        st.enter_context(contextlib.redirect_stdout(out))
        st.enter_context(contextlib.redirect_stderr(err))
        try:
            rc = mod.main()
        except SystemExit as e:
            rc = e.code
        except Exception as e:  # noqa: BLE001 - old code may crash on malformed records
            rc = e
    csv_path = root / "reports" / "target_candidates.csv"
    rows, header = None, None
    if csv_path.exists():
        with REAL["open"](csv_path, newline="") as fh:
            reader = csv.DictReader(fh)
            rows, header = list(reader), reader.fieldnames
    return rc, out.getvalue(), err.getvalue(), root, rows, header


def by_id(rows):
    return {r["target_chembl_id"]: r for r in rows or []}


def count_line(out):
    return [ln for ln in out.splitlines() if "unique candidates" in ln]


tmp_ctx = tempfile.TemporaryDirectory(prefix="syn_discover_suite_")
TMP = pathlib.Path(tmp_ctx.name)

check("SEARCH_TERMS unchanged (eight terms, original order)", TERMS == EXPECTED_TERMS, f"{TERMS}")

# -- A. one target from three different searches -------------------------------------------
rc, out, err, root, rows, header = run({TERMS[0]: [tgt(1)], TERMS[2]: [tgt(1)], TERMS[6]: [tgt(1)]})
check("A. exit 0", rc == 0, f"{rc!r}")
check("A. exactly one CSV row for SYN-T1", rows is not None and len(rows) == 1
      and rows[0]["target_chembl_id"] == "SYN-T1", f"{rows}")
check("A. search_terms lists the three terms once each, in SEARCH_TERMS order",
      rows is not None and rows[0].get("search_terms") == "|".join([TERMS[0], TERMS[2], TERMS[6]]),
      f"{rows[0] if rows else None}")
check("A. printed count is 1 unique candidate", count_line(out)[:1] == [
    "1 unique candidates (1 SINGLE PROTEIN)"] or (count_line(out) and count_line(out)[0]
                                                  .startswith("1 unique candidate")),
      f"{count_line(out)}")
check("A. no metadata conflict for identical duplicates",
      rows is not None and rows[0].get("metadata_conflicts") == "" and "conflicting" not in out)

# -- B. several targets across overlapping searches ------------------------------------------
resp = {TERMS[0]: [tgt(1), tgt(2)], TERMS[1]: [tgt(2), tgt(3)], TERMS[3]: [tgt(3), tgt(1), tgt(4)],
        TERMS[7]: [tgt(4)]}
rc, out, err, root, rows, header = run(resp)
ids = [r["target_chembl_id"] for r in rows or []]
check("B. exactly one row per distinct ID (4 rows for 8 returned records), first-seen order",
      rc == 0 and ids == ["SYN-T1", "SYN-T2", "SYN-T3", "SYN-T4"], f"{ids}")
b = by_id(rows)
check("B. each row aggregates exactly the terms that returned it",
      b.get("SYN-T1", {}).get("search_terms") == f"{TERMS[0]}|{TERMS[3]}"
      and b.get("SYN-T2", {}).get("search_terms") == f"{TERMS[0]}|{TERMS[1]}"
      and b.get("SYN-T3", {}).get("search_terms") == f"{TERMS[1]}|{TERMS[3]}"
      and b.get("SYN-T4", {}).get("search_terms") == f"{TERMS[3]}|{TERMS[7]}",
      f"{[(k, v.get('search_terms')) for k, v in b.items()]}")
check("B. printed count equals the number of distinct IDs (4)",
      bool(count_line(out)) and count_line(out)[0].startswith("4 unique candidates"),
      f"{count_line(out)}")

# -- C. duplicate inside one response --------------------------------------------------------
rc, out, err, root, rows, header = run({TERMS[2]: [tgt(5), tgt(5), tgt(5)], TERMS[4]: [tgt(5)]})
check("C. repeated within one response: one row, each term listed once",
      rc == 0 and rows is not None and len(rows) == 1
      and rows[0].get("search_terms") == f"{TERMS[2]}|{TERMS[4]}", f"{rows}")

# -- D. identical duplicate metadata -------------------------------------------------------------
rc, out, err, root, rows, header = run({TERMS[0]: [tgt(6)], TERMS[1]: [tgt(6)]})
check("D. identical duplicates: empty metadata_conflicts, no warning",
      rc == 0 and rows is not None and rows[0].get("metadata_conflicts") == ""
      and "WARNING" not in out, f"{rows}")
same_but_empty = tgt(6, pref_name=None, organism="", target_components=None)
rc, out, err, root, rows, header = run({TERMS[0]: [tgt(6)], TERMS[1]: [same_but_empty]})
check("D. later EMPTY values (None, '', no components) are not conflicts (first-seen kept)",
      rc == 0 and rows is not None and rows[0].get("metadata_conflicts") == ""
      and rows[0]["pref_name"] == "SYN pref 6" and rows[0]["organism"] == "SYN organism 6",
      f"{rows}")

# -- E. conflicting duplicate metadata -----------------------------------------------------------
conflicting = tgt(7, pref_name="SYN other pref", tax_id=999999, target_type="PROTEIN COMPLEX")
rc, out, err, root, rows, header = run({TERMS[1]: [tgt(7)], TERMS[5]: [conflicting]})
row = rows[0] if rows else {}
check("E. conflicting duplicate: still one row, first-seen values kept",
      rc == 0 and rows is not None and len(rows) == 1 and row.get("pref_name") == "SYN pref 7"
      and row.get("tax_id") == "900007" and row.get("target_type") == "SINGLE PROTEIN", f"{rows}")
check("E. metadata_conflicts names exactly the conflicting fields, in column order",
      row.get("metadata_conflicts") == "pref_name|target_type|tax_id", f"{row.get('metadata_conflicts')}")
warn = [ln for ln in out.splitlines() if "WARNING" in ln and "SYN-T7" in ln]
check("E. a warning identifies the target ID and the conflicting fields",
      len(warn) == 1 and all(f in warn[0] for f in ("pref_name", "target_type", "tax_id")),
      f"{warn}")
first_empty = tgt(8, organism=None)
rc, out, err, root, rows, header = run({TERMS[0]: [first_empty], TERMS[1]: [tgt(8)]})
check("E. first-seen empty, later non-empty: first-seen (empty) kept and recorded as a conflict",
      rc == 0 and rows is not None and rows[0]["organism"] == ""
      and rows[0].get("metadata_conflicts") == "organism"
      and any("SYN-T8" in ln and "WARNING" in ln for ln in out.splitlines()), f"{rows}")
comp_conflict = tgt(9, target_components=[{"accession": "SYN-ACC-OTHER"}])
rc, out, err, root, rows, header = run({TERMS[0]: [tgt(9)], TERMS[1]: [comp_conflict]})
check("E. component differences are conflicts (accessions differ; the duplicate's empty "
      "descriptions are not)",
      rows is not None and rows[0].get("metadata_conflicts") == "component_accessions"
      and rows[0]["component_accessions"] == "SYN-ACC-9"
      and rows[0]["component_descriptions"] == "SYN component 9", f"{rows}")
two = tgt(9, target_components=[{"accession": "SYN-ACC-9"}, {"accession": "SYN-ACC-X"}])
rc, out, err, root, rows, header = run({TERMS[0]: [tgt(9)], TERMS[1]: [two]})
check("E. a different non-zero component count is a conflict",
      rows is not None and rows[0].get("metadata_conflicts") == "n_components|component_accessions"
      and rows[0]["n_components"] == "1", f"{rows}")

# -- F. deterministic term order ------------------------------------------------------------------
reversed_resp = dict(reversed(list({TERMS[0]: [tgt(10)], TERMS[3]: [tgt(10)],
                                    TERMS[7]: [tgt(10)]}.items())))
shuffled_keys = {k: tgt(10)[k] for k in reversed(list(tgt(10)))}
rc1, out1, _, _, rows1, _ = run(reversed_resp)
rc2, out2, _, _, rows2, _ = run({TERMS[7]: [shuffled_keys], TERMS[3]: [tgt(10)], TERMS[0]: [tgt(10)]})
check("F. search_terms follow SEARCH_TERMS order whatever the response mapping's order",
      rows1 is not None and rows1[0].get("search_terms") == f"{TERMS[0]}|{TERMS[3]}|{TERMS[7]}",
      f"{rows1}")
check("F. record key order does not change the row; repeated runs give identical CSV rows",
      rows1 == rows2 and rows1 is not None, f"{rows1} vs {rows2}")

# -- G. every metadata field exported -------------------------------------------------------------
two_comp = tgt(11, species_group_flag=True, tax_id="SYN-tax",
               target_components=[{"accession": "SYN-ACC-a", "component_description": "SYN d-a"},
                                  {"accession": None, "component_description": "SYN d-b"},
                                  {"accession": "SYN-ACC-c"}])
rc, out, err, root, rows, header = run({TERMS[2]: [two_comp]})
check("G. CSV header: search_terms, the original metadata fields, metadata_conflicts",
      header == ["search_terms", "target_chembl_id", *META, "metadata_conflicts"], f"{header}")
check("G. every metadata field exported with the existing flattening rules",
      rows is not None and rows[0] == {
          "search_terms": TERMS[2], "target_chembl_id": "SYN-T11", "pref_name": "SYN pref 11",
          "target_type": "SINGLE PROTEIN", "organism": "SYN organism 11", "tax_id": "SYN-tax",
          "species_group_flag": "True", "n_components": "3",
          "component_accessions": "SYN-ACC-a|SYN-ACC-c",
          "component_descriptions": "SYN d-a|SYN d-b", "metadata_conflicts": ""}, f"{rows}")

# -- H. eight retrievals, eight raw artifacts -------------------------------------------------------
rc, out, err, root, rows, header = run({t: [tgt(1)] for t in TERMS})
raw = root / "data" / "raw" / "target_discovery"
check("H. one fetch_to_raw per search term, in order, on the full-text search endpoint "
      "'target/search' (not the unfiltered 'target' list), with the existing arguments",
      [c["params"] for c in log["fetch"]] == [{"q": t} for t in TERMS]
      and all(c["endpoint"] == "target/search" and c["out_dir"] == raw and c["page_size"] == 100
              and c["max_records"] == 200 for c in log["fetch"])
      and [c["label"] for c in log["fetch"]] == [
          "target_search_" + t.replace(" ", "_").replace("/", "-") for t in TERMS],
      f"{[c['label'] for c in log['fetch']]}")
data_files = sorted(p.name for p in raw.glob("*.json") if not p.name.endswith(".provenance.json"))
side_files = sorted(p.name for p in raw.glob("*.provenance.json"))
check("H. eight raw JSON files and eight provenance sidecars, one pair per term",
      len(data_files) == 8 and len(side_files) == 8, f"{len(data_files)} {len(side_files)}")
check("H. same target from all eight searches: one row listing all eight terms",
      rows is not None and len(rows) == 1 and rows[0].get("search_terms") == "|".join(TERMS)
      and bool(count_line(out)) and count_line(out)[0].startswith("1 unique candidate"))
check("H. template still written next to the CSV",
      (root / "config" / "targets_confirmed.template.json").exists())

# -- I. no candidates ----------------------------------------------------------------------------
rc, out, err, root, rows, header = run({})
check("I. no records at all: exit 4, message, no CSV, no template",
      rc == 4 and "No candidates returned" in out and rows is None
      and not (root / "config").exists() and len(log["fetch"]) == 8, f"{rc!r}")

# -- J. policy and availability failures -----------------------------------------------------------
rc, out, err, root, rows, header = run({TERMS[0]: [tgt(1)],
                                        TERMS[2]: ChemblPolicyError("SYN-blocked")})
check("J. ChemblPolicyError: exit 2, BLOCKED printed, stops at that term, no CSV",
      rc == 2 and "BLOCKED: SYN-blocked" in out and len(log["fetch"]) == 3 and rows is None, f"{rc!r}")
rc, out, err, root, rows, header = run({TERMS[1]: ChemblUnavailableError("SYN-down")})
check("J. ChemblUnavailableError: exit 3, UNAVAILABLE printed, stops at that term, no CSV",
      rc == 3 and "UNAVAILABLE: SYN-down" in out and len(log["fetch"]) == 2 and rows is None, f"{rc!r}")

# -- K. malformed records ------------------------------------------------------------------------
missing = tgt(20)
del missing["target_chembl_id"]
malformed = [missing, tgt(21, target_chembl_id=None), tgt(22, target_chembl_id=""),
             tgt(23, target_chembl_id="   "), tgt(24, target_chembl_id=12345),
             tgt(25, target_chembl_id=" SYN-T25"), "SYN-not-a-record", None, ["SYN"]]
rc, out, err, root, rows, header = run({TERMS[0]: [tgt(1)] + malformed,
                                        TERMS[1]: [missing, tgt(1)]})
ids = [r["target_chembl_id"] for r in rows or []]
check("K. malformed records never crash the script (exit 0)", rc == 0, f"{rc!r}")
check("K. only the valid target is a candidate; no 'None', empty or merged malformed row",
      ids == ["SYN-T1"], f"{ids}")
check("K. valid target still aggregates both terms",
      rows is not None and rows[0].get("search_terms") == f"{TERMS[0]}|{TERMS[1]}")
skip_lines = [ln for ln in out.splitlines() if "WARNING" in ln and "skipp" in ln.lower()]
check("K. each malformed record reported explicitly (10 warnings naming term and index)",
      len(skip_lines) == 10 and any(TERMS[0] in ln and "#1" in ln for ln in skip_lines)
      and any(TERMS[1] in ln and "#0" in ln for ln in skip_lines), f"{skip_lines[:3]}")
check("K. summary reports the number of skipped malformed records",
      any("10 malformed" in ln for ln in out.splitlines()), f"{count_line(out)}")
rc, out, err, root, rows, header = run({TERMS[0]: [missing, None]})
check("K. only malformed records -> treated as no candidates (exit 4, no CSV)",
      rc == 4 and rows is None and "No candidates returned" in out, f"{rc!r}")

# -- L-T. search completeness audit -----------------------------------------------------------
AUDIT_HEADER = ["search_term", "page_size", "max_records", "n_records", "total_count_reported",
                "completeness_status", "page_count", "page_total_observations",
                "page_total_consistency"]


def audit(root):
    path = root / "reports" / "target_search_audit.csv"
    if not path.exists():
        return None, None
    with REAL["open"](path, newline="") as fh:
        reader = csv.DictReader(fh)
        return list(reader), reader.fieldnames


def many(n, prefix):
    return [tgt(0, target_chembl_id=f"SYN-{prefix}{i}") for i in range(n)]


def status_of(arows, term):
    hit = [r for r in arows or [] if r["search_term"] == term]
    return hit[0] if len(hit) == 1 else None


def term_warnings(out, term):
    return [ln for ln in out.splitlines() if "WARNING" in ln and repr(term) in ln]


# A. count match
rc, out, err, root, rows, header = run({TERMS[0]: {"records": many(3, "A"), "total": 3}})
arows, aheader = audit(root)
row = status_of(arows, TERMS[0])
check("L-A. retrieved == valid API total -> COUNT_MATCH, no warning for that search",
      rc == 0 and row is not None and row["completeness_status"] == "COUNT_MATCH"
      and row["n_records"] == "3" and row["total_count_reported"] == "3"
      and term_warnings(out, TERMS[0]) == [], f"{row} {term_warnings(out, TERMS[0])}")

# B. truncated at the cap
rc, out, err, root, rows, header = run({TERMS[1]: {"records": many(200, "B"), "total": 650}})
arows, _ = audit(root)
row = status_of(arows, TERMS[1])
w = term_warnings(out, TERMS[1])
check("L-B. 200 retrieved (cap), API total 650 -> TRUNCATED_AT_LIMIT",
      rc == 0 and row is not None and row["completeness_status"] == "TRUNCATED_AT_LIMIT"
      and row["n_records"] == "200" and row["total_count_reported"] == "650", f"{row}")
check("L-B. explicit warning naming the search term, 650 and 200",
      len(w) == 1 and "650" in w[0] and "200" in w[0], f"{w}")
check("L-B. the 200 retrieved records still become candidates (cap unchanged, nothing dropped)",
      rows is not None and len(rows) == 200)

# C. cap reached, total unknown
rc, out, err, root, rows, header = run({TERMS[2]: {"records": many(200, "C")}})
arows, _ = audit(root)
row = status_of(arows, TERMS[2])
w = term_warnings(out, TERMS[2])
check("L-C. 200 retrieved (cap), API total absent -> CAP_REACHED_COUNT_UNKNOWN",
      rc == 0 and row is not None and row["completeness_status"] == "CAP_REACHED_COUNT_UNKNOWN"
      and row["total_count_reported"] == "", f"{row}")
check("L-C. explicit warning that the search may be truncated",
      len(w) == 1 and "may be truncated" in w[0] and "200" in w[0], f"{w}")

# D. below cap, total unknown
rc, out, err, root, rows, header = run({TERMS[3]: {"records": many(5, "D")}})
arows, _ = audit(root)
row = status_of(arows, TERMS[3])
lines = [ln for ln in out.splitlines() if repr(TERMS[3]) in ln]
check("L-D. 5 retrieved, API total absent -> TOTAL_UNREPORTED",
      rc == 0 and row is not None and row["completeness_status"] == "TOTAL_UNREPORTED", f"{row}")
check("L-D. no truncation warning, and the output says completeness is not verified "
      "(never 'complete')",
      term_warnings(out, TERMS[3]) == [] and any("not independently verified" in ln for ln in lines)
      and not any("complete" in ln.lower() and "not" not in ln.lower() for ln in lines), f"{lines}")

# E. fewer than total, below cap
rc, out, err, root, rows, header = run({TERMS[4]: {"records": many(5, "E"), "total": 9}})
arows, _ = audit(root)
row = status_of(arows, TERMS[4])
w = term_warnings(out, TERMS[4])
check("L-E. 5 retrieved < API total 9, cap not reached -> INCOMPLETE_COUNT_MISMATCH + warning",
      rc == 0 and row is not None and row["completeness_status"] == "INCOMPLETE_COUNT_MISMATCH"
      and len(w) == 1 and "9" in w[0] and "5" in w[0], f"{row} {w}")

# F. more than total
rc, out, err, root, rows, header = run({TERMS[5]: {"records": many(5, "F"), "total": 3}})
arows, _ = audit(root)
row = status_of(arows, TERMS[5])
w = term_warnings(out, TERMS[5])
check("L-F. 5 retrieved > API total 3 -> COUNT_MISMATCH + warning",
      rc == 0 and row is not None and row["completeness_status"] == "COUNT_MISMATCH"
      and len(w) == 1 and "3" in w[0] and "5" in w[0], f"{row} {w}")
rc, out, err, root, rows, header = run({TERMS[5]: {"records": many(200, "F2"), "total": 150}})
arows, _ = audit(root)
check("L-F. 200 retrieved (cap) > API total 150 -> COUNT_MISMATCH, not a truncation status",
      status_of(arows, TERMS[5]) is not None
      and status_of(arows, TERMS[5])["completeness_status"] == "COUNT_MISMATCH")
rc, out, err, root, rows, header = run({TERMS[5]: {"records": many(200, "F3"), "total": 200}})
arows, _ = audit(root)
check("L-F. 200 retrieved == API total 200 (cap reached exactly) -> COUNT_MATCH",
      status_of(arows, TERMS[5]) is not None
      and status_of(arows, TERMS[5])["completeness_status"] == "COUNT_MATCH"
      and term_warnings(out, TERMS[5]) == [])

# G. invalid API totals: never a verified match
for n, total, expected in ((5, True, "TOTAL_UNREPORTED"), (1, True, "TOTAL_UNREPORTED"),
                           (0, False, "TOTAL_UNREPORTED"), (5, "5", "TOTAL_UNREPORTED"),
                           (5, -1, "TOTAL_UNREPORTED"), (5, 5.0, "TOTAL_UNREPORTED"),
                           (5, None, "TOTAL_UNREPORTED"), (5, [5], "TOTAL_UNREPORTED"),
                           (200, True, "CAP_REACHED_COUNT_UNKNOWN"),
                           (200, "200", "CAP_REACHED_COUNT_UNKNOWN"),
                           (200, -5, "CAP_REACHED_COUNT_UNKNOWN"),
                           (200, 200.0, "CAP_REACHED_COUNT_UNKNOWN"),
                           (200, None, "CAP_REACHED_COUNT_UNKNOWN")):
    rc, out, err, root, rows, header = run({TERMS[6]: {"records": many(n, "G"), "total": total}})
    arows, _ = audit(root)
    row = status_of(arows, TERMS[6])
    check(f"L-G. n={n}, invalid API total {total!r} ({type(total).__name__}) -> {expected}, "
          f"never COUNT_MATCH",
          rc == (4 if n == 0 else 0)  # n=0: no candidates at all -> the existing exit 4
          and row is not None and row["completeness_status"] == expected, f"{rc!r} {row}")

# H. eight ordered audit rows with counts and statuses
resp = {TERMS[0]: {"records": many(3, "H0"), "total": 3},
        TERMS[1]: {"records": many(200, "H1"), "total": 650},
        TERMS[2]: {"records": many(200, "H2")},
        TERMS[3]: {"records": many(4, "H3")},
        TERMS[4]: {"records": many(5, "H4"), "total": 9},
        TERMS[5]: {"records": many(5, "H5"), "total": 3},
        TERMS[6]: {"records": many(2, "H6"), "total": "2"},
        TERMS[7]: []}
rc, out, err, root, rows, header = run(resp)
arows, aheader = audit(root)
expected = [(TERMS[0], "3", "3", "COUNT_MATCH"), (TERMS[1], "200", "650", "TRUNCATED_AT_LIMIT"),
            (TERMS[2], "200", "", "CAP_REACHED_COUNT_UNKNOWN"),
            (TERMS[3], "4", "", "TOTAL_UNREPORTED"),
            (TERMS[4], "5", "9", "INCOMPLETE_COUNT_MISMATCH"),
            (TERMS[5], "5", "3", "COUNT_MISMATCH"), (TERMS[6], "2", "2", "TOTAL_UNREPORTED"),
            (TERMS[7], "0", "0", "COUNT_MATCH")]
check("L-H. audit header is exactly the documented columns", aheader == AUDIT_HEADER, f"{aheader}")
check("L-H. exactly eight rows, in SEARCH_TERMS order, with page_size 100 and max_records 200",
      arows is not None and [r["search_term"] for r in arows] == TERMS
      and all(r["page_size"] == "100" and r["max_records"] == "200" for r in arows),
      f"{[r['search_term'] for r in arows or []]}")
check("L-H. per-search n_records, total_count_reported and completeness_status",
      arows is not None and [(r["search_term"], r["n_records"], r["total_count_reported"],
                              r["completeness_status"]) for r in arows] == expected,
      f"{[(r['n_records'], r['total_count_reported'], r['completeness_status']) for r in arows or []]}")
check("L-H. a string API total that looks equal ('2') is not a verified match",
      arows is not None and arows[6]["completeness_status"] == "TOTAL_UNREPORTED")
check("L-H. candidate CSV schema unchanged by the audit",
      header == ["search_terms", "target_chembl_id", *META, "metadata_conflicts"], f"{header}")
rc, out, err, root, rows, header = run({TERMS[0]: {"records": many(3, "N"), "total": 3,
                                                   "n_records": 2}})
arows, _ = audit(root)
row = status_of(arows, TERMS[0])
check("L-H. provenance n_records (2) is what is audited and compared with the API total (3)",
      row is not None and row["n_records"] == "2"
      and row["completeness_status"] == "INCOMPLETE_COUNT_MISMATCH", f"{row}")

# I. no candidates: exit 4, audit written, no CSV/template
rc, out, err, root, rows, header = run({})
arows, aheader = audit(root)
check("L-I. no candidates: exit 4 unchanged, no candidate CSV, no template",
      rc == 4 and rows is None and not (root / "config").exists(), f"{rc!r}")
check("L-I. ... but the audit of the eight completed (empty) searches is written",
      arows is not None and len(arows) == 8
      and all(r["n_records"] == "0" and r["completeness_status"] == "COUNT_MATCH" for r in arows),
      f"{arows}")

# J. failures: no audit
rc, out, err, root, rows, header = run({TERMS[0]: [tgt(1)], TERMS[2]: ChemblPolicyError("SYN-blocked")})
check("L-J. policy failure: exit 2, no audit file (no misleading complete audit)",
      rc == 2 and audit(root) == (None, None)
      and not (root / "reports" / "target_search_audit.csv").exists(), f"{rc!r}")
rc, out, err, root, rows, header = run({TERMS[7]: ChemblUnavailableError("SYN-down")})
check("L-J. unavailable on the last search: exit 3, no audit file",
      rc == 3 and audit(root) == (None, None) and len(log["fetch"]) == 8, f"{rc!r}")

# K. dedup, conflicts and malformed handling unchanged with dict responses
rc, out, err, root, rows, header = run({TERMS[0]: {"records": [tgt(1), None], "total": 2},
                                        TERMS[1]: {"records": [tgt(1, pref_name="SYN x")],
                                                   "total": 1}})
check("L-K. dedup, conflict reporting and malformed skipping unchanged alongside the audit",
      rc == 0 and rows is not None and len(rows) == 1
      and rows[0]["search_terms"] == f"{TERMS[0]}|{TERMS[1]}"
      and rows[0]["metadata_conflicts"] == "pref_name"
      and any("skipping record #1" in ln for ln in out.splitlines())
      and audit(root)[0] is not None
      and status_of(audit(root)[0], TERMS[0])["n_records"] == "2", f"{rows}")

# L. retrieval arguments unchanged
check("L-L. every retrieval still uses page_size=100 and max_records=200 (no silent cap change)",
      len(log["fetch"]) == 8
      and all(c["page_size"] == 100 and c["max_records"] == 200 for c in log["fetch"]))

# -- M-U. per-page total_count observations ------------------------------------------------------
def page_lines(out, term, kind):
    return [ln for ln in out.splitlines() if kind in ln and repr(term) in ln and "page" in ln]


def one_term(term, item):
    rc, out, err, root, rows, header = run({term: item})
    arows, aheader = audit(root)
    return rc, out, rows, status_of(arows, term), aheader


def obs_of(row):
    try:
        return json.loads(row["page_total_observations"])
    except Exception:  # noqa: BLE001 - old code has no such column
        return None


# M. consistent
rc, out, rows, row, aheader = one_term(TERMS[0], {"records": many(7, "M"), "pages": [7, 7, 7]})
check("M. three pages all reporting 7 -> CONSISTENT, page_count 3, no page warning or note",
      rc == 0 and row is not None and row.get("page_total_consistency") == "CONSISTENT"
      and row.get("page_count") == "3" and page_lines(out, TERMS[0], "WARNING") == []
      and page_lines(out, TERMS[0], "NOTE") == [], f"{row}")
check("M. completeness status still from the legacy total (7 == 7 -> COUNT_MATCH)",
      row is not None and row["completeness_status"] == "COUNT_MATCH" and row["total_count_reported"] == "7")

# N. inconsistent
rc, out, rows, row, aheader = one_term(TERMS[1], {"records": many(5, "N"), "pages": [5, 999, 998]})
w = page_lines(out, TERMS[1], "WARNING")
check("N. pages reporting 5, 999, 998 -> INCONSISTENT",
      row is not None and row.get("page_total_consistency") == "INCONSISTENT", f"{row}")
check("N. exactly one WARNING naming the search term and every per-page value",
      len(w) == 1 and all(v in w[0] for v in ("5", "999", "998")), f"{w}")
check("N. disagreeing totals discard nothing and raise nothing: exit 0, all 5 records are "
      "candidates, legacy total 5 -> COUNT_MATCH",
      rc == 0 and rows is not None and len(rows) == 5 and row is not None
      and row["total_count_reported"] == "5" and row["completeness_status"] == "COUNT_MATCH", f"{rc!r}")
rc, out, rows, row, _ = one_term(TERMS[1], {"records": many(5, "N2"), "pages": [5, ABSENT, 6, "7"]})
check("N. two distinct valid totals among missing/invalid ones -> INCONSISTENT (not PARTIAL)",
      row is not None and row.get("page_total_consistency") == "INCONSISTENT"
      and len(page_lines(out, TERMS[1], "WARNING")) == 1, f"{row}")

# O. partial
for pages in ([5, ABSENT], [5, None, 5], [5, "5"], [5, True], [ABSENT, 5, -5, 5.0]):
    rc, out, rows, row, _ = one_term(TERMS[2], {"records": many(5, "O"), "pages": pages})
    notes = page_lines(out, TERMS[2], "NOTE")
    check(f"O. pages {[('ABSENT' if v is ABSENT else v) for v in pages]} -> PARTIAL, one NOTE that "
          f"cross-page consistency could not be verified, no page WARNING",
          rc == 0 and row is not None and row.get("page_total_consistency") == "PARTIAL"
          and len(notes) == 1 and "could not be verified" in notes[0]
          and page_lines(out, TERMS[2], "WARNING") == [], f"{row} {notes}")

# P. unreported
for pages in ([ABSENT, ABSENT], [None, None], [ABSENT, None, "3", -1, 2.0, True, False]):
    rc, out, rows, row, _ = one_term(TERMS[3], {"records": many(4, "P"), "pages": pages})
    check(f"P. pages {[('ABSENT' if v is ABSENT else v) for v in pages]} -> UNREPORTED, no page "
          f"warning or note",
          rc == 0 and row is not None and row.get("page_total_consistency") == "UNREPORTED"
          and page_lines(out, TERMS[3], "WARNING") == [] and page_lines(out, TERMS[3], "NOTE") == [],
          f"{row}")

# Q. single page
for pages in ([4], [ABSENT], [True]):
    rc, out, rows, row, _ = one_term(TERMS[4], {"records": many(4, "Q"), "pages": pages})
    check(f"Q. one page ({'ABSENT' if pages[0] is ABSENT else pages[0]!r}) -> SINGLE_PAGE, "
          f"page_count 1, no page warning or note",
          row is not None and row.get("page_total_consistency") == "SINGLE_PAGE"
          and row.get("page_count") == "1" and page_lines(out, TERMS[4], "WARNING") == []
          and page_lines(out, TERMS[4], "NOTE") == [], f"{row}")

# R. no observations
rc, out, rows, row, _ = one_term(TERMS[5], {"records": many(2, "R"), "pages": []})
check("R. no observations -> NO_OBSERVATIONS, page_count 0, observations '[]'",
      rc == 0 and row is not None and row.get("page_total_consistency") == "NO_OBSERVATIONS"
      and row.get("page_count") == "0" and row.get("page_total_observations") == "[]", f"{row}")

# S. the full audit CSV: header, page order, raw JSON types, compact JSON
resp = {TERMS[0]: {"records": many(3, "S0"), "pages": [3, 3]},
        TERMS[1]: {"records": many(5, "S1"), "pages": [5, 999, 998]},
        TERMS[2]: {"records": many(4, "S2"), "pages": [4, ABSENT, None]},
        TERMS[3]: {"records": many(4, "S3"), "pages": [ABSENT, None, "4", True, 4.0, -4]},
        TERMS[4]: {"records": many(4, "S4"), "pages": [4]},
        TERMS[5]: {"records": many(2, "S5"), "pages": []},
        TERMS[6]: {"records": many(2, "S6"), "pages": [2, False]},
        TERMS[7]: []}
rc, out, err, root, rows, header = run(resp)
arows, aheader = audit(root)
check("S. audit header is exactly the six original columns plus page_count, "
      "page_total_observations, page_total_consistency", aheader == AUDIT_HEADER, f"{aheader}")
check("S. per-search page_total_consistency and page_count",
      arows is not None and [(r.get("page_count"), r.get("page_total_consistency")) for r in arows] == [
          ("2", "CONSISTENT"), ("3", "INCONSISTENT"), ("3", "PARTIAL"), ("6", "UNREPORTED"),
          ("1", "SINGLE_PAGE"), ("0", "NO_OBSERVATIONS"), ("2", "PARTIAL"), ("1", "SINGLE_PAGE")],
      f"{[(r.get('page_count'), r.get('page_total_consistency')) for r in arows or []]}")
o3 = obs_of(arows[3]) if arows else None
check("S. observations keep page order, presence and raw JSON types "
      "(absent, null, \"4\", true, 4.0, -4)",
      o3 is not None and [o["page"] for o in o3] == [1, 2, 3, 4, 5, 6]
      and [o["total_count_present"] for o in o3] == [False, True, True, True, True, True]
      and [(type(o["total_count"]).__name__, o["total_count"]) for o in o3] == [
          ("NoneType", None), ("NoneType", None), ("str", "4"), ("bool", True),
          ("float", 4.0), ("int", -4)]
      and [o["url"] for o in o3] == [f"https://SYN-host.invalid/api/data/target/search.json?SYN-page={i}"
                                     for i in range(1, 7)], f"{o3}")
o1 = obs_of(arows[1]) if arows else None
check("S. inconsistent search keeps all three page values in order (5, 999, 998)",
      o1 is not None and [o["total_count"] for o in o1] == [5, 999, 998], f"{o1}")
check("S. page_total_observations is compact JSON (no spaces after separators) and round-trips",
      arows is not None and all(
          r.get("page_total_observations") == json.dumps(obs_of(r), separators=(",", ":"))
          and ", " not in r["page_total_observations"] and ": " not in r["page_total_observations"]
          for r in arows), f"{[r.get('page_total_observations') for r in arows or []][:2]}")
check("S. the 4.0 float is written as 4.0, not 4, and true as true, not 1",
      arows is not None and '"total_count":4.0' in arows[3].get("page_total_observations", "")
      and '"total_count":true' in arows[3].get("page_total_observations", ""))
check("S. one page WARNING (the inconsistent search) and two page NOTEs (the partial searches)",
      len([ln for ln in out.splitlines() if "WARNING" in ln and "page" in ln]) == 1
      and len([ln for ln in out.splitlines() if "NOTE" in ln and "could not be verified" in ln]) == 2,
      f"{[ln for ln in out.splitlines() if 'page' in ln]}")

# T. the six completeness statuses are unchanged by the page columns
check("T. completeness statuses unchanged and still from total_count_reported",
      arows is not None and [r["completeness_status"] for r in arows] == [
          "COUNT_MATCH", "COUNT_MATCH", "COUNT_MATCH", "TOTAL_UNREPORTED", "COUNT_MATCH",
          "TOTAL_UNREPORTED", "COUNT_MATCH", "COUNT_MATCH"]
      and set(mod.completeness_status(n, t, 200) for n, t in (
          (3, 3, ), (200, 650), (200, None), (4, None), (5, 9), (5, 3))) == {
          "COUNT_MATCH", "TRUNCATED_AT_LIMIT", "CAP_REACHED_COUNT_UNKNOWN", "TOTAL_UNREPORTED",
          "INCOMPLETE_COUNT_MISMATCH", "COUNT_MISMATCH"},
      f"{[r['completeness_status'] for r in arows or []]}")

# U. everything else unchanged alongside the page audit
check("U. eight retrievals with page_size 100 / max_records 200, exit 0, every record a candidate, "
      "candidate CSV schema unchanged",
      rc == 0 and len(log["fetch"]) == 8
      and all(c["page_size"] == 100 and c["max_records"] == 200 for c in log["fetch"])
      and rows is not None and len(rows) == 3 + 5 + 4 + 4 + 4 + 2 + 2
      and header == ["search_terms", "target_chembl_id", *META, "metadata_conflicts"], f"{rc!r}")
rc, out, err, root, rows, header = run({TERMS[0]: {"records": [tgt(1), None], "pages": [2, 7]},
                                        TERMS[1]: {"records": [tgt(1, pref_name="SYN x")],
                                                   "pages": [1, ABSENT]}})
check("U. dedup, conflicts and malformed skipping unchanged with inconsistent/partial pages",
      rc == 0 and rows is not None and len(rows) == 1
      and rows[0]["search_terms"] == f"{TERMS[0]}|{TERMS[1]}"
      and rows[0]["metadata_conflicts"] == "pref_name"
      and any("skipping record #1" in ln for ln in out.splitlines()), f"{rows}")
rc, out, err, root, rows, header = run({TERMS[0]: {"records": many(3, "U"), "pages": [3, 9]},
                                        TERMS[2]: ChemblPolicyError("SYN-blocked")})
check("U. policy failure after an inconsistent search: exit 2, no audit", rc == 2
      and audit(root) == (None, None), f"{rc!r}")
rc, out, err, root, rows, header = run({TERMS[0]: {"records": [], "pages": [0, 4]}})
check("U. inconsistent pages but no candidates: exit 4 unchanged, audit written",
      rc == 4 and audit(root)[0] is not None
      and status_of(audit(root)[0], TERMS[0]).get("page_total_consistency") == "INCONSISTENT",
      f"{rc!r}")

# -- V. HTTP layer: real ChemblClient + fetch_to_raw, mocked requests.Session.get ---------------
import urllib.parse  # noqa: E402

from src.chembl import client as client_mod  # noqa: E402

API = "https://www.ebi.ac.uk/chembl/api/data"


def api_target(tid, name, organism="SYN organism", acc=None, ttype="SINGLE PROTEIN", score=1.0):
    """A synthetic record in the shape of a ChEMBL target resource (+ search score)."""
    comps = [] if acc is None else [{
        "accession": acc, "component_description": f"SYN component of {name}",
        "component_id": 1, "component_type": "PROTEIN", "relationship": "SINGLE PROTEIN",
        "target_component_synonyms": [{"component_synonym": name, "syn_type": "SYN"}],
        "target_component_xrefs": []}]
    return {"cross_references": [], "organism": organism, "pref_name": name,
            "score": score, "species_group_flag": False, "target_chembl_id": tid,
            "target_components": comps, "target_type": ttype, "tax_id": 999001}


KPC = api_target("SYN-T-KPC2", "SYN class A carbapenemase", acc="SYN-ACC-KPC2")
NDM = api_target("SYN-T-NDM1", "SYN metallo-beta-lactamase", acc="SYN-ACC-NDM1")
SHARED = api_target("SYN-T-CLASSA", "SYN class A beta-lactamase family", ttype="PROTEIN FAMILY")
TEM = api_target("SYN-T-TEM1", "SYN TEM-like beta-lactamase", acc="SYN-ACC-TEM1")
SHV = api_target("SYN-T-SHV1", "SYN SHV-like beta-lactamase", acc="SYN-ACC-SHV1")
KPC_FILLER = [api_target(f"SYN-T-KX{i:03d}", f"SYN KPC-2 hit {i}", acc=f"SYN-ACC-KX{i:03d}",
                         score=0.5) for i in range(129)]
SEARCH = {  # q -> ordered search hits (what /target/search.json would return)
    "KPC-2": [KPC, *KPC_FILLER],            # 130 hits -> two pages of 100
    "KPC beta-lactamase": [KPC, SHARED],
    "carbapenemase": [KPC, NDM],
    "NDM-1": [NDM],
    "beta-lactamase NDM": [NDM],
    "TEM-1 beta-lactamase": [TEM, SHARED],
    "SHV-1 beta-lactamase": [SHV],
    "CTX-M-15": [],                          # no hit at all
}
GENERIC = [api_target(f"SYN-T-GEN{i}", f"SYN unrelated target {i}", acc=f"SYN-ACC-GEN{i}")
           for i in range(3)]               # /target.json ignores q, like the real list endpoint
http_log = []


class FakeResponse:
    def __init__(self, url, payload, status=200):
        self.url, self._payload, self.status_code = url, payload, status

    def json(self):
        return json.loads(json.dumps(self._payload))  # a fresh decoded copy, like requests

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"SYN HTTP {self.status_code}")


def fake_http_get(self, url, params=None, timeout=None, **kw):
    http_log.append((url, None if params is None else dict(params)))
    parts = urllib.parse.urlsplit(url)
    query = {k: v[0] for k, v in urllib.parse.parse_qs(parts.query).items()}
    query.update({k: str(v) for k, v in (params or {}).items()})
    path = parts.path
    if path == "/chembl/api/data/status.json":
        return FakeResponse(url, {"chembl_db_version": "SYN-RELEASE-1", "status": "UP"})
    if path == "/chembl/api/data/target/search.json":
        hits = SEARCH.get(query.get("q"), [])
    elif path == "/chembl/api/data/target.json":
        hits = GENERIC
    else:
        return FakeResponse(url, {"error_message": "SYN not found"}, 404)
    limit, offset = int(query.get("limit", 20)), int(query.get("offset", 0))
    nxt = None
    if offset + limit < len(hits):
        nxt = path + "?" + urllib.parse.urlencode(
            {"limit": limit, "offset": offset + limit, **({"q": query["q"]} if "q" in query else {})})
    return FakeResponse(url, {"page_meta": {"limit": limit, "next": nxt, "offset": offset,
                                            "previous": None, "total_count": len(hits)},
                              "targets": hits[offset:offset + limit]})


def run_http():
    log.update(constructed=0, fetch=[], net=[])
    http_log.clear()
    root = pathlib.Path(tempfile.mkdtemp(prefix="syn_discover_http_", dir=TMP))
    out, err = io.StringIO(), io.StringIO()
    with contextlib.ExitStack() as st:
        st.enter_context(mock.patch.object(mod, "ROOT", root))
        st.enter_context(mock.patch.object(mod, "RAW", root / "data" / "raw" / "target_discovery"))
        st.enter_context(mock.patch.object(mod, "REPORTS", root / "reports"))
        st.enter_context(mock.patch.object(mod, "CONFIG", root / "config"))
        st.enter_context(mock.patch.object(requests.Session, "get", fake_http_get))
        st.enter_context(mock.patch.object(socket.socket, "connect", guard("socket.connect")))
        st.enter_context(mock.patch.object(client_mod.time, "sleep", lambda s: None))
        for name in REAL:
            st.enter_context(mock.patch.object(pathlib.Path, name, spy(name)))
        st.enter_context(contextlib.redirect_stdout(out))
        st.enter_context(contextlib.redirect_stderr(err))
        try:
            rc = mod.main()
        except SystemExit as e:
            rc = e.code
        except Exception as e:  # noqa: BLE001
            rc = e
    rows, header = None, None
    csv_path = root / "reports" / "target_candidates.csv"
    if csv_path.exists():
        with REAL["open"](csv_path, newline="") as fh:
            reader = csv.DictReader(fh)
            rows, header = list(reader), reader.fieldnames
    return rc, out.getvalue(), err.getvalue(), root, rows, header


rc, out, err, root, rows, header = run_http()
check("V. real client over the mocked HTTP layer: exit 0, the real ChemblClient was used",
      rc == 0 and mod.ChemblClient is real_client_cls, f"{rc!r} {err[-300:]}")
data_calls = [(u, p) for u, p in http_log if not u.endswith("/status.json")]
first_pages = [(u, p) for u, p in data_calls if p is not None]
check("V.2 every search's first request goes to /target/search.json with q = that term "
      "(and limit 100, offset 0) as request params",
      first_pages == [(f"{API}/target/search.json", {"q": t, "limit": 100, "offset": 0})
                      for t in TERMS], f"{first_pages[:3]}")
later = [u for u, p in data_calls if p is None]
check("V.2 the second KPC-2 page follows page_meta.next: /target/search.json, q preserved, "
      "offset 100, no params re-sent",
      len(later) == 1 and urllib.parse.urlsplit(later[0]).path == "/chembl/api/data/target/search.json"
      and urllib.parse.parse_qs(urllib.parse.urlsplit(later[0]).query) == {
          "limit": ["100"], "offset": ["100"], "q": ["KPC-2"]}, f"{later}")
check("V.2 the unfiltered /target.json list endpoint (which ignores q) is never requested",
      data_calls != [] and all("/target/search.json" in u for u, _ in data_calls)
      and not any(urllib.parse.urlsplit(u).path.endswith("/target.json") for u, _ in http_log),
      f"{[u for u, _ in data_calls][:3]}")
rawdir = root / "data" / "raw" / "target_discovery"
sides = {}
for t in TERMS:
    label = "target_search_" + t.replace(" ", "_").replace("/", "-")
    hit = [p for p in rawdir.glob(f"{label}__*.provenance.json")] if rawdir.exists() else []
    sides[t] = (json.loads(REAL["read_text"](hit[0])), hit[0]) if len(hit) == 1 else (None, None)
check("V.3 every provenance sidecar: endpoint 'target/search', params {'q': term}, every URL "
      "on /target/search.json",
      all(sd is not None and sd["endpoint"] == "target/search" and sd["params"] == {"q": t}
          and sd["urls"] and all("/target/search.json" in u for u in sd["urls"])
          for t, (sd, _) in sides.items()),
      f"{[(t, sd and sd['endpoint'], sd and sd['urls'][:1]) for t, (sd, _) in sides.items()][:2]}")
kp = sides["KPC-2"][0] or {}
check("V.3 KPC-2 (130 hits) is paginated through page_meta.next: 2 pages, 130 records in "
      "order, total 130 on both pages",
      kp.get("n_records") == 130 and len(kp.get("urls", [])) == 2
      and [o["total_count"] for o in kp.get("total_count_observations", [])] == [130, 130]
      and [r["target_chembl_id"] for r in json.loads(REAL["read_text"](
          sides["KPC-2"][1].with_name(sides["KPC-2"][1].name.replace(".provenance.json", ".json"))))]
      == [r["target_chembl_id"] for r in SEARCH["KPC-2"]], f"{kp.get('urls')}")
raws = {}
for t, (sd, sp) in sides.items():
    if sp is not None:
        raws[t] = REAL["read_text"](sp.with_name(sp.name.replace(".provenance.json", ".json")))
check("V.3 raw files hold each search's own hits (not one shared list); the empty search is []",
      len(raws) == 8 and json.loads(raws["CTX-M-15"]) == []
      and [r["target_chembl_id"] for r in json.loads(raws["NDM-1"])] == ["SYN-T-NDM1"]
      and len(set(raws.values())) == 7, f"{len(set(raws.values()))} distinct of {len(raws)}")
arows, _ = audit(root)
check("V.3 audit recomputed from the search responses: KPC-2 COUNT_MATCH over 2 CONSISTENT "
      "pages; CTX-M-15 0 records COUNT_MATCH, SINGLE_PAGE",
      arows is not None and status_of(arows, "KPC-2")["completeness_status"] == "COUNT_MATCH"
      and status_of(arows, "KPC-2")["page_count"] == "2"
      and status_of(arows, "KPC-2")["page_total_consistency"] == "CONSISTENT"
      and status_of(arows, "CTX-M-15")["n_records"] == "0"
      and status_of(arows, "CTX-M-15")["completeness_status"] == "COUNT_MATCH"
      and status_of(arows, "CTX-M-15")["page_total_consistency"] == "SINGLE_PAGE", f"{arows}")
bid = by_id(rows)
want = {"SYN-T-KPC2": "KPC-2|KPC beta-lactamase|carbapenemase",
        "SYN-T-NDM1": "carbapenemase|NDM-1|beta-lactamase NDM",
        "SYN-T-CLASSA": "KPC beta-lactamase|TEM-1 beta-lactamase",
        "SYN-T-TEM1": "TEM-1 beta-lactamase", "SYN-T-SHV1": "SHV-1 beta-lactamase"}
check("V.4 overlapping searches deduplicate: 134 unique candidates (5 named + 129 KPC-2-only hits)",
      rows is not None and len(rows) == 134 and len(bid) == 134
      and count_line(out)[:1] == ["134 unique candidates (133 SINGLE PROTEIN)"], f"{count_line(out)}")
check("V.5 search_terms names exactly the searches that returned each target",
      all(bid.get(k, {}).get("search_terms") == v for k, v in want.items())
      and all(bid[f"SYN-T-KX{i:03d}"]["search_terms"] == "KPC-2" for i in range(129))
      and not any(r["target_chembl_id"].startswith("SYN-T-GEN") for r in rows or []),
      f"{[(k, bid.get(k, {}).get('search_terms')) for k in want]}")
check("V.5 no candidate is attributed to every search (the symptom of an ignored query)",
      rows is not None and not any(r["search_terms"].count("|") == len(TERMS) - 1 for r in rows))
check("V. SINGLE PROTEIN, organism and UniProt-style accession travel into the CSV for review",
      bid.get("SYN-T-KPC2", {}).get("target_type") == "SINGLE PROTEIN"
      and bid.get("SYN-T-KPC2", {}).get("organism") == "SYN organism"
      and bid.get("SYN-T-KPC2", {}).get("component_accessions") == "SYN-ACC-KPC2"
      and bid.get("SYN-T-CLASSA", {}).get("component_accessions") == "", f"{bid.get('SYN-T-KPC2')}")
tpl = json.loads(REAL["read_text"](root / "config" / "targets_confirmed.template.json")) \
    if (root / "config" / "targets_confirmed.template.json").exists() else None
check("V. template still carries no target ID or accession; no targets_confirmed.json is written",
      tpl is not None and tpl["chembl_release_verified"] == "SYN-RELEASE-1"
      and all(tpl["targets"][k]["target_chembl_id"] is None
              and tpl["targets"][k]["uniprot_accession"] is None
              for k in ("primary", "transfer_eval"))
      and not (root / "config" / "targets_confirmed.json").exists(), f"{tpl}")
check("V. mocked Session.get restored", requests.Session.get is real_session_get)

# -- isolation ------------------------------------------------------------------------------------
outside = [(k, str(p)) for k, p in touched
           if TMP != p.resolve() and TMP not in p.resolve().parents]
check("every pathlib read/write/open/mkdir stayed inside the temporary directory "
      "(real config/, data/ and reports/ never touched)", outside == [] and touched != [],
      f"{outside[:5]}")
check("no network guard triggered in any case", log["net"] == [])
check("patches restored (ChemblClient, Path methods, Session.get, socket.connect)",
      mod.ChemblClient is real_client_cls
      and all(getattr(pathlib.Path, n) is f for n, f in REAL.items())
      and requests.Session.get is real_session_get and socket.socket.connect is real_connect)

tmp_ctx.cleanup()
check("temporary directory removed", not TMP.exists())

n_pass = sum(results)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if n_pass == len(results) else 1)
