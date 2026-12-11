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
unchanged.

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
        out_dir = pathlib.Path(out_dir)
        path = out_dir / f"{label}__SYN-STAMP.json"
        path.write_text(json.dumps(item, indent=1))
        prov = Provenance(endpoint=endpoint, params=dict(params))
        prov.n_records = len(item)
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
check("H. one fetch_to_raw per search term, in order, with the existing arguments",
      [c["params"] for c in log["fetch"]] == [{"q": t} for t in TERMS]
      and all(c["endpoint"] == "target" and c["out_dir"] == raw and c["page_size"] == 100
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
