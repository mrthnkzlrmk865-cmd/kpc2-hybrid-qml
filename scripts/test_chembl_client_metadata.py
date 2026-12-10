"""
Offline contract test for ChemblClient's metadata methods: status(), chembl_release()
and probe_schema() (with the _collection_key helper it relies on).

ChemblClient._get is replaced by a scripted fake that returns synthetic
(payload, status) pairs or raises synthetic exceptions, and records every call
(URL, the params object, a snapshot of the params). ChemblClient.status is wrapped by a
call counter that delegates to the real method. requests.Session.get and
socket.socket.connect are guards that record and fail on any use. All URLs are
https://SYN-host.invalid/... placeholders and all payloads are synthetic dicts. Every
patch is a context manager, removed after each case.

Contract checked (from the current code, unchanged by this test):
- status(): one _get("<base_url>/status.json", params=None) call, with the base URL's
  trailing slash removed; returns the payload object itself, unmodified; exceptions
  from _get propagate.
- chembl_release(): top-level string candidates in the order chembl_db_version,
  chembl_release, db_version, version; then a nested chembl_release dict with "name"
  before "chembl_release"; otherwise None. ChemblPolicyError and
  ChemblUnavailableError from status() give None; other exceptions propagate. One
  status() call per invocation.
- probe_schema(): one _get("<base_url>/<endpoint>.json", params) call, where params
  is a copy of the caller's dict with limit set to n; the collection is the endpoint
  key if present, else the first list-valued key other than page_meta in insertion
  order; fields maps every observed key, sorted, to the type name seen first;
  example_record is the first record; page_meta is passed through; the HTTP status
  returned by _get does not affect the result. Malformed shapes raise TypeError: a
  non-dict payload, a selected collection that is not a list (an exact endpoint key is
  never bypassed for a fallback list), or a non-dict record (the index is reported).

WHAT THIS DOES NOT ESTABLISH: anything about the live ChEMBL API, its status payload,
release naming or real record schemas; nothing about T7h (SPEC_ONLY / NOT CONFIRMED),
D-005, Phase 2 or Phase 6. No n validation is tested, because none exists.

Run:  python3 -I -B scripts/test_chembl_client_metadata.py   (needs `requests`, a
declared project dependency; makes no network call)
"""
import contextlib
import copy
import pathlib
import socket
import sys
from unittest import mock

import requests

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.chembl import client as client_mod  # noqa: E402
from src.chembl.client import (  # noqa: E402
    ChemblClient, ChemblPolicyError, ChemblUnavailableError,
)

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""))


BASE = "https://SYN-host.invalid/api/SYN-data"
BASE_SLASH = BASE + "/"

real_get = ChemblClient._get
real_status = ChemblClient.status
real_session_get = requests.Session.get
real_connect = socket.socket.connect

state = {}
ALL_GUARD_HITS = []  # across every case


@contextlib.contextmanager
def offline(script):
    """_get serves `script` items in order: (payload, status) tuples are returned,
    exceptions are raised. status() calls are counted; Session.get and socket.connect
    are guards."""
    state.clear()
    state.update(script=list(script), calls=[], status_calls=0, net=[], session_get=[])

    def fake_get(self, url, params=None):
        state["calls"].append((url, params, copy.deepcopy(params)))
        if not state["script"]:
            raise AssertionError("more _get calls than scripted")
        item = state["script"].pop(0)
        if isinstance(item, BaseException):
            raise item
        return item

    def counting_status(self):
        state["status_calls"] += 1
        return real_status(self)

    def guard_session_get(self, *a, **k):
        state["session_get"].append(a[:1])
        ALL_GUARD_HITS.append("Session.get")
        raise AssertionError("requests.Session.get called")

    def guard_connect(self, *a, **k):
        state["net"].append(a[:1])
        ALL_GUARD_HITS.append("socket.connect")
        raise AssertionError("real network access attempted")

    with contextlib.ExitStack() as st:
        st.enter_context(mock.patch.object(ChemblClient, "_get", fake_get))
        st.enter_context(mock.patch.object(ChemblClient, "status", counting_status))
        st.enter_context(mock.patch.object(requests.Session, "get", guard_session_get))
        st.enter_context(mock.patch.object(socket.socket, "connect", guard_connect))
        yield ChemblClient(base_url=BASE_SLASH)


def run(method, script, *args, **kwargs):
    err, out = None, None
    with offline(script) as c:
        try:
            out = getattr(c, method)(*args, **kwargs)
        except Exception as e:  # noqa: BLE001
            err = e
    return out, err


# -- status() -------------------------------------------------------------------------------
payload = {"SYN_status": "SYN-ok", "SYN_nested": {"SYN_list": [1, 2]}}
snap = copy.deepcopy(payload)
out, err = run("status", [(payload, 200)])
check("status: exactly one _get call", err is None and len(state["calls"]) == 1, f"{err!r}")
check("status: URL is <base_url>/status.json with the trailing slash of the base normalised",
      state["calls"][0][0] == f"{BASE}/status.json" and "//status" not in state["calls"][0][0],
      state["calls"][0][0])
check("status: params=None passed to _get", state["calls"][0][1] is None)
check("status: returns the exact payload object", out is payload)
check("status: payload not modified", payload == snap)
for exc in (RuntimeError("SYN-boom"), ChemblUnavailableError("SYN-down"),
            ChemblPolicyError("SYN-policy")):
    out, err = run("status", [exc])
    check(f"status: {type(exc).__name__} from _get propagates unchanged",
          err is exc and out is None and len(state["calls"]) == 1, f"{err!r}")

# -- chembl_release() -----------------------------------------------------------------------
CANDIDATES = ("chembl_db_version", "chembl_release", "db_version", "version")


def release(payload_or_exc):
    item = payload_or_exc if isinstance(payload_or_exc, BaseException) else (payload_or_exc, 200)
    return run("chembl_release", [item])


def check_release(name, payload_or_exc, expected):
    out, err = release(payload_or_exc)
    check(f"chembl_release: {name} -> {expected!r}, one status() call",
          err is None and out == expected and (expected is None or out is not None)
          and state["status_calls"] == 1 and len(state["calls"]) == 1
          and state["calls"][0][0] == f"{BASE}/status.json",
          f"out={out!r} err={err!r} status_calls={state['status_calls']}")


for key in CANDIDATES:
    check_release(f"only top-level {key}", {key: f"SYN-rel-{key}", "SYN_other": 1}, f"SYN-rel-{key}")

for i in range(len(CANDIDATES) - 1):
    present = CANDIDATES[i:]
    # Insert in reverse order so dict order cannot explain the result.
    p = {k: f"SYN-rel-{k}" for k in reversed(present)}
    check_release(f"precedence among {', '.join(present)}", p, f"SYN-rel-{CANDIDATES[i]}")

check_release("non-string earlier candidate is skipped for a later string one",
              {"chembl_db_version": 34, "chembl_release": None, "db_version": ["SYN"],
               "version": "SYN-rel-version"}, "SYN-rel-version")
check_release("top-level string db_version wins over nested chembl_release dict",
              {"chembl_release": {"name": "SYN-nested-name"}, "db_version": "SYN-rel-db"},
              "SYN-rel-db")
check_release("nested chembl_release dict with name",
              {"chembl_release": {"name": "SYN-nested-name", "SYN_x": 1}}, "SYN-nested-name")
check_release("nested chembl_release dict with chembl_release",
              {"chembl_release": {"chembl_release": "SYN-nested-rel"}}, "SYN-nested-rel")
check_release("nested dict with both: name first",
              {"chembl_release": {"chembl_release": "SYN-nested-rel", "name": "SYN-nested-name"}},
              "SYN-nested-name")
check_release("nested dict with neither supported field", {"chembl_release": {"SYN_other": "x"}}, None)
check_release("nested dict with non-string name/chembl_release",
              {"chembl_release": {"name": 7, "chembl_release": None}}, None)
check_release("empty payload (all candidates missing)", {}, None)
check_release("all candidates None", {k: None for k in CANDIDATES}, None)
check_release("all candidates non-string", {"chembl_db_version": 34, "chembl_release": 35.0,
                                            "db_version": ["SYN"], "version": True}, None)

for exc in (ChemblPolicyError("SYN-policy"), ChemblUnavailableError("SYN-down")):
    out, err = release(exc)
    check(f"chembl_release: {type(exc).__name__} from status() -> None, one status() call",
          err is None and out is None and state["status_calls"] == 1 and len(state["calls"]) == 1,
          f"out={out!r} err={err!r}")
for exc in (RuntimeError("SYN-unrelated"), requests.HTTPError("SYN-404")):
    out, err = release(exc)
    check(f"chembl_release: unrelated {type(exc).__name__} is not swallowed, one status() call",
          err is exc and state["status_calls"] == 1, f"err={err!r}")

# -- probe_schema(): A. endpoint collection key -------------------------------------------------
EP = "SYN_widget"
meta = {"SYN_limit": 3, "SYN_total": 99, "next": None}
recs = [{"SYN_id": "SYN-1", "SYN_val": 1.5}, {"SYN_id": "SYN-2", "SYN_val": 2.5}]
payload = {"SYN_earlier_list": [{"SYN_wrong": 1}], EP: recs, "page_meta": meta}
out, err = run("probe_schema", [(payload, 200)], EP)
check("probe A: endpoint key selected even when another list comes first",
      err is None and out["collection_key"] == EP and out["endpoint"] == EP, f"{out}")
check("probe A: page_meta passed through as the same object", out["page_meta"] is meta)
check("probe A: n_sampled is the record count (2)", out["n_sampled"] == 2)
check("probe A: example_record is the first record object", out["example_record"] is recs[0])
check("probe A: fields from the endpoint collection only",
      out["fields"] == {"SYN_id": "str", "SYN_val": "float"}, f"{out['fields']}")
check("probe A: result keys exactly as documented",
      list(out) == ["endpoint", "collection_key", "page_meta", "n_sampled", "fields",
                    "example_record"], f"{list(out)}")

# -- probe_schema(): B. fallback collection discovery -------------------------------------------
payload = {"page_meta": [{"SYN_meta_list": 1}], "SYN_scalar": 5, "SYN_dict": {"a": []},
           "SYN_first_list": [{"SYN_a": 1}], "SYN_second_list": [{"SYN_b": 2}, {"SYN_b": 3}]}
out, err = run("probe_schema", [(payload, 200)], EP)
check("probe B: first list-valued key other than page_meta chosen (page_meta list ignored)",
      err is None and out["collection_key"] == "SYN_first_list" and out["n_sampled"] == 1
      and out["fields"] == {"SYN_a": "int"}, f"{out}")
payload2 = {"SYN_second_list": [{"SYN_b": 2}], "SYN_first_list": [{"SYN_a": 1}]}
out, err = run("probe_schema", [(payload2, 200)], EP)
check("probe B: insertion order decides (reordered payload picks the other list)",
      err is None and out["collection_key"] == "SYN_second_list" and out["page_meta"] is None)
payload3 = {"SYN_empty_list": [], "SYN_full_list": [{"SYN_a": 1}]}
out, err = run("probe_schema", [(payload3, 200)], EP)
check("probe B: an empty list earlier in order is still the first list-valued key",
      err is None and out["collection_key"] == "SYN_empty_list" and out["n_sampled"] == 0)

# -- probe_schema(): C. field observation -------------------------------------------------------
r0 = {"SYN_z": 1, "SYN_a": {"SYN_inner": [1, {"SYN_deep": None}]}, "SYN_m": None}
r1 = {"SYN_z": "SYN-later-str", "SYN_b": [1, 2], "SYN_m": True}
r2 = {"SYN_c": 2.0, "SYN_a": "SYN-later-str", "SYN_d": False}
r0_snap = copy.deepcopy(r0)
out, err = run("probe_schema", [({EP: [r0, r1, r2]}, 200)], EP)
f = out["fields"] if out else {}
check("probe C: every observed field across all records present",
      err is None and set(f) == {"SYN_z", "SYN_a", "SYN_m", "SYN_b", "SYN_c", "SYN_d"}, f"{f}")
check("probe C: field names sorted", list(f) == sorted(f), f"{list(f)}")
check("probe C: first observed type kept (int/dict/NoneType not replaced by later types)",
      f.get("SYN_z") == "int" and f.get("SYN_a") == "dict" and f.get("SYN_m") == "NoneType", f"{f}")
check("probe C: type names for later-only fields (list, float, bool)",
      f.get("SYN_b") == "list" and f.get("SYN_c") == "float" and f.get("SYN_d") == "bool", f"{f}")
check("probe C: example_record is the first record, unchanged",
      out["example_record"] is r0 and r0 == r0_snap and out["n_sampled"] == 3)

# -- probe_schema(): D. empty and missing collections ------------------------------------------
meta = {"SYN_total": 0}
out, err = run("probe_schema", [({EP: [], "page_meta": meta}, 200)], EP)
check("probe D: existing empty endpoint list -> key kept, fields {}, n_sampled 0, example None",
      err is None and out["collection_key"] == EP and out["fields"] == {} and out["n_sampled"] == 0
      and out["example_record"] is None and out["page_meta"] is meta, f"{out}")
out, err = run("probe_schema", [({"page_meta": [], "SYN_scalar": "x", "SYN_dict": {}}, 200)], EP)
check("probe D: no list-valued collection -> key None, fields {}, n_sampled 0, example None",
      err is None and out["collection_key"] is None and out["fields"] == {}
      and out["n_sampled"] == 0 and out["example_record"] is None and out["page_meta"] == [], f"{out}")
out, err = run("probe_schema", [({}, 200)], EP)
check("probe D: empty payload -> key None, page_meta None, n_sampled 0",
      err is None and out["collection_key"] is None and out["page_meta"] is None
      and out["n_sampled"] == 0 and out["example_record"] is None)

# -- probe_schema(): E. request arguments -----------------------------------------------------
caller = {"SYN_filter": "SYN-v", "limit": 999, "SYN_other": [1, 2]}
caller_snap = copy.deepcopy(caller)
payload = {EP: [{"SYN_a": 1}]}
out, err = run("probe_schema", [(payload, 200)], EP, caller, n=5)
url, sent, sent_snap = state["calls"][0]
check("probe E: one _get call with URL <base_url>/<endpoint>.json",
      err is None and len(state["calls"]) == 1 and url == f"{BASE}/{EP}.json", url)
check("probe E: params passed is a copy, not the caller's dict", sent is not caller)
check("probe E: caller's dict not mutated (limit still 999)", caller == caller_snap)
check("probe E: existing params preserved and limit overridden to n=5",
      sent_snap == {"SYN_filter": "SYN-v", "limit": 5, "SYN_other": [1, 2]}, f"{sent_snap}")
check("probe E: the returned payload's collection is what is reported",
      out["example_record"] is payload[EP][0] and out["n_sampled"] == 1)
out, err = run("probe_schema", [(payload, 200)], EP)
check("probe E: params=None and default n -> params {'limit': 3}",
      err is None and state["calls"][0][2] == {"limit": 3}, f"{state['calls'][0][2]}")
out, err = run("probe_schema", [(payload, 200)], EP, {}, n=1)
check("probe E: params={} and n=1 -> params {'limit': 1}", state["calls"][0][2] == {"limit": 1})

payload = {"page_meta": {"SYN_total": 2}, EP: [{"SYN_a": 1}, {"SYN_b": "x"}]}
outs = []
for st in (200, 203, 299, 404, 503):
    out, err = run("probe_schema", [(payload, st)], EP)
    outs.append((st, out, err))
check("probe E: HTTP status from _get (200/203/299/404/503) does not alter the result",
      all(e is None for _, _, e in outs) and all(o == outs[0][1] for _, o, _ in outs),
      f"{[(s, e) for s, _, e in outs]}")
exc = ChemblUnavailableError("SYN-down")
out, err = run("probe_schema", [exc], EP)
check("probe E: exception from _get propagates", err is exc and out is None)

# -- probe_schema(): F. malformed payload shapes ------------------------------------------------
def type_error_with(err, *fragments):
    return type(err) is TypeError and all(fr in str(err) for fr in fragments)


for bad in (None, [{"SYN_a": 1}], "SYN-string-payload-SYN_widget", 7, 3.5, ("SYN",)):
    out, err = run("probe_schema", [(bad, 200)], EP)
    check(f"probe F: top-level {type(bad).__name__} payload -> TypeError naming probe_schema, "
          f"endpoint, dict and {type(bad).__name__}",
          out is None and type_error_with(err, "probe_schema", EP, "dict", type(bad).__name__)
          and len(state["calls"]) == 1, f"{err!r}")

for bad in (None, {"SYN_a": 1}, "SYN-str", 5, ({"SYN_a": 1},)):
    payload = {"SYN_valid_list": [{"SYN_a": 1}], EP: bad, "page_meta": {"SYN_total": 1}}
    out, err = run("probe_schema", [(payload, 200)], EP)
    check(f"probe F: exact endpoint key holding {type(bad).__name__} -> TypeError (no fallback to "
          f"the other list), naming endpoint, key, list and {type(bad).__name__}",
          out is None and type_error_with(err, "probe_schema", repr(EP), "collection key",
                                          "list", type(bad).__name__), f"{err!r}")

for bad in (None, "SYN-str", 9, ["SYN", "nested"]):
    payload = {"page_meta": {"SYN_total": 1}, "SYN_fallback": [bad, {"SYN_a": 1}]}
    out, err = run("probe_schema", [(payload, 200)], EP)
    check(f"probe F: fallback list with a {type(bad).__name__} record at index 0 -> TypeError "
          f"naming endpoint, key SYN_fallback, index 0, dict and {type(bad).__name__}",
          out is None and type_error_with(err, "probe_schema", EP, "'SYN_fallback'", "index 0",
                                          "dict", type(bad).__name__), f"{err!r}")

payload = {EP: [{"SYN_a": 1}, {"SYN_b": 2}, {"SYN_c": 3}, "SYN-bad-record", {"SYN_d": 4}]}
out, err = run("probe_schema", [(payload, 200)], EP)
check("probe F: malformed record at a later position -> TypeError reporting index 3 and str",
      out is None and type_error_with(err, repr(EP), "index 3", "dict", "str")
      and "index 0" not in str(err), f"{err!r}")
check("probe F: no partial result returned when a later record is malformed", out is None)

recs = [{"SYN_ep": 1}]
payload = {"SYN_earlier": [{"SYN_wrong": 1}], EP: recs}
out, err = run("probe_schema", [(payload, 200)], EP)
check("probe F: valid endpoint list still wins over an earlier fallback list",
      err is None and out["collection_key"] == EP and out["example_record"] is recs[0]
      and out["fields"] == {"SYN_ep": "int"}, f"{err!r}")
out, err = run("probe_schema", [({"SYN_earlier": ["SYN-not-a-dict"], EP: []}, 200)], EP)
check("probe F: empty endpoint list stays valid (earlier malformed fallback list never read)",
      err is None and out["collection_key"] == EP and out["n_sampled"] == 0
      and out["fields"] == {} and out["example_record"] is None, f"{err!r}")
out, err = run("probe_schema", [({"page_meta": None, "SYN_scalar": "x", "SYN_none": None}, 200)], EP)
check("probe F: no collection key stays a valid empty result",
      err is None and out["collection_key"] is None and out["n_sampled"] == 0
      and out["fields"] == {} and out["example_record"] is None and out["page_meta"] is None,
      f"{err!r}")

# -- network isolation and restoration ----------------------------------------------------------
check("guards: socket.connect and Session.get never triggered in any case",
      ALL_GUARD_HITS == [], f"{ALL_GUARD_HITS}")
check("guards: all patches restored (_get, status, Session.get, socket.connect)",
      ChemblClient._get is real_get and ChemblClient.status is real_status
      and requests.Session.get is real_session_get and socket.socket.connect is real_connect
      and client_mod.ChemblClient is ChemblClient)

n_pass = sum(results)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if n_pass == len(results) else 1)
