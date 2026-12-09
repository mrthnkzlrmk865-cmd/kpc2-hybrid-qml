"""
Offline contract test for ChemblClient.fetch_to_raw(): a negative max_records is rejected
before any side effect, and max_records=0 / a positive limit keep their behaviour.

Everything runs in temporary directories with mocked methods. chembl_release() returns a
synthetic SYN-RELEASE-* label, iter_records() or _get() serve synthetic SYN-RECORD-*
dicts, and requests.Session.get / socket.socket.connect are guards that record and fail
on any use, so no network access can happen. time.strftime, the module's _utcnow() and
Provenance() are wrapped to record calls (they still return their real results). Every
patch is a context manager, removed after each case.

WHAT THIS ESTABLISHES: a negative max_records raises ValueError with no directory
created, no timestamp or provenance made, no chembl_release() / iter_records() /
network call and no file written; max_records=0 still writes an empty data file and a
provenance sidecar with the release and zero records; a positive limit writes exactly
those records and the expected provenance fields; file naming and JSON layout follow
the existing code.

WHAT THIS DOES NOT ESTABLISH: anything about the live ChEMBL API, its schema or release
endpoint; _get()'s retry/policy handling; nothing about T7h (SPEC_ONLY / NOT
CONFIRMED), D-005, Phase 2 or Phase 6.

Run:  python3 -I -B scripts/test_chembl_client_fetch_to_raw.py   (needs `requests`, a
declared project dependency; makes no network call)
"""
import contextlib
import dataclasses
import json
import pathlib
import re
import socket
import sys
import tempfile
from unittest import mock

import requests

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.chembl import client as client_mod  # noqa: E402
from src.chembl.client import ChemblClient, Provenance  # noqa: E402

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""))


BASE = "https://SYN-host.invalid/api/data"
EP = "SYN_endpoint"
PARAMS = {"SYN_param": "SYN-value-1"}
RELEASE = "SYN-RELEASE-1"
R = [{"SYN-id": f"SYN-RECORD-{i}", "SYN-field-A": i, "SYN-nested": {"SYN-list": [i]}}
     for i in range(1, 6)]
FIRST_URL = f"{BASE}/{EP}.json"
PAGE2_URL = f"{BASE}/{EP}.json?SYN_param=SYN-value-1&limit=2&offset=2"
PAGES = {FIRST_URL: {"page_meta": {"total_count": 5, "next": PAGE2_URL}, EP: [R[0], R[1]]},
         PAGE2_URL: {"page_meta": {"total_count": 5, "next": None}, EP: [R[2], R[3], R[4]]}}
STAMP_RE = r"\d{8}T\d{6}Z"
UTC_RE = re.compile(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z")

log = {}  # name -> list of call records, reset per case


def reset_log():
    for k in ("release", "iter", "get", "net", "strftime", "utcnow", "prov", "sleep"):
        log[k] = []


@contextlib.contextmanager
def offline(iter_stub=None):
    """Patch release, network guards and recorders; optionally replace iter_records."""
    reset_log()
    real_strftime, real_utcnow, real_prov = client_mod.time.strftime, client_mod._utcnow, Provenance

    def fake_release(self):
        log["release"].append(True)
        return RELEASE

    def fake_get(self, url, params=None):
        log["get"].append((url, None if params is None else dict(params)))
        return PAGES[url], 200

    def guard(name):
        def g(*a, **k):
            log["net"].append(name)
            raise AssertionError(f"network access attempted via {name}")
        return g

    def rec_strftime(*a, **k):
        log["strftime"].append(a[:1])
        return real_strftime(*a, **k)

    def rec_utcnow():
        log["utcnow"].append(True)
        return real_utcnow()

    def rec_prov(*a, **k):
        log["prov"].append(True)
        return real_prov(*a, **k)

    with contextlib.ExitStack() as st:
        st.enter_context(mock.patch.object(ChemblClient, "chembl_release", fake_release))
        st.enter_context(mock.patch.object(ChemblClient, "_get", fake_get))
        if iter_stub is not None:
            st.enter_context(mock.patch.object(ChemblClient, "iter_records", iter_stub))
        st.enter_context(mock.patch.object(requests.Session, "get", guard("Session.get")))
        st.enter_context(mock.patch.object(socket.socket, "connect", guard("socket.connect")))
        st.enter_context(mock.patch.object(client_mod.time, "strftime", rec_strftime))
        st.enter_context(mock.patch.object(client_mod.time, "sleep", lambda s: log["sleep"].append(s)))
        st.enter_context(mock.patch.object(client_mod, "_utcnow", rec_utcnow))
        st.enter_context(mock.patch.object(client_mod, "Provenance", rec_prov))
        yield


def recording_iter(records):
    """An iter_records stand-in that records its arguments and yields `records`."""
    def stub(self, endpoint, params, *, page_size=1000, max_records=None, prov=None):
        log["iter"].append(dict(endpoint=endpoint, params=dict(params), page_size=page_size,
                                max_records=max_records, prov_is_provenance=isinstance(prov, Provenance)))
        yield from records
    return stub


tmp_ctx = tempfile.TemporaryDirectory(prefix="syn_fetch_to_raw_")
TMP = pathlib.Path(tmp_ctx.name)


def tree(p):
    return sorted(str(x.relative_to(p)) for x in p.rglob("*")) if p.exists() else None


# -- 1-5. negative max_records: no side effect at all ------------------------------------
for bad in (-1, -100):
    out_dir = TMP / f"SYN-out-negative{bad}" / "SYN-nested"
    err = None
    with offline(iter_stub=recording_iter(R)):
        try:
            ChemblClient(base_url=BASE).fetch_to_raw(EP, PARAMS, out_dir, "SYN-label",
                                                     page_size=2, max_records=bad)
        except Exception as e:  # noqa: BLE001
            err = e
    check(f"1. max_records={bad} -> ValueError naming fetch_to_raw, max_records and the value",
          type(err) is ValueError and "fetch_to_raw" in str(err) and "max_records" in str(err)
          and str(bad) in str(err), f"{type(err).__name__}: {err}")
    check(f"2. max_records={bad}: output directory (and its parent) not created",
          not out_dir.exists() and not out_dir.parent.exists())
    check(f"3+4. max_records={bad}: chembl_release() and iter_records() not called",
          log["release"] == [] and log["iter"] == [] and log["get"] == [])
    check(f"max_records={bad}: no timestamp, no _utcnow(), no Provenance created",
          log["strftime"] == [] and log["utcnow"] == [] and log["prov"] == [])
    check(f"5. max_records={bad}: no network method called", log["net"] == [])

existing = TMP / "SYN-out-existing"
existing.mkdir()
(existing / "SYN-keep.txt").write_text("SYN-untouched", encoding="utf-8")
before = tree(existing)
with offline(iter_stub=recording_iter(R)):
    try:
        ChemblClient(base_url=BASE).fetch_to_raw(EP, PARAMS, str(existing), "SYN-label", max_records=-3)
        err = None
    except ValueError as e:
        err = e
check("negative limit with an existing output directory (given as str): nothing written or changed",
      err is not None and tree(existing) == before
      and (existing / "SYN-keep.txt").read_text(encoding="utf-8") == "SYN-untouched"
      and log["release"] == [] and log["iter"] == [])
direct_err = None
with offline():
    try:
        list(ChemblClient(base_url=BASE).iter_records(EP, PARAMS, max_records=-1))
    except ValueError as e:
        direct_err = e
check("iter_records() still validates a negative limit itself (direct callers protected)",
      direct_err is not None and "iter_records" in str(direct_err) and log["get"] == [])


def files_of(out_dir, label):
    data = sorted(out_dir.glob(f"{label}__*.json"))
    data_files = [p for p in data if not p.name.endswith(".provenance.json")]
    side = [p for p in data if p.name.endswith(".provenance.json")]
    return data_files, side


PROV_FIELDS = [f.name for f in dataclasses.fields(Provenance)]

# -- 6. max_records=0: empty artifact + provenance, as before --------------------------------
out0 = TMP / "SYN-out-zero"
with offline(iter_stub=recording_iter([])):
    path0, prov0 = ChemblClient(base_url=BASE).fetch_to_raw(EP, PARAMS, out0, "SYN-label",
                                                            page_size=2, max_records=0)
data0, side0 = files_of(out0, "SYN-label")
check("6. max_records=0 accepted: directory created, release requested once, iter_records called "
      "with max_records=0",
      out0.is_dir() and log["release"] == [True] and len(log["iter"]) == 1
      and log["iter"][0] == dict(endpoint=EP, params=PARAMS, page_size=2, max_records=0,
                                 prov_is_provenance=True), f"{log['iter']}")
check("6. max_records=0 writes exactly two files: <label>__<stamp>.json and .provenance.json",
      len(data0) == 1 and len(side0) == 1 and data0[0] == path0
      and re.fullmatch(rf"SYN-label__{STAMP_RE}\.json", path0.name) is not None
      and side0[0].name == path0.name[:-len(".json")] + ".provenance.json"
      and sorted(p.name for p in out0.iterdir()) == sorted([path0.name, side0[0].name]))
side0_json = json.loads(side0[0].read_text(encoding="utf-8"))
check("6. max_records=0: data file is an empty JSON array, written as before",
      json.loads(path0.read_text(encoding="utf-8")) == [] and path0.read_text(encoding="utf-8") == "[]")
check("6. max_records=0: provenance has every field, the release, zero records, nothing fetched",
      list(side0_json) == PROV_FIELDS and side0_json["chembl_release"] == RELEASE
      and side0_json["n_records"] == 0 and side0_json["endpoint"] == EP
      and side0_json["params"] == PARAMS and side0_json["urls"] == []
      and side0_json["http_statuses"] == [] and side0_json["total_count_reported"] is None
      and UTC_RE.fullmatch(side0_json["started_utc"]) and UTC_RE.fullmatch(side0_json["finished_utc"])
      and side0_json == prov0.to_dict(), f"{side0_json}")
with offline():
    path0b, prov0b = ChemblClient(base_url=BASE).fetch_to_raw(EP, PARAMS, TMP / "SYN-out-zero-real",
                                                              "SYN-label", max_records=0)
check("6. max_records=0 through the real iter_records: no page request, empty file, n_records 0",
      log["get"] == [] and json.loads(path0b.read_text(encoding="utf-8")) == []
      and prov0b.n_records == 0 and prov0b.chembl_release == RELEASE and log["net"] == [])

# -- 7 + 8. positive limit ------------------------------------------------------------------
out3 = TMP / "SYN-out-three"
with offline():
    path3, prov3 = ChemblClient(base_url=BASE, pause=0.5).fetch_to_raw(
        EP, PARAMS, out3, "SYN-label", page_size=2, max_records=3)
data3, side3 = files_of(out3, "SYN-label")
written3 = json.loads(path3.read_text(encoding="utf-8"))
side3_json = json.loads(side3[0].read_text(encoding="utf-8"))
check("7. max_records=3 (real iter_records over mocked pages): exactly the first three synthetic "
      "records, in order, written with indent=1",
      written3 == R[:3] and path3.read_text(encoding="utf-8") == json.dumps(R[:3], indent=1)
      and len(data3) == 1 and len(side3) == 1)
check("7. max_records=3: release requested once, two pages requested with the existing params rule",
      log["release"] == [True]
      and log["get"] == [(FIRST_URL, {"SYN_param": "SYN-value-1", "limit": 2, "offset": 0}),
                         (PAGE2_URL, None)], f"{log['get']}")
check("8. provenance sidecar: every field, release, n_records 3, urls/statuses/total from the pages",
      list(side3_json) == PROV_FIELDS and side3_json == prov3.to_dict()
      and side3_json["chembl_release"] == RELEASE and side3_json["n_records"] == 3
      and side3_json["urls"] == [f"{FIRST_URL}?SYN_param=SYN-value-1&limit=2&offset=0", PAGE2_URL]
      and side3_json["http_statuses"] == [200, 200] and side3_json["total_count_reported"] == 5
      and side3_json["params"] == PARAMS and side3_json["client_version"] == "0.1",
      f"{side3_json}")
check("8. sidecar file is written with indent=2, as before",
      side3[0].read_text(encoding="utf-8") == json.dumps(prov3.to_dict(), indent=2))

outn = TMP / "SYN-out-unlimited"
with offline(iter_stub=recording_iter(R)):
    pathn, provn = ChemblClient(base_url=BASE).fetch_to_raw(EP, PARAMS, outn, "SYN-label")
check("7. max_records=None (mocked iterator): all records written, n_records 5, None forwarded",
      json.loads(pathn.read_text(encoding="utf-8")) == R and provn.n_records == 5
      and log["iter"][0]["max_records"] is None)

all_text = "".join(p.read_text(encoding="utf-8") for p in TMP.rglob("*.json"))
check("8. every written file holds only synthetic placeholders (SYN-* values, no other host)",
      "SYN-RECORD-" in all_text and RELEASE in all_text and "ebi.ac.uk" not in all_text
      and all(v.startswith("SYN") for rec in written3 for v in [rec["SYN-id"]]))
check("5. no network method called in any case", log["net"] == [])
check("patches restored: real chembl_release, iter_records, _get, Provenance, Session.get, "
      "socket.connect",
      ChemblClient.chembl_release.__qualname__ == "ChemblClient.chembl_release"
      and ChemblClient.iter_records.__qualname__ == "ChemblClient.iter_records"
      and ChemblClient._get.__qualname__ == "ChemblClient._get"
      and client_mod.Provenance is Provenance
      and requests.Session.get.__qualname__ == "Session.get"
      and socket.socket.connect.__qualname__ == "socket.connect")

tmp_ctx.cleanup()
check("temporary directory removed", not TMP.exists())

n_pass = sum(results)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if n_pass == len(results) else 1)
