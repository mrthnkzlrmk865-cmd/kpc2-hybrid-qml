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
the existing code. Failure atomicity (real fetch_to_raw + real iter_records, only _get
routed): a malformed first or second page raises iter_records' TypeError unchanged out of
fetch_to_raw, no further page is requested, and neither a data file nor a provenance
sidecar is written; an existing output directory's files are left byte-for-byte intact; a
valid two-page retrieval writes all records and a correct sidecar. Staged publishing
(13-19): injected OSErrors while writing either temporary file or during either
os.replace leave no final artifact and no temporary file and re-raise the original
error; an existing data or sidecar path is refused before any temporary file is created
and left byte-for-byte intact; a successful run leaves exactly the two final files.
Collisions (20-24): a dangling symlink at either final path, or one appearing between
the two publishes, is refused and left unchanged (lexists, not exists); a directory and
a symlink to an existing file are refused too. Per-page totals (25): the sidecar gains
total_count_observations as its last key (existing keys and values unchanged), with raw
JSON types and absent/null kept apart across a five-page retrieval. Symlink cases are
reported as [SKIP] with a reason, never as passes, if the platform cannot create symlinks.
Nested search endpoint (26): fetch_to_raw("target/search", ...) requests /target/search.json,
follows the next link and records endpoint, params and both URLs in the sidecar.

WHAT THIS DOES NOT ESTABLISH: anything about the live ChEMBL API, its schema or release
endpoint; _get()'s retry/policy handling; nothing about T7h (SPEC_ONLY / NOT
CONFIRMED), D-005, Phase 2 or Phase 6.

Run:  python3 -I -B scripts/test_chembl_client_fetch_to_raw.py   (needs `requests`, a
declared project dependency; makes no network call)
"""
import contextlib
import dataclasses
import json
import os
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
STATUS = {}  # url -> HTTP status returned by the fake _get (default 200)
STAMP_RE = r"\d{8}T\d{6}Z"
UTC_RE = re.compile(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z")

log = {}  # name -> list of call records, reset per case


def reset_log():
    for k in ("release", "iter", "get", "net", "strftime", "utcnow", "prov", "sleep"):
        log[k] = []


@contextlib.contextmanager
def offline(iter_stub=None, pages=None, statuses=None, stamp=None):
    """Patch release, network guards and recorders; optionally replace iter_records, and
    add or override routed pages/statuses for this case only."""
    reset_log()
    real_strftime, real_utcnow, real_prov = client_mod.time.strftime, client_mod._utcnow, Provenance

    def fake_release(self):
        log["release"].append(True)
        return RELEASE

    def fake_get(self, url, params=None):
        log["get"].append((url, None if params is None else dict(params)))
        return PAGES[url], STATUS.get(url, 200)

    def guard(name):
        def g(*a, **k):
            log["net"].append(name)
            raise AssertionError(f"network access attempted via {name}")
        return g

    def rec_strftime(*a, **k):
        log["strftime"].append(a[:1])
        if stamp is not None and a and a[0] == "%Y%m%dT%H%M%SZ":  # the file-name stamp only
            return stamp
        return real_strftime(*a, **k)

    def rec_utcnow():
        log["utcnow"].append(True)
        return real_utcnow()

    def rec_prov(*a, **k):
        obj = real_prov(*a, **k)
        log["prov"].append(obj)   # the real instance, so in-flight accounting is inspectable
        return obj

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
        st.enter_context(mock.patch.dict(PAGES, pages or {}))
        st.enter_context(mock.patch.dict(STATUS, statuses or {}))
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

# -- 9-12. failure atomicity on malformed pages (real fetch_to_raw + real iter_records) -------
PAGE3_URL = f"{BASE}/{EP}.json?SYN_param=SYN-value-1&limit=2&offset=4"  # never routed
PROV_URL1 = f"{FIRST_URL}?SYN_param=SYN-value-1&limit=2&offset=0"
BAD_PAGE1 = {"page_meta": {"total_count": 5, "next": PAGE2_URL}, EP: [R[0], "SYN-bad-record-1"]}
BAD_PAGE2 = {"page_meta": {"total_count": 5, "next": PAGE3_URL}, EP: [R[2], R[3], 42]}


def raised_in_iter_records(err):
    """True if the innermost traceback frame is inside the real ChemblClient.iter_records."""
    tb = err.__traceback__
    while tb is not None and tb.tb_next is not None:
        tb = tb.tb_next
    return tb is not None and tb.tb_frame.f_code is ChemblClient.iter_records.__code__


def direct_iter_error(pages):
    """The TypeError the real iter_records raises on its own for the same pages."""
    with offline(pages=pages):
        try:
            list(ChemblClient(base_url=BASE).iter_records(EP, PARAMS, page_size=2))
        except TypeError as e:
            return e
    return None


def run_fetch(out_dir, pages, **kw):
    err = None
    with offline(pages=pages, **kw):
        try:
            ChemblClient(base_url=BASE, pause=0.5).fetch_to_raw(EP, PARAMS, out_dir, "SYN-label",
                                                                page_size=2)
        except Exception as e:  # noqa: BLE001
            err = e
    return err


def no_artifacts(out_dir):
    return (out_dir.is_dir() and list(out_dir.glob("*.json")) == []
            and list(out_dir.glob("SYN-label__*")) == [])


# A. malformed first page
outA = TMP / "SYN-out-bad-first"
ref = direct_iter_error({FIRST_URL: BAD_PAGE1})
err = run_fetch(outA, {FIRST_URL: BAD_PAGE1})
check("9A. malformed first page -> TypeError from fetch_to_raw naming iter_records, endpoint, "
      "index 1",
      type(err) is TypeError and "iter_records" in str(err) and repr(EP) in str(err)
      and "index 1" in str(err) and "dict" in str(err) and "str" in str(err), f"{err!r}")
check("9A. same error as the real iter_records raises on its own, raised inside iter_records, "
      "not wrapped or chained",
      ref is not None and type(err) is type(ref) and str(err) == str(ref)
      and raised_in_iter_records(err) and err.__cause__ is None and err.__context__ is None)
check("9A. only the first page requested; release requested once; no pause",
      log["get"] == [(FIRST_URL, {"SYN_param": "SYN-value-1", "limit": 2, "offset": 0})]
      and log["release"] == [True] and log["sleep"] == [], f"{log['get']}")
check("9A. output directory exists but holds no data file and no provenance sidecar",
      no_artifacts(outA) and list(outA.iterdir()) == [], f"{tree(outA)}")
check("9A. in-flight provenance: first page URL/status recorded, zero records delivered",
      len(log["prov"]) == 1 and log["prov"][0].n_records == 0
      and log["prov"][0].urls == [PROV_URL1] and log["prov"][0].http_statuses == [200])
check("9A. no network method called", log["net"] == [])

# B. malformed second page after a valid first page
outB = TMP / "SYN-out-bad-second"
ref = direct_iter_error({PAGE2_URL: BAD_PAGE2})
err = run_fetch(outB, {PAGE2_URL: BAD_PAGE2}, statuses={PAGE2_URL: 203})
check("10B. malformed second page -> TypeError naming iter_records, endpoint, index 2, int",
      type(err) is TypeError and "iter_records" in str(err) and repr(EP) in str(err)
      and "index 2" in str(err) and "int" in str(err), f"{err!r}")
check("10B. error propagates unchanged from iter_records (same message, innermost frame in "
      "iter_records, no cause/context)",
      ref is not None and str(err) == str(ref) and raised_in_iter_records(err)
      and err.__cause__ is None and err.__context__ is None)
check("10B. both pages requested (page 2 with params None), page 3 never requested",
      log["get"] == [(FIRST_URL, {"SYN_param": "SYN-value-1", "limit": 2, "offset": 0}),
                     (PAGE2_URL, None)] and log["sleep"] == [0.5], f"{log['get']}")
pv = log["prov"][0] if log["prov"] else None
check("10B. page 1's two records were delivered to the list() consumer before the failure "
      "(in-flight n_records 2, both pages' URL/status recorded, total from page 1)",
      pv is not None and pv.n_records == 2 and pv.urls == [PROV_URL1, PAGE2_URL]
      and pv.http_statuses == [200, 203] and pv.total_count_reported == 5
      and pv.chembl_release == RELEASE and pv.finished_utc == "",  # never finished
      f"{pv}")
check("10B. no partial data file and no provenance sidecar; directory empty",
      no_artifacts(outB) and list(outB.iterdir()) == [], f"{tree(outB)}")
check("10B. no network method called", log["net"] == [])

# C. existing output directory preserved
outC = TMP / "SYN-out-existing-bad-second"
outC.mkdir()
sentinel = outC / "SYN-label__SYN-sentinel.json"   # matches the label glob on purpose
sentinel_bytes = b'["SYN-SENTINEL", {"SYN-k": 1}]\n'
sentinel.write_bytes(sentinel_bytes)
other = outC / "SYN-other.txt"
other.write_bytes(b"SYN-other-bytes")
stat_before = {q.name: q.stat().st_mtime_ns for q in outC.iterdir()}
err = run_fetch(outC, {PAGE2_URL: BAD_PAGE2})
check("11C. existing directory: original TypeError propagates (index 2)",
      type(err) is TypeError and "index 2" in str(err) and raised_in_iter_records(err), f"{err!r}")
check("11C. sentinel files unchanged byte-for-byte and not rewritten (mtime unchanged)",
      sentinel.read_bytes() == sentinel_bytes and other.read_bytes() == b"SYN-other-bytes"
      and {q.name: q.stat().st_mtime_ns for q in outC.iterdir()} == stat_before)
check("11C. no file added or removed (no data file, no provenance sidecar)",
      sorted(q.name for q in outC.iterdir()) == sorted(stat_before)
      and list(outC.glob("*.provenance.json")) == [], f"{tree(outC)}")

# D. valid two-page retrieval regression (real methods, distinct statuses)
outD = TMP / "SYN-out-valid-two-pages"
with offline(statuses={FIRST_URL: 200, PAGE2_URL: 203}):
    pathD, provD = ChemblClient(base_url=BASE, pause=0.5).fetch_to_raw(EP, PARAMS, outD,
                                                                        "SYN-label", page_size=2)
dataD, sideD = files_of(outD, "SYN-label")
sideD_json = json.loads(sideD[0].read_text(encoding="utf-8")) if sideD else {}
check("12D. valid two pages: both requested, all five records written in order",
      log["get"] == [(FIRST_URL, {"SYN_param": "SYN-value-1", "limit": 2, "offset": 0}),
                     (PAGE2_URL, None)]
      and json.loads(pathD.read_text(encoding="utf-8")) == R and dataD == [pathD])
check("12D. provenance sidecar exists: n_records 5, both URLs, statuses [200, 203], release",
      len(sideD) == 1 and sideD_json == provD.to_dict() and sideD_json["n_records"] == 5
      and sideD_json["urls"] == [PROV_URL1, PAGE2_URL] and sideD_json["http_statuses"] == [200, 203]
      and sideD_json["chembl_release"] == RELEASE and sideD_json["total_count_reported"] == 5,
      f"{sideD_json}")
check("12D. exactly two files written and no network method called",
      sorted(q.name for q in outD.iterdir()) == sorted([pathD.name, sideD[0].name])
      and log["net"] == [])
check("records unmodified by every case", R == [
    {"SYN-id": f"SYN-RECORD-{i}", "SYN-field-A": i, "SYN-nested": {"SYN-list": [i]}}
    for i in range(1, 6)])

# -- 13-19. staged writes: rollback on caught write/publish failures --------------------------
FIXED = "20260101T000000Z"
DATA_NAME, SIDE_NAME = f"SYN-label__{FIXED}.json", f"SYN-label__{FIXED}.provenance.json"
real_path_open, real_replace = pathlib.Path.open, client_mod.os.replace
io_log = {}


def is_tmp(name):
    return name.endswith(".tmp") or name.startswith(".")


class HalfThenFail:
    """File proxy: the first write() stores half of the text, then raises OSError."""

    def __init__(self, fh, exc):
        self.fh, self.exc = fh, exc

    def write(self, text):
        self.fh.write(text[: len(text) // 2])
        self.fh.flush()
        raise self.exc

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.fh.close()
        return False


@contextlib.contextmanager
def inject(fail_open=None, fail_replace_call=None, after_replace=None, exc=None):
    """fail_open: 'data' or 'provenance' -> that temporary file's write fails half-way.
    fail_replace_call: n -> the n-th os.replace raises `exc` without moving anything.
    after_replace: callable(n) run after a successful n-th os.replace."""
    io_log.update(tmp_opens=[], replaces=[], seen_at_fail=None)

    def spy_open(self, mode="r", *a, **k):
        if is_tmp(self.name):
            io_log["tmp_opens"].append((self.name, mode))
            kind = "provenance" if ".provenance." in self.name else "data"
            if kind == fail_open:
                io_log["seen_at_fail"] = sorted(q.name for q in self.parent.iterdir())
                return HalfThenFail(real_path_open(self, mode, *a, **k), exc)
        return real_path_open(self, mode, *a, **k)

    def spy_replace(src, dst, *a, **k):
        n = len(io_log["replaces"]) + 1
        io_log["replaces"].append((pathlib.Path(src).name, pathlib.Path(dst).name))
        if n == fail_replace_call:
            io_log["seen_at_fail"] = sorted(q.name for q in pathlib.Path(dst).parent.iterdir())
            raise exc
        out = real_replace(src, dst, *a, **k)
        if after_replace is not None:
            after_replace(n, pathlib.Path(dst))
        return out

    with mock.patch.object(pathlib.Path, "open", spy_open), \
         mock.patch.object(client_mod.os, "replace", spy_replace):
        yield


def staged_run(out_dir, **inject_kw):
    err, ret = None, None
    with offline(stamp=FIXED), inject(**inject_kw):
        try:
            ret = ChemblClient(base_url=BASE).fetch_to_raw(EP, PARAMS, out_dir, "SYN-label",
                                                           page_size=2)
        except Exception as e:  # noqa: BLE001
            err = e
    return err, ret


def listing(d):
    return sorted(q.name for q in d.iterdir())


# A. data temporary-file write fails
outSA = TMP / "SYN-stage-data-write"
exc = OSError("SYN-injected-data-write")
err, _ = staged_run(outSA, fail_open="data", exc=exc)
check("13A. data temp write OSError: the original exception object propagates",
      err is exc and log["net"] == [], f"{err!r}")
check("13A. no final data file, no sidecar and no temporary file remain (directory empty)",
      listing(outSA) == [], f"{listing(outSA)}")
check("13A. failure was inside the temporary write (one temp opened with 'x', no publish)",
      len(io_log["tmp_opens"]) == 1 and io_log["tmp_opens"][0][1] == "x"
      and io_log["tmp_opens"][0][0].startswith(f".{DATA_NAME}.") and io_log["replaces"] == [])

# B. provenance temporary-file write fails after the data temp was written
outSB = TMP / "SYN-stage-prov-write"
exc = OSError("SYN-injected-prov-write")
err, _ = staged_run(outSB, fail_open="provenance", exc=exc)
check("14B. provenance temp write OSError: the original exception object propagates",
      err is exc, f"{err!r}")
check("14B. the data temp file had been written before the failure (seen in the directory)",
      io_log["seen_at_fail"] is not None and any(n.startswith(f".{DATA_NAME}.") and is_tmp(n)
                                                 for n in io_log["seen_at_fail"]),
      f"{io_log['seen_at_fail']}")
check("14B. no final artifact and both temporary files removed (directory empty), no publish",
      listing(outSB) == [] and io_log["replaces"] == [], f"{listing(outSB)}")

# C. first publish (data) fails
outSC = TMP / "SYN-stage-publish-1"
exc = OSError("SYN-injected-publish-1")
err, _ = staged_run(outSC, fail_replace_call=1, exc=exc)
check("15C. first os.replace OSError: original exception propagates",
      err is exc and len(io_log["replaces"]) == 1 and io_log["replaces"][0][1] == DATA_NAME,
      f"{err!r} {io_log['replaces']}")
check("15C. both temps existed at the failure; afterwards no final artifact and no temp remain",
      io_log["seen_at_fail"] is not None and len(io_log["seen_at_fail"]) == 2
      and all(is_tmp(n) for n in io_log["seen_at_fail"]) and listing(outSC) == [],
      f"{io_log['seen_at_fail']} -> {listing(outSC)}")

# D. second publish (sidecar) fails after the data file was published
outSD = TMP / "SYN-stage-publish-2"
exc = OSError("SYN-injected-publish-2")
err, _ = staged_run(outSD, fail_replace_call=2, exc=exc)
check("16D. second os.replace OSError: original exception propagates",
      err is exc and [d for _, d in io_log["replaces"]] == [DATA_NAME, SIDE_NAME],
      f"{err!r} {io_log['replaces']}")
check("16D. the data file had been published when the sidecar publish failed",
      io_log["seen_at_fail"] is not None and DATA_NAME in io_log["seen_at_fail"],
      f"{io_log['seen_at_fail']}")
check("16D. published data file rolled back; no final artifact and no temp remain",
      listing(outSD) == [], f"{listing(outSD)}")

# E. existing data path
outSE = TMP / "SYN-stage-collide-data"
outSE.mkdir()
(outSE / DATA_NAME).write_bytes(b'["SYN-PREEXISTING-DATA"]')
mt = (outSE / DATA_NAME).stat().st_mtime_ns
err, _ = staged_run(outSE)
check("17E. existing data path -> FileExistsError naming it",
      type(err) is FileExistsError and DATA_NAME in str(err), f"{err!r}")
check("17E. existing data file unchanged byte-for-byte (and mtime); nothing added",
      (outSE / DATA_NAME).read_bytes() == b'["SYN-PREEXISTING-DATA"]'
      and (outSE / DATA_NAME).stat().st_mtime_ns == mt and listing(outSE) == [DATA_NAME],
      f"{listing(outSE)}")
check("17E. refused before any temporary file was created or published",
      io_log["tmp_opens"] == [] and io_log["replaces"] == [])

# F. existing sidecar path
outSF = TMP / "SYN-stage-collide-sidecar"
outSF.mkdir()
(outSF / SIDE_NAME).write_bytes(b'{"SYN-preexisting": "sidecar"}')
mt = (outSF / SIDE_NAME).stat().st_mtime_ns
err, _ = staged_run(outSF)
check("18F. existing sidecar path -> FileExistsError naming it",
      type(err) is FileExistsError and SIDE_NAME in str(err), f"{err!r}")
check("18F. existing sidecar unchanged byte-for-byte (and mtime); no data file or temp added",
      (outSF / SIDE_NAME).read_bytes() == b'{"SYN-preexisting": "sidecar"}'
      and (outSF / SIDE_NAME).stat().st_mtime_ns == mt and listing(outSF) == [SIDE_NAME],
      f"{listing(outSF)}")
check("18F. refused before any temporary file was created or published",
      io_log["tmp_opens"] == [] and io_log["replaces"] == [])

# F'. a sidecar appearing between the data publish and the sidecar publish
outSF2 = TMP / "SYN-stage-collide-late"
foreign = b'{"SYN-foreign": "late"}'


def plant_sidecar(n, dst):
    if n == 1:
        (dst.parent / SIDE_NAME).write_bytes(foreign)


err, _ = staged_run(outSF2, after_replace=plant_sidecar)
check("18F'. sidecar created by someone else after the data publish -> FileExistsError, "
      "not overwritten; data rolled back; temps removed",
      type(err) is FileExistsError and SIDE_NAME in str(err) and len(io_log["replaces"]) == 1
      and listing(outSF2) == [SIDE_NAME] and (outSF2 / SIDE_NAME).read_bytes() == foreign,
      f"{err!r} {listing(outSF2)}")

# -- 20-24. symlink and directory collisions -----------------------------------------------------
skipped = []


def symlinks_supported():
    probe_dir = TMP / "SYN-symlink-probe"
    probe_dir.mkdir()
    try:
        os.symlink(probe_dir / "SYN-missing", probe_dir / "SYN-link")
        return True, ""
    except (OSError, NotImplementedError, AttributeError) as e:
        return False, f"{type(e).__name__}: {e}"


def is_same_link(path, target):
    return path.is_symlink() and os.readlink(path) == str(target) and not os.path.exists(target)


SYMLINKS_OK, SYMLINK_WHY = symlinks_supported()
if SYMLINKS_OK:
    # A. dangling symlink at the data path
    outLA = TMP / "SYN-link-data"
    outLA.mkdir()
    tgtA = outLA / "SYN-nonexistent-target-A"
    os.symlink(tgtA, outLA / DATA_NAME)
    err, _ = staged_run(outLA)
    check("20A. dangling symlink at the data path -> FileExistsError naming it",
          type(err) is FileExistsError and DATA_NAME in str(err), f"{err!r}")
    check("20A. symlink kept, same target, target still absent; no sidecar or temp added",
          is_same_link(outLA / DATA_NAME, tgtA) and listing(outLA) == [DATA_NAME],
          f"{listing(outLA)}")
    check("20A. refused before any temporary file was created or published",
          io_log["tmp_opens"] == [] and io_log["replaces"] == [])

    # B. dangling symlink at the sidecar path
    outLB = TMP / "SYN-link-sidecar"
    outLB.mkdir()
    tgtB = outLB / "SYN-nonexistent-target-B"
    os.symlink(tgtB, outLB / SIDE_NAME)
    err, _ = staged_run(outLB)
    check("21B. dangling symlink at the sidecar path -> FileExistsError naming it",
          type(err) is FileExistsError and SIDE_NAME in str(err), f"{err!r}")
    check("21B. symlink kept, same target, target still absent; no data file or temp added",
          is_same_link(outLB / SIDE_NAME, tgtB) and listing(outLB) == [SIDE_NAME],
          f"{listing(outLB)}")
    check("21B. refused before any temporary file was created or published",
          io_log["tmp_opens"] == [] and io_log["replaces"] == [])

    # C. dangling symlink appears between the two publishes
    outLC = TMP / "SYN-link-late"
    tgtC = TMP / "SYN-nonexistent-target-C"

    def plant_dangling(n, dst):
        if n == 1:
            os.symlink(tgtC, dst.parent / SIDE_NAME)

    err, _ = staged_run(outLC, after_replace=plant_dangling)
    check("22C. dangling sidecar symlink created after the data publish -> FileExistsError from "
          "the pre-publish re-check (only one os.replace ran)",
          type(err) is FileExistsError and SIDE_NAME in str(err) and len(io_log["replaces"]) == 1,
          f"{err!r} {io_log['replaces']}")
    check("22C. foreign symlink unchanged; this call's data file rolled back; temps removed",
          is_same_link(outLC / SIDE_NAME, tgtC) and listing(outLC) == [SIDE_NAME],
          f"{listing(outLC)}")

    # live symlink to an existing file (behaviour preserved)
    outLD = TMP / "SYN-link-live"
    outLD.mkdir()
    real_target = TMP / "SYN-live-target.json"
    real_target.write_bytes(b'["SYN-live-target"]')
    os.symlink(real_target, outLD / SIDE_NAME)
    err, _ = staged_run(outLD)
    check("23. symlink to an existing file at the sidecar path -> FileExistsError; link and "
          "target unchanged; nothing added",
          type(err) is FileExistsError and (outLD / SIDE_NAME).is_symlink()
          and os.readlink(outLD / SIDE_NAME) == str(real_target)
          and real_target.read_bytes() == b'["SYN-live-target"]' and listing(outLD) == [SIDE_NAME]
          and io_log["tmp_opens"] == [], f"{err!r} {listing(outLD)}")
else:
    for name in ("20A. dangling symlink at the data path", "21B. dangling symlink at the sidecar path",
                 "22C. dangling symlink between the publishes", "23. symlink to an existing file"):
        skipped.append(name)
        print(f"[SKIP] {name}  (symlinks unsupported here: {SYMLINK_WHY})")

# directory at the data path (behaviour preserved; no symlink needed)
outLE = TMP / "SYN-dir-collision"
outLE.mkdir()
(outLE / DATA_NAME).mkdir()
(outLE / DATA_NAME / "SYN-inner.txt").write_bytes(b"SYN-inner")
err, _ = staged_run(outLE)
check("24. directory at the data path -> FileExistsError; directory and its content unchanged; "
      "nothing added",
      type(err) is FileExistsError and (outLE / DATA_NAME).is_dir()
      and (outLE / DATA_NAME / "SYN-inner.txt").read_bytes() == b"SYN-inner"
      and listing(outLE) == [DATA_NAME] and io_log["tmp_opens"] == [], f"{err!r} {listing(outLE)}")

# G. success
outSG = TMP / "SYN-stage-success"
err, ret = staged_run(outSG)
check("19G. success: exactly the two final files, no temporary file left",
      err is None and listing(outSG) == sorted([DATA_NAME, SIDE_NAME]), f"{err!r} {listing(outSG)}")
pathG, provG = ret if ret else (None, None)
check("19G. returned path is the data file; data JSON identical to json.dumps(records, indent=1)",
      pathG == outSG / DATA_NAME
      and (outSG / DATA_NAME).read_text(encoding="utf-8") == json.dumps(R, indent=1))
sideG = json.loads((outSG / SIDE_NAME).read_text(encoding="utf-8")) if pathG else {}
check("19G. sidecar text identical to json.dumps(prov.to_dict(), indent=2); contract fields",
      (outSG / SIDE_NAME).read_text(encoding="utf-8") == json.dumps(provG.to_dict(), indent=2)
      and list(sideG) == PROV_FIELDS and sideG["n_records"] == 5 and sideG["chembl_release"] == RELEASE
      and sideG["urls"] == [PROV_URL1, PAGE2_URL] and sideG["http_statuses"] == [200, 200]
      and UTC_RE.fullmatch(sideG["finished_utc"]) is not None, f"{sideG}")
check("19G. staged via two exclusive ('x') temp files in the output directory, then two "
      "os.replace calls temp -> final",
      [m for _, m in io_log["tmp_opens"]] == ["x", "x"]
      and [d for _, d in io_log["replaces"]] == [DATA_NAME, SIDE_NAME]
      and all(s_.startswith(f".{d}.") and s_.endswith(".tmp") for s_, d in io_log["replaces"]))
probe = outSG / "SYN-permission-probe.txt"
probe.write_text("SYN")
check("19G. final files keep the permissions a plain Path.write_text would give",
      (outSG / DATA_NAME).stat().st_mode == probe.stat().st_mode
      == (outSG / SIDE_NAME).stat().st_mode, f"{oct(probe.stat().st_mode)}")
probe.unlink()
check("13-19. injection patches restored (Path.open, os.replace)",
      pathlib.Path.open is real_path_open and client_mod.os.replace is real_replace)

# -- 25. per-page total_count observations in the sidecar --------------------------------------
LEGACY_FIELDS = ["endpoint", "params", "urls", "started_utc", "finished_utc", "http_statuses",
                 "n_records", "total_count_reported", "chembl_release", "client_version"]
check("25.I sidecar (max_records=3 run) has total_count_observations as its last key, one entry "
      "per page requested, with page, url, presence and raw value",
      list(side3_json)[-1:] == ["total_count_observations"]
      and side3_json.get("total_count_observations") == [
          {"page": 1, "url": PROV_URL1, "total_count_present": True, "total_count": 5},
          {"page": 2, "url": PAGE2_URL, "total_count_present": True, "total_count": 5}],
      f"{side3_json.get('total_count_observations')}")
check("25.J the existing sidecar keys keep their order and values; the new key is purely additive",
      list(side3_json)[:len(LEGACY_FIELDS)] == LEGACY_FIELDS
      and list(side3_json) == LEGACY_FIELDS + ["total_count_observations"]
      and side3_json["total_count_reported"] == 5 and side3_json["n_records"] == 3
      and side3_json["http_statuses"] == [200, 200] and side3_json["client_version"] == "0.1",
      f"{list(side3_json)}")
check("25.J max_records=0 sidecar: total_count_observations is an empty list",
      side0_json.get("total_count_observations") == []
      and json.loads(json.dumps(prov0b.to_dict())).get("total_count_observations") == [])

PAGE4_URL = f"{BASE}/{EP}.json?SYN_param=SYN-value-1&limit=2&offset=6"
PAGE5_URL = f"{BASE}/{EP}.json?SYN_param=SYN-value-1&limit=2&offset=8"
MULTI = {FIRST_URL: {"page_meta": {"total_count": 5, "next": PAGE2_URL}, EP: [R[0]]},
         PAGE2_URL: {"page_meta": {"next": PAGE3_URL}, EP: [R[1]]},
         PAGE3_URL: {"page_meta": {"total_count": None, "next": PAGE4_URL}, EP: [R[2]]},
         PAGE4_URL: {"page_meta": {"total_count": True, "next": PAGE5_URL}, EP: [R[3]]},
         PAGE5_URL: {"page_meta": {"total_count": "5.0", "next": None}, EP: [R[4]]}}
outK = TMP / "SYN-out-multi-observations"
with offline(pages=MULTI, statuses={PAGE2_URL: 203}):
    pathK, provK = ChemblClient(base_url=BASE).fetch_to_raw(EP, PARAMS, outK, "SYN-label",
                                                            page_size=2)
_, sideK = files_of(outK, "SYN-label")
sideK_text = sideK[0].read_text(encoding="utf-8")
sideK_json = json.loads(sideK_text)
want_K = [{"page": 1, "url": PROV_URL1, "total_count_present": True, "total_count": 5},
          {"page": 2, "url": PAGE2_URL, "total_count_present": False, "total_count": None},
          {"page": 3, "url": PAGE3_URL, "total_count_present": True, "total_count": None},
          {"page": 4, "url": PAGE4_URL, "total_count_present": True, "total_count": True},
          {"page": 5, "url": PAGE5_URL, "total_count_present": True, "total_count": "5.0"}]
got_K = sideK_json.get("total_count_observations")
check("25.K five-page sidecar: one observation per page, in page order, absent vs null kept apart",
      got_K == want_K, f"{got_K}")
check("25.K raw JSON types survive serialization (true stays bool, \"5.0\" stays a string, "
      "null stays null)",
      got_K is not None and len(got_K) == 5
      and type(got_K[3]["total_count"]) is bool and type(got_K[4]["total_count"]) is str
      and type(got_K[0]["total_count"]) is int and got_K[2]["total_count"] is None
      and '"total_count": true' in sideK_text and '"total_count": "5.0"' in sideK_text,
      f"{got_K}")
check("25.K observation urls equal the sidecar urls list, statuses unchanged, legacy total is the "
      "first page's (5)",
      got_K is not None and [o["url"] for o in got_K] == sideK_json["urls"]
      and sideK_json["http_statuses"] == [200, 203, 200, 200, 200]
      and sideK_json["total_count_reported"] == 5 and sideK_json["n_records"] == 5)
check("25.K sidecar text is still exactly json.dumps(prov.to_dict(), indent=2); data file unchanged",
      sideK_text == json.dumps(provK.to_dict(), indent=2)
      and pathK.read_text(encoding="utf-8") == json.dumps(R, indent=1))

# -- 26. nested search endpoint ---------------------------------------------------------------------
S_FIRST = f"{BASE}/target/search.json"
S_PAGE2 = f"{BASE}/target/search.json?limit=2&offset=2&q=SYN-query"  # absolute next (relative: see iteration 13)
S_PAGES = {S_FIRST: {"page_meta": {"limit": 2, "offset": 0, "total_count": 3,
                                   "next": S_PAGE2},
                     "targets": [R[0], R[1]]},
           S_PAGE2: {"page_meta": {"limit": 2, "offset": 2, "total_count": 3, "next": None},
                     "targets": [R[2]]}}
outS = TMP / "SYN-out-search"
with offline(pages=S_PAGES):
    pathS, provS = ChemblClient(base_url=BASE).fetch_to_raw(
        "target/search", {"q": "SYN-query"}, outS, "target_search_SYN-query", page_size=2)
_, sideS = files_of(outS, "target_search_SYN-query")
sideS_json = json.loads(sideS[0].read_text(encoding="utf-8")) if sideS else {}
check("26. fetch_to_raw('target/search'): requests /target/search.json with q, then the "
      "next link; writes the three records in order",
      log["get"] == [(S_FIRST, {"q": "SYN-query", "limit": 2, "offset": 0}), (S_PAGE2, None)]
      and json.loads(pathS.read_text(encoding="utf-8")) == R[:3], f"{log['get']}")
check("26. sidecar records endpoint 'target/search', params {'q': ...}, both search URLs, total 3",
      sideS_json.get("endpoint") == "target/search" and sideS_json.get("params") == {"q": "SYN-query"}
      and sideS_json.get("urls") == [f"{S_FIRST}?q=SYN-query&limit=2&offset=0", S_PAGE2]
      and sideS_json.get("n_records") == 3 and sideS_json.get("total_count_reported") == 3
      and sideS_json == provS.to_dict(), f"{sideS_json.get('urls')}")
check("26. the slash in the endpoint name does not leak into file names: one data file and one "
      "sidecar directly in the output directory",
      sorted(p.name for p in outS.iterdir()) == sorted([pathS.name, sideS[0].name])
      and pathS.parent == outS and re.fullmatch(rf"target_search_SYN-query__{STAMP_RE}\.json", pathS.name)
      is not None)

all_text = "".join(p.read_text(encoding="utf-8") for p in TMP.rglob("*.json")
                   if p.is_file() and not p.is_symlink())  # skip collision fixtures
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
if skipped:
    print(f"\n{len(skipped)} symlink-specific case(s) SKIPPED: {SYMLINK_WHY}")
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if n_pass == len(results) else 1)
