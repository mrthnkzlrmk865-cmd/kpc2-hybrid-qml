"""
Offline contract test for ChemblClient.iter_records() early-stop and provenance accounting.

ChemblClient._get() is replaced by a deterministic router over synthetic page payloads,
time.sleep() is replaced by a recorder, and both requests.Session.get and
socket.socket.connect are replaced by guards that record and fail on any use, so no
network access can happen. Records are opaque synthetic dicts (SYN-RECORD-*); they are
not ChEMBL records and carry no biological or chemical content. The endpoint name and
URLs are placeholders.

WHAT THIS ESTABLISHES: max_records=0 yields nothing and requests no page; a negative
max_records raises ValueError before any request; a positive limit yields exactly that
many records whether it falls inside the first page, on a page boundary or on a later
page; unlimited iteration yields every record in page order; prov.n_records equals the
number of records delivered at every point (after one next(), after close(), at the
limit, at normal completion); total_count_reported is taken from the first page; the
request URLs/params, recorded URLs and HTTP statuses follow the existing pagination
rules; records are yielded as the same, unmodified objects. Malformed page shapes raise
TypeError (non-dict payload, non-dict non-None page_meta, non-str non-None next, non-list
exact endpoint collection without fallback, non-dict record with its index), and the whole
page is checked before any of its records is yielded; records from earlier valid pages stay
delivered and counted. Per-page totals (12): prov.total_count_observations keeps one
entry per successfully parsed page ({page, url, total_count_present, total_count}), in
page order, with the raw value and its JSON type, absent kept apart from null, and only
for pages actually requested; total_count_reported keeps its first-non-None meaning.
Nested endpoints (13): "target/search" requests <base>/target/search.json, finds the
"targets" list in a ChEMBL-shaped search payload and follows its relative, URL-encoded next.

WHAT THIS DOES NOT ESTABLISH: anything about the live ChEMBL API, its current schema,
pagination format or availability; _get()'s retry/policy behaviour (it is mocked);
chembl_release(), probe_schema() or fetch_to_raw(); nothing about T7h (SPEC_ONLY / NOT
CONFIRMED), D-005, Phase 2 or Phase 6.

Run:  python3 -I -B scripts/test_chembl_client_iteration.py   (needs `requests`, a
declared project dependency; makes no network call)
"""
import copy
import pathlib
import socket
import sys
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
FIRST_URL = f"{BASE}/{EP}.json"
PAGE2_URL = f"{BASE}/{EP}.json?SYN_param=SYN-value-1&limit=2&offset=2"   # absolute `next`
PAGE3_REL = f"/SYN-path/{EP}.json?SYN_param=SYN-value-1&limit=2&offset=4"  # relative `next`
PAGE3_URL = f"https://www.ebi.ac.uk{PAGE3_REL}"  # the client's existing rule for relative links


def record(i):
    """An opaque synthetic record with nested content, so mutation would be visible."""
    return {"SYN-id": f"SYN-RECORD-{i}", "SYN-field-A": i * 10, "SYN-nested": {"SYN-list": [i, None]}}


R = [record(i) for i in range(1, 6)]   # SYN-RECORD-1 .. SYN-RECORD-5
ORIGINAL = copy.deepcopy(R)
# Three pages of 2, 2, 1 records. The later pages report a different total_count, so
# "taken from the first page" is visible.
PAGES = {
    FIRST_URL: {"page_meta": {"total_count": 5, "next": PAGE2_URL}, EP: [R[0], R[1]]},
    PAGE2_URL: {"page_meta": {"total_count": 999, "next": PAGE3_REL}, EP: [R[2], R[3]]},
    PAGE3_URL: {"page_meta": {"total_count": 998, "next": None}, EP: [R[4]]},
}
STATUS = {FIRST_URL: 200, PAGE2_URL: 203, PAGE3_URL: 200}  # distinct statuses, to see each page's

get_calls, sleeps, net_hits = [], [], []


def fake_get(self, url, params=None):
    get_calls.append((url, None if params is None else dict(params)))
    return PAGES[url], STATUS[url]


def guard_session_get(self, *a, **k):
    net_hits.append(("Session.get", a[:1]))
    raise AssertionError("network access attempted via requests.Session.get")


def guard_connect(self, *a, **k):
    net_hits.append(("socket.connect", a[:1]))
    raise AssertionError("network access attempted via socket.connect")


def run(max_records=None, consume=None, with_prov=True, pages=None):
    """Iterate under the mocks. consume=None: list() everything; consume=k: next() k times,
    then read prov, then close(). Returns (records, prov, prov count before close, error)."""
    get_calls.clear()
    sleeps.clear()
    prov = Provenance(endpoint=EP, params={"SYN_param": "SYN-value-1"}) if with_prov else None
    got, before_close, err = [], None, None
    with mock.patch.object(ChemblClient, "_get", fake_get), \
         mock.patch.object(client_mod.time, "sleep", lambda s: sleeps.append(s)), \
         mock.patch.object(requests.Session, "get", guard_session_get), \
         mock.patch.object(socket.socket, "connect", guard_connect), \
         mock.patch.dict(PAGES, pages or {}):
        c = ChemblClient(base_url=BASE, pause=0.5)
        try:
            gen = c.iter_records(EP, {"SYN_param": "SYN-value-1"}, page_size=2,
                                 max_records=max_records, prov=prov)
            if consume is None:
                for rec in gen:   # element by element, so records delivered before an error stay visible
                    got.append(rec)
            else:
                for _ in range(consume):
                    got.append(next(gen))
                before_close = prov.n_records if prov is not None else None
                gen.close()
        except Exception as e:  # noqa: BLE001
            err = e
    return got, prov, before_close, err


def same_objects(got, idx):
    return len(got) == len(idx) and all(g is R[i] for g, i in zip(got, idx))


# -- 1. max_records=0 ----------------------------------------------------------------------
got, prov, _, err = run(max_records=0)
check("1. max_records=0 -> no records, zero _get() calls, n_records 0, nothing recorded",
      err is None and got == [] and get_calls == [] and prov.n_records == 0
      and prov.urls == [] and prov.http_statuses == [] and prov.total_count_reported is None
      and sleeps == [], f"calls {len(get_calls)}, n_records {prov.n_records}")

# -- 2. negative max_records ----------------------------------------------------------------
for bad in (-1, -5):
    got, prov, _, err = run(max_records=bad)
    check(f"2. max_records={bad} -> ValueError naming the value, before any _get() call",
          type(err) is ValueError and str(bad) in str(err) and "max_records" in str(err)
          and get_calls == [] and got == [] and prov.urls == [], f"{type(err).__name__}: {err}")

# -- 3. limit inside the first page / on the first page boundary ---------------------------
got, prov, _, err = run(max_records=1)
check("3. max_records=1 -> exactly [SYN-RECORD-1], n_records 1, one page requested",
      err is None and same_objects(got, [0]) and prov.n_records == 1 and len(get_calls) == 1
      and prov.urls == [f"{FIRST_URL}?SYN_param=SYN-value-1&limit=2&offset=0"]
      and prov.http_statuses == [200] and sleeps == [], f"n_records {prov.n_records}")
got, prov, _, err = run(max_records=2)
check("3. max_records=2 (= first page size) -> 2 records, n_records 2, second page not requested",
      err is None and same_objects(got, [0, 1]) and prov.n_records == 2 and len(get_calls) == 1)

# -- 4. limit on a later page -----------------------------------------------------------------
got, prov, _, err = run(max_records=3)
check("4. max_records=3 -> records 1..3, n_records 3 (cumulative across pages, not the stale 2)",
      err is None and same_objects(got, [0, 1, 2]) and prov.n_records == 3 and len(get_calls) == 2
      and prov.http_statuses == [200, 203], f"n_records {prov.n_records}")
got, prov, _, err = run(max_records=5)
check("4. max_records=5 (= total, ends on the last page) -> 5 records, n_records 5",
      err is None and same_objects(got, [0, 1, 2, 3, 4]) and prov.n_records == 5
      and len(get_calls) == 3)
got, prov, _, err = run(max_records=10)
check("4. max_records above the total -> all 5 records, n_records 5, pagination ends normally",
      err is None and same_objects(got, [0, 1, 2, 3, 4]) and prov.n_records == 5
      and len(get_calls) == 3)

# -- 5. unlimited multi-page completion -----------------------------------------------------------
got, prov, _, err = run(max_records=None)
check("5. max_records=None -> all records in page order, n_records 5",
      err is None and [g["SYN-id"] for g in got] == [f"SYN-RECORD-{i}" for i in range(1, 6)]
      and same_objects(got, [0, 1, 2, 3, 4]) and prov.n_records == 5)
check("5. requests follow the existing pagination rules (first: params incl. limit/offset; "
      "later: the next URL, params None; relative next -> www.ebi.ac.uk prefix)",
      get_calls == [(FIRST_URL, {"SYN_param": "SYN-value-1", "limit": 2, "offset": 0}),
                    (PAGE2_URL, None), (PAGE3_URL, None)], f"{get_calls}")
check("5. provenance urls and http_statuses recorded per page, in order",
      prov.urls == [f"{FIRST_URL}?SYN_param=SYN-value-1&limit=2&offset=0", PAGE2_URL, PAGE3_URL]
      and prov.http_statuses == [200, 203, 200])
check("5. one pause per completed page, with the client's pause value", sleeps == [0.5, 0.5, 0.5],
      f"{sleeps}")

# -- 6 + 7. partial consumption and close ------------------------------------------------------
got, prov, before, err = run(consume=1)
check("6. after one next(): n_records == 1 before the generator is closed",
      err is None and same_objects(got, [0]) and before == 1, f"before close {before}")
check("7. close() after one record: n_records stays 1, no further page requested",
      prov.n_records == 1 and len(get_calls) == 1)
got, prov, before, err = run(consume=3)
check("6+7. three next() calls across a page boundary, then close(): n_records 3 before and after",
      err is None and same_objects(got, [0, 1, 2]) and before == 3 and prov.n_records == 3
      and len(get_calls) == 2)
got, prov, before, err = run(max_records=3, consume=2)
check("6+7. limit 3 but caller stops after 2: n_records 2 (only delivered records count)",
      err is None and same_objects(got, [0, 1]) and before == 2 and prov.n_records == 2)

# -- 8. total_count from the first page ------------------------------------------------------------
got, prov, _, _ = run(max_records=None)
check("8. total_count_reported is the first page's value (5), not a later page's (999/998)",
      prov.total_count_reported == 5)
got, prov, _, _ = run(max_records=1)
check("8. total_count_reported is set even when the limit stops on the first page",
      prov.total_count_reported == 5)

# -- 9. records unmodified, same objects, same order ---------------------------------------------
got, prov, _, _ = run(max_records=None)
check("9. yielded records are the page objects themselves, unmodified and in order",
      same_objects(got, [0, 1, 2, 3, 4]) and R == ORIGINAL and got == ORIGINAL)

# -- other paths ---------------------------------------------------------------------------------
got, prov, _, err = run(max_records=None, with_prov=False)
check("prov=None still iterates every record (no provenance needed)",
      err is None and same_objects(got, [0, 1, 2, 3, 4]))
got, prov, _, err = run(max_records=2, with_prov=False)
check("prov=None with a limit yields exactly the limit", err is None and same_objects(got, [0, 1]))
empty_page = {PAGE2_URL: {"page_meta": {"total_count": 999, "next": PAGE3_REL}, EP: []}}
got, prov, _, err = run(max_records=None, pages=empty_page)
check("an empty page ends pagination (existing rule); n_records equals records delivered (2)",
      err is None and same_objects(got, [0, 1]) and prov.n_records == 2 and len(get_calls) == 2)
reused = Provenance(endpoint=EP, params={}, n_records=7)
with mock.patch.object(ChemblClient, "_get", fake_get), \
     mock.patch.object(client_mod.time, "sleep", lambda s: None), \
     mock.patch.object(requests.Session, "get", guard_session_get), \
     mock.patch.object(socket.socket, "connect", guard_connect):
    got = list(ChemblClient(base_url=BASE).iter_records(EP, {}, page_size=2, max_records=0,
                                                        prov=reused))
check("a Provenance passed in with a stale count reports this iteration's count (0 for limit 0)",
      got == [] and reused.n_records == 0)

# -- 11. malformed page shapes -------------------------------------------------------------------
PROV_URL1 = f"{FIRST_URL}?SYN_param=SYN-value-1&limit=2&offset=0"


def type_error_with(err, *fragments):
    return type(err) is TypeError and all(fr in str(err) for fr in fragments)


def nothing_from_bad_first_page(got, prov):
    """First page malformed: its URL/status recorded, no record delivered, no pause."""
    return (got == [] and prov.n_records == 0 and prov.urls == [PROV_URL1]
            and prov.http_statuses == [200] and len(get_calls) == 1 and sleeps == [])


# (1) non-dict top-level payloads
for bad in (None, [R[0], R[1]], "SYN-string-payload-SYN_endpoint", 7, (R[0],)):
    got, prov, _, err = run(pages={FIRST_URL: bad})
    check(f"11.1 top-level {type(bad).__name__} payload -> TypeError naming iter_records, endpoint, "
          f"dict and {type(bad).__name__}; nothing delivered",
          type_error_with(err, "iter_records", repr(EP), "dict", type(bad).__name__)
          and nothing_from_bad_first_page(got, prov), f"{err!r}")

# (2) page_meta absent / None stay valid (treated as {} -> no next page)
for label, page in (("absent", {EP: [R[0], R[1]]}), ("None", {"page_meta": None, EP: [R[0], R[1]]})):
    got, prov, _, err = run(pages={FIRST_URL: page})
    check(f"11.2 page_meta {label} -> valid: 2 records, no next page, total_count_reported None",
          err is None and same_objects(got, [0, 1]) and prov.n_records == 2 and len(get_calls) == 1
          and prov.total_count_reported is None and sleeps == [0.5], f"{err!r}")

# (3) non-dict, non-None page_meta (falsy ones too: no silent replacement by {})
for bad in ("SYN-meta", ["SYN"], 7, "", [], 0):
    got, prov, _, err = run(pages={FIRST_URL: {"page_meta": bad, EP: [R[0], R[1]]}})
    check(f"11.3 page_meta {bad!r} -> TypeError naming endpoint, page_meta, dict and "
          f"{type(bad).__name__}; nothing delivered, total_count not set",
          type_error_with(err, "iter_records", repr(EP), "page_meta", "dict", type(bad).__name__)
          and nothing_from_bad_first_page(got, prov) and prov.total_count_reported is None,
          f"{err!r}")

# (4) missing / None / "" next stay valid termination cases (on the second page)
for label, meta in (("missing", {"total_count": 999}), ("None", {"total_count": 999, "next": None}),
                    ("empty string", {"total_count": 999, "next": ""})):
    got, prov, _, err = run(pages={PAGE2_URL: {"page_meta": meta, EP: [R[2], R[3]]}})
    check(f"11.4 next {label} -> pagination ends after page 2 with 4 records",
          err is None and same_objects(got, [0, 1, 2, 3]) and prov.n_records == 4
          and len(get_calls) == 2 and sleeps == [0.5, 0.5], f"{err!r}")

# (5) non-str, non-None next
for bad in (5, ["SYN"], {"SYN": PAGE2_URL}, True, b"https://SYN-host.invalid/x"):
    got, prov, _, err = run(pages={FIRST_URL: {"page_meta": {"total_count": 5, "next": bad},
                                               EP: [R[0], R[1]]}})
    check(f"11.5 next {type(bad).__name__} -> TypeError naming endpoint, page_meta.next, str and "
          f"{type(bad).__name__}; nothing from that page delivered",
          type_error_with(err, "iter_records", repr(EP), "page_meta.next", "str",
                          type(bad).__name__) and nothing_from_bad_first_page(got, prov), f"{err!r}")

# (6) exact endpoint key with a non-list value: TypeError, no fallback
for bad in (None, {"SYN-id": "SYN-RECORD-X"}, "SYN-str", 3, (R[0], R[1])):
    page = {"SYN_valid_fallback": [R[0], R[1]], "page_meta": {"total_count": 5, "next": None}, EP: bad}
    got, prov, _, err = run(pages={FIRST_URL: page})
    check(f"11.6 exact endpoint key holding {type(bad).__name__} -> TypeError naming endpoint, "
          f"collection key, list and {type(bad).__name__}; fallback list not used",
          type_error_with(err, "iter_records", repr(EP), "collection key", "list",
                          type(bad).__name__) and nothing_from_bad_first_page(got, prov), f"{err!r}")

# (7) non-dict record at index 0 (fallback-selected collection)
for bad in (None, "SYN-str", 9, ["SYN", "nested"]):
    page = {"page_meta": {"total_count": 5, "next": None}, "SYN_fallback": [bad, R[0]]}
    got, prov, _, err = run(pages={FIRST_URL: page})
    check(f"11.7 {type(bad).__name__} record at index 0 of SYN_fallback -> TypeError naming "
          f"endpoint, key, index 0, dict and {type(bad).__name__}",
          type_error_with(err, "iter_records", repr(EP), "'SYN_fallback'", "index 0", "dict",
                          type(bad).__name__) and nothing_from_bad_first_page(got, prov), f"{err!r}")

# (8) + (9) non-dict record at a later index of the same page: index reported, nothing yielded
page = {"page_meta": {"total_count": 5, "next": PAGE2_URL}, EP: [R[0], R[1], R[2], "SYN-bad", R[3]]}
got, prov, _, err = run(pages={FIRST_URL: page})
check("11.8 malformed record at index 3 -> TypeError reporting index 3 and str",
      type_error_with(err, "iter_records", repr(EP), "index 3", "dict", "str")
      and "index 0" not in str(err), f"{err!r}")
check("11.9 ... and none of the three valid earlier records of that page was yielded "
      "(page validated before delivery); n_records 0, page 2 not requested",
      nothing_from_bad_first_page(got, prov), f"got {len(got)}, n_records {prov.n_records}")
got, prov, before, err = run(consume=1, pages={FIRST_URL: page})
check("11.9 same with a single next(): TypeError on the first next(), nothing delivered",
      type_error_with(err, "index 3") and got == [] and prov.n_records == 0, f"{err!r}")

# (10) malformed second page: first-page records stay delivered and counted
for label, bad_page in (("record at index 1", {"page_meta": {"total_count": 999, "next": PAGE3_REL},
                                               EP: [R[2], "SYN-bad"]}),
                        ("non-dict payload", None),
                        ("non-dict page_meta", {"page_meta": "SYN-meta", EP: [R[2], R[3]]})):
    got, prov, _, err = run(pages={PAGE2_URL: bad_page})
    check(f"11.10 malformed second page ({label}) -> TypeError; only page-1 records delivered, "
          f"n_records 2, both pages' URL/status recorded, one pause",
          type(err) is TypeError and same_objects(got, [0, 1]) and prov.n_records == 2
          and prov.urls == [PROV_URL1, PAGE2_URL] and prov.http_statuses == [200, 203]
          and prov.total_count_reported == 5 and len(get_calls) == 2 and sleeps == [0.5], f"{err!r}")

# (11) valid empty page still terminates
got, prov, _, err = run(pages={PAGE2_URL: {"page_meta": {"total_count": 999, "next": PAGE3_REL}, EP: []}})
check("11.11 empty endpoint list on page 2 is valid and ends pagination (2 records, 2 requests)",
      err is None and same_objects(got, [0, 1]) and prov.n_records == 2 and len(get_calls) == 2)

# (12) no collection key -> empty page behaviour
page = {"page_meta": {"total_count": 999, "next": PAGE3_REL}, "SYN_scalar": "x", "SYN_none": None}
got, prov, _, err = run(pages={PAGE2_URL: page})
check("11.12 page without any list collection is an empty page: ends pagination, no error",
      err is None and same_objects(got, [0, 1]) and prov.n_records == 2 and len(get_calls) == 2
      and sleeps == [0.5, 0.5], f"{err!r}")
page = {"SYN_earlier": ["SYN-not-a-dict"], "page_meta": {"total_count": 5, "next": PAGE2_URL}, EP: [R[0], R[1]]}
got, prov, _, err = run(max_records=2, pages={FIRST_URL: page})
check("11.x valid endpoint list wins over an earlier (malformed) list, which is never inspected",
      err is None and same_objects(got, [0, 1]), f"{err!r}")
check("11.x records remain unmodified after all malformed-shape cases", R == ORIGINAL)

# -- 12. per-page total_count observations -------------------------------------------------------
PROV_URLS = [PROV_URL1, PAGE2_URL, PAGE3_URL]


def obs(page, present, value):
    return {"page": page, "url": PROV_URLS[page - 1], "total_count_present": present,
            "total_count": value}


def raw_identical(a, b):
    """Equal and of exactly the same JSON type at every position (1 == True == 1.0 is not enough)."""
    return len(a) == len(b) and all(
        x.keys() == y.keys() and all(type(x[k]) is type(y[k]) and x[k] == y[k] for k in x)
        for x, y in zip(a, b))


check("12. Provenance has total_count_observations as its last field, an empty list by default, "
      "not shared between instances",
      list(Provenance.__dataclass_fields__)[-1] == "total_count_observations"
      and Provenance(endpoint=EP, params={}).total_count_observations == []
      and Provenance(endpoint=EP, params={}).total_count_observations
      is not Provenance(endpoint=EP, params={}).total_count_observations)
got, prov, _, err = run(max_records=None)
TCO = getattr(prov, "total_count_observations", None)
check("12.A every page's total_count is preserved in page order (5, 999, 998)",
      err is None and isinstance(TCO, list) and [o.get("total_count") for o in TCO] == [5, 999, 998],
      f"{TCO}")
check("12.A each observation is exactly {page, url, total_count_present, total_count}",
      TCO is not None and raw_identical(TCO, [obs(1, True, 5), obs(2, True, 999), obs(3, True, 998)]),
      f"{TCO}")
check("12.B total_count_reported keeps its legacy meaning: the first page's value (5)",
      prov.total_count_reported == 5 and same_objects(got, [0, 1, 2, 3, 4]) and prov.n_records == 5)
check("12.E page numbers are 1-based and each observation's url is the prov.urls entry of that page",
      TCO is not None and [o.get("page") for o in TCO] == [1, 2, 3]
      and [o.get("url") for o in TCO] == prov.urls == PROV_URLS, f"{TCO}")

# C. absent vs explicit null
pages = {FIRST_URL: {"page_meta": {"next": PAGE2_URL}, EP: [R[0], R[1]]},
         PAGE2_URL: {"page_meta": {"total_count": None, "next": PAGE3_REL}, EP: [R[2], R[3]]}}
got, prov, _, err = run(pages=pages)
TCO = getattr(prov, "total_count_observations", None)
check("12.C absent total_count -> present False; explicit null -> present True, value None; "
      "later valid page kept",
      err is None and TCO is not None
      and raw_identical(TCO, [obs(1, False, None), obs(2, True, None), obs(3, True, 998)]), f"{TCO}")
check("12.C legacy total_count_reported skips absent/null pages and takes the first non-None (998)",
      prov.total_count_reported == 998, f"{prov.total_count_reported!r}")
got, prov, _, err = run(pages={FIRST_URL: {EP: [R[0], R[1]]}})
TCO = getattr(prov, "total_count_observations", None)
check("12.C page_meta absent entirely -> one observation with present False",
      err is None and TCO is not None and raw_identical(TCO, [obs(1, False, None)]), f"{TCO}")
got, prov, _, err = run(pages={FIRST_URL: {"page_meta": None, EP: [R[0], R[1]]}})
TCO = getattr(prov, "total_count_observations", None)
check("12.C page_meta None -> one observation with present False",
      err is None and TCO is not None and raw_identical(TCO, [obs(1, False, None)]), f"{TCO}")

# D. invalid values preserved raw, with their JSON types
pages = {FIRST_URL: {"page_meta": {"total_count": True, "next": PAGE2_URL}, EP: [R[0], R[1]]},
         PAGE2_URL: {"page_meta": {"total_count": -3, "next": PAGE3_REL}, EP: [R[2], R[3]]},
         PAGE3_URL: {"page_meta": {"total_count": 5.0, "next": None}, EP: [R[4]]}}
got, prov, _, err = run(pages=pages)
TCO = getattr(prov, "total_count_observations", None)
check("12.D bool True, negative int and float totals are stored raw with their types "
      "(True stays bool, 5.0 stays float, -3 stays -3)",
      err is None and TCO is not None
      and raw_identical(TCO, [obs(1, True, True), obs(2, True, -3), obs(3, True, 5.0)]), f"{TCO}")
check("12.D records are still delivered unchanged despite invalid totals",
      same_objects(got, [0, 1, 2, 3, 4]) and prov.n_records == 5)
pages = {FIRST_URL: {"page_meta": {"total_count": "5", "next": PAGE2_URL}, EP: [R[0], R[1]]},
         PAGE2_URL: {"page_meta": {"total_count": False, "next": PAGE3_REL}, EP: [R[2], R[3]]},
         PAGE3_URL: {"page_meta": {"total_count": "SYN-many", "next": None}, EP: [R[4]]}}
got, prov, _, err = run(pages=pages)
TCO = getattr(prov, "total_count_observations", None)
check("12.D string and False totals are stored raw (\"5\" stays str, False stays bool)",
      err is None and TCO is not None
      and raw_identical(TCO, [obs(1, True, "5"), obs(2, True, False), obs(3, True, "SYN-many")]),
      f"{TCO}")
check("12.D legacy total_count_reported is the first non-None raw value, unchanged (\"5\")",
      prov.total_count_reported == "5" and type(prov.total_count_reported) is str)

# F. prov=None
got, prov, _, err = run(max_records=None, with_prov=False)
check("12.F prov=None: iteration unchanged, all records, same requests",
      err is None and prov is None and same_objects(got, [0, 1, 2, 3, 4]) and len(get_calls) == 3)

# G. max_records=0
got, prov, _, err = run(max_records=0)
check("12.G max_records=0 -> no request, no observation",
      err is None and get_calls == [] and getattr(prov, "total_count_observations", None) == [])

# H. only pages actually requested
got, prov, before, err = run(consume=1)
TCO = getattr(prov, "total_count_observations", None)
check("12.H one next() then close(): only page 1 observed",
      err is None and TCO is not None and raw_identical(TCO, [obs(1, True, 5)])
      and len(get_calls) == 1, f"{TCO}")
got, prov, before, err = run(consume=3)
TCO = getattr(prov, "total_count_observations", None)
check("12.H three next() across a page boundary then close(): pages 1 and 2 observed, not 3",
      err is None and TCO is not None and raw_identical(TCO, [obs(1, True, 5), obs(2, True, 999)])
      and len(get_calls) == 2, f"{TCO}")
got, prov, _, err = run(max_records=3)
TCO = getattr(prov, "total_count_observations", None)
check("12.H max_records=3 stops on page 2: pages 1 and 2 observed",
      err is None and TCO is not None and raw_identical(TCO, [obs(1, True, 5), obs(2, True, 999)]),
      f"{TCO}")
got, prov, _, err = run(max_records=1)
TCO = getattr(prov, "total_count_observations", None)
check("12.H max_records=1 stops inside page 1: page 1 observed (it was requested and parsed)",
      err is None and TCO is not None and raw_identical(TCO, [obs(1, True, 5)]), f"{TCO}")
got, prov, _, err = run(pages={PAGE2_URL: {"page_meta": "SYN-meta", EP: [R[2], R[3]]}})
TCO = getattr(prov, "total_count_observations", None)
check("12.H malformed page 2 (TypeError): only the successfully parsed page 1 is observed, "
      "while its URL/status are still recorded as before",
      type(err) is TypeError and TCO is not None and raw_identical(TCO, [obs(1, True, 5)])
      and prov.urls == [PROV_URL1, PAGE2_URL], f"{TCO}")
got, prov, _, err = run(pages={PAGE2_URL: {"page_meta": {"total_count": 999, "next": PAGE3_REL}, EP: []}})
TCO = getattr(prov, "total_count_observations", None)
check("12.H a valid empty page is a parsed page: observed, and pagination still ends there",
      err is None and TCO is not None and raw_identical(TCO, [obs(1, True, 5), obs(2, True, 999)])
      and len(get_calls) == 2, f"{TCO}")

# -- 13. nested search endpoint ("target/search") with a ChEMBL-shaped response ----------------------
SEARCH_EP = "target/search"
S_FIRST = f"{BASE}/target/search.json"
S_NEXT_REL = "/chembl/api/data/target/search.json?limit=2&offset=2&q=SYN+query+term"
S_PAGE2 = f"https://www.ebi.ac.uk{S_NEXT_REL}"
T = [{"target_chembl_id": f"SYN-T{i}", "pref_name": f"SYN target {i}", "score": 1.0,
      "target_type": "SINGLE PROTEIN", "organism": "SYN organism", "tax_id": 999001,
      "target_components": [{"accession": f"SYN-ACC-{i}", "component_id": i}]} for i in range(3)]
S_PAGES = {
    S_FIRST: {"page_meta": {"limit": 2, "next": S_NEXT_REL, "offset": 0, "previous": None,
                            "total_count": 3}, "targets": [T[0], T[1]]},
    S_PAGE2: {"page_meta": {"limit": 2, "next": None, "offset": 2,
                            "previous": "/chembl/api/data/target/search.json?limit=2&offset=0&q=SYN+query+term",
                            "total_count": 3}, "targets": [T[2]]},
}
s_calls = []


def fake_search_get(self, url, params=None):
    s_calls.append((url, None if params is None else dict(params)))
    return S_PAGES[url], 200


sprov = Provenance(endpoint=SEARCH_EP, params={"q": "SYN query term"})
with mock.patch.object(ChemblClient, "_get", fake_search_get), \
     mock.patch.object(client_mod.time, "sleep", lambda s: None), \
     mock.patch.object(requests.Session, "get", guard_session_get), \
     mock.patch.object(socket.socket, "connect", guard_connect):
    sgot = list(ChemblClient(base_url=BASE).iter_records(
        SEARCH_EP, {"q": "SYN query term"}, page_size=2, prov=sprov))
check("13. nested endpoint 'target/search' -> first request to <base>/target/search.json with "
      "q, limit and offset as params",
      s_calls[:1] == [(S_FIRST, {"q": "SYN query term", "limit": 2, "offset": 0})], f"{s_calls}")
check("13. the 'targets' list is found although the endpoint name is not a payload key "
      "(page_meta is skipped); records yielded unchanged, in order",
      len(sgot) == 3 and all(g is t for g, t in zip(sgot, T)), f"{[g.get('target_chembl_id') for g in sgot]}")
check("13. relative page_meta.next (URL-encoded q) is followed on www.ebi.ac.uk without re-sending "
      "params; pagination stops at next=None",
      s_calls[1:] == [(S_PAGE2, None)] and len(s_calls) == 2, f"{s_calls}")
check("13. provenance: both search URLs, statuses, n_records 3, total 3 on both pages",
      sprov.urls == [f"{S_FIRST}?q=SYN query term&limit=2&offset=0", S_PAGE2]
      and sprov.http_statuses == [200, 200] and sprov.n_records == 3
      and sprov.total_count_reported == 3
      and [o["total_count"] for o in sprov.total_count_observations] == [3, 3], f"{sprov.urls}")
with mock.patch.object(ChemblClient, "_get", fake_search_get), \
     mock.patch.object(client_mod.time, "sleep", lambda s: None), \
     mock.patch.object(requests.Session, "get", guard_session_get), \
     mock.patch.object(socket.socket, "connect", guard_connect), \
     mock.patch.dict(S_PAGES, {S_FIRST: {"page_meta": {"limit": 2, "next": None, "offset": 0,
                                                       "total_count": 0}, "targets": []}}):
    s_calls.clear()
    empty = list(ChemblClient(base_url=BASE).iter_records(SEARCH_EP, {"q": "SYN none"}, page_size=2))
check("13. a search with no hits ('targets': []) yields nothing after one request",
      empty == [] and len(s_calls) == 1)

# -- 10. no network ------------------------------------------------------------------------------
check("10. requests.Session.get and socket.connect were never called", net_hits == [], f"{net_hits}")
check("mocks restored: real _get, Session.get and socket.connect back in place",
      ChemblClient._get is not fake_get and requests.Session.get is not guard_session_get
      and socket.socket.connect is not guard_connect)

n_pass = sum(results)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if n_pass == len(results) else 1)
