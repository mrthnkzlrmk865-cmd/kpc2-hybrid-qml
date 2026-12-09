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
rules; records are yielded as the same, unmodified objects.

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
                got = list(gen)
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

# -- 10. no network ------------------------------------------------------------------------------
check("10. requests.Session.get and socket.connect were never called", net_hits == [], f"{net_hits}")
check("mocks restored: real _get, Session.get and socket.connect back in place",
      ChemblClient._get is not fake_get and requests.Session.get is not guard_session_get
      and socket.socket.connect is not guard_connect)

n_pass = sum(results)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if n_pass == len(results) else 1)
