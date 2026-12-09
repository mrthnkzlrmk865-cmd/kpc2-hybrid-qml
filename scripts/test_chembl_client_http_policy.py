"""
Offline contract test for ChemblClient's HTTP request policy (_get) and the max_retries
constructor check.

requests.Session.get is replaced by a scripted fake that hands out synthetic responses
or raises synthetic requests exceptions in a fixed order and records every call;
time.sleep is replaced by a recorder; socket.socket.connect is a guard that records and
fails on any use. URLs are https://SYN-host.invalid/... placeholders and payloads are
synthetic dicts. Every patch is a context manager, removed after each case.

Contract checked (from the module docstring and _get):
- policy statuses (401, 403, 407, 451) raise ChemblPolicyError at once: one request,
  no retry, no sleep;
- transient statuses and requests exceptions are retried with backoff 2**attempt
  seconds (1.0, 2.0, ...) between attempts, never after the last one; max_retries is
  the TOTAL number of attempts; exhaustion raises ChemblUnavailableError; when
  request exceptions exhaust the attempts, the final exception is its __cause__;
- a success returns (response.json(), status) after one json() call;
- other HTTP errors propagate from raise_for_status() without retry;
- max_retries must be an integer >= 1 (bool and float rejected), checked before any
  requests.Session is created.

WHAT THIS DOES NOT ESTABLISH: anything about the live ChEMBL API, its status codes,
availability or rate limits; real proxy/TLS behaviour; nothing about T7h (SPEC_ONLY /
NOT CONFIRMED), D-005, Phase 2 or Phase 6.

Run:  python3 -I -B scripts/test_chembl_client_http_policy.py   (needs `requests`, a
declared project dependency; makes no network call)
"""
import contextlib
import pathlib
import socket
import sys
from unittest import mock

import requests

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.chembl import client as client_mod  # noqa: E402
from src.chembl.client import (  # noqa: E402
    POLICY_STATUSES, TRANSIENT_STATUSES, ChemblClient, ChemblPolicyError, ChemblUnavailableError,
)

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""))


URL = "https://SYN-host.invalid/api/data/SYN_endpoint.json"
PARAMS = {"SYN_param": "SYN-value-1", "limit": 2}
TIMEOUT = 17


class FakeResponse:
    """Minimal stand-in for requests.Response. Its .url differs from the request URL, so
    messages that must quote the response URL are distinguishable."""

    def __init__(self, status, payload=None):
        self.status_code = status
        self.url = f"{URL}?SYN-resolved-{status}"
        self._payload = payload
        self.json_calls = 0

    def json(self):
        self.json_calls += 1
        return self._payload

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"{self.status_code} SYN error for url: {self.url}", response=self)


state = {}


def reset():
    state.update(script=[], calls=[], sleeps=[], net=[], sessions=0)


@contextlib.contextmanager
def offline(script):
    """Session.get serves `script` items in order (FakeResponse -> returned, exception ->
    raised). time.sleep records; socket.connect is guarded."""
    reset()
    state["script"] = list(script)

    def fake_get(self, url, params=None, timeout=None, **kw):
        state["calls"].append((url, None if params is None else dict(params), timeout, kw))
        if not state["script"]:
            raise AssertionError("more requests than scripted")
        item = state["script"].pop(0)
        if isinstance(item, BaseException):
            raise item
        return item

    def guard_connect(self, *a, **k):
        state["net"].append(a[:1])
        raise AssertionError("real network access attempted")

    with contextlib.ExitStack() as st:
        st.enter_context(mock.patch.object(requests.Session, "get", fake_get))
        st.enter_context(mock.patch.object(socket.socket, "connect", guard_connect))
        st.enter_context(mock.patch.object(client_mod.time, "sleep",
                                           lambda s: state["sleeps"].append(s)))
        yield


def call_get(max_retries, script):
    err, out = None, None
    with offline(script):
        c = ChemblClient(base_url="https://SYN-host.invalid/api/data", timeout=TIMEOUT,
                         max_retries=max_retries)
        try:
            out = c._get(URL, PARAMS)
        except Exception as e:  # noqa: BLE001
            err = e
    return out, err


def same_request_every_time():
    return all(c == (URL, PARAMS, TIMEOUT, {}) for c in state["calls"])


# -- A. configuration validation --------------------------------------------------------
real_session = requests.Session
for bad in (0, -1, -5, True, False, 1.0, 2.5, "3", None):
    created = []

    def counting_session(*a, **k):
        created.append(True)
        return real_session(*a, **k)

    err = None
    with mock.patch.object(client_mod.requests, "Session", counting_session):
        try:
            ChemblClient(max_retries=bad)
        except Exception as e:  # noqa: BLE001
            err = e
    check(f"A. max_retries={bad!r} rejected with ValueError before any Session is created",
          type(err) is ValueError and "max_retries" in str(err) and created == [],
          f"{type(err).__name__}: {err}")
ok_clients = []
with mock.patch.object(client_mod.requests, "Session", lambda: (ok_clients.append(1), real_session())[1]):
    c1 = ChemblClient(max_retries=1)
    c4 = ChemblClient()
check("A. max_retries=1 and the default (4) remain valid; attributes unchanged",
      c1.max_retries == 1 and c4.max_retries == 4 and c4.timeout == 60 and c4.pause == 0.25
      and ok_clients == [1, 1])
c1.session.close()
c4.session.close()

# -- B. success --------------------------------------------------------------------------
payload = {"SYN-key": "SYN-value", "SYN-nested": {"SYN-list": [1, None]}}
resp = FakeResponse(200, payload)
out, err = call_get(4, [resp])
check("B. HTTP 200 returns (the exact JSON object, 200)",
      err is None and out is not None and out[0] is payload and out[1] == 200, f"{out}")
check("B. one request; URL, params and timeout forwarded exactly; json() called once; no sleep",
      state["calls"] == [(URL, PARAMS, TIMEOUT, {})] and resp.json_calls == 1 and state["sleeps"] == [])

# -- C. policy denials -----------------------------------------------------------------------
check("C. POLICY_STATUSES is exactly {401, 403, 407, 451}", POLICY_STATUSES == {401, 403, 407, 451})
for status in sorted(POLICY_STATUSES):
    r = FakeResponse(status)
    out, err = call_get(4, [r, FakeResponse(200, {"SYN": "never reached"})])
    check(f"C. HTTP {status}: ChemblPolicyError naming the status and response URL; one request, "
          f"no retry, no sleep, no json()",
          type(err) is ChemblPolicyError and f"HTTP {status}" in str(err) and r.url in str(err)
          and len(state["calls"]) == 1 and state["sleeps"] == [] and r.json_calls == 0
          and len(state["script"]) == 1, f"{err}")

# -- D. transient statuses, then success ---------------------------------------------------------
final = FakeResponse(200, {"SYN-key": "SYN-final"})
first, second = FakeResponse(429, {"SYN": "429 body"}), FakeResponse(503, {"SYN": "503 body"})
out, err = call_get(3, [first, second, final])
check("D. 429 -> 503 -> 200 with max_retries=3: three attempts, sleeps exactly [1.0, 2.0]",
      err is None and len(state["calls"]) == 3 and state["sleeps"] == [1.0, 2.0], f"{state['sleeps']}")
check("D. same URL, params and timeout on every attempt",
      same_request_every_time())
check("D. only the successful response's JSON is returned (transient bodies never read)",
      out == ({"SYN-key": "SYN-final"}, 200) and out[0] is final._payload
      and first.json_calls == 0 and second.json_calls == 0 and final.json_calls == 1)
check("D. TRANSIENT_STATUSES is exactly {408, 429, 500, 502, 503, 504}",
      TRANSIENT_STATUSES == {408, 429, 500, 502, 503, 504})
for status in sorted(TRANSIENT_STATUSES):
    out, err = call_get(2, [FakeResponse(status), FakeResponse(200, {"SYN": status})])
    check(f"D. HTTP {status} is retried once with a 1.0 s backoff, then succeeds",
          err is None and out == ({"SYN": status}, 200) and len(state["calls"]) == 2
          and state["sleeps"] == [1.0])

# -- E. exhausted transient statuses -------------------------------------------------------------
last = FakeResponse(504)
out, err = call_get(3, [FakeResponse(503), FakeResponse(503), last])
check("E. 503, 503, 504 with max_retries=3: exactly 3 attempts, sleeps [1.0, 2.0], none after the last",
      len(state["calls"]) == 3 and state["sleeps"] == [1.0, 2.0] and state["script"] == [])
check("E. ChemblUnavailableError naming the final status (504) and its response URL",
      type(err) is ChemblUnavailableError and "HTTP 504" in str(err) and last.url in str(err)
      and "503" not in str(err), f"{err}")
out, err = call_get(4, [FakeResponse(503) for _ in range(4)])
check("E. max_retries=4: exactly 4 attempts, sleeps [1.0, 2.0, 4.0]",
      type(err) is ChemblUnavailableError and len(state["calls"]) == 4
      and state["sleeps"] == [1.0, 2.0, 4.0])
out, err = call_get(1, [FakeResponse(503)])
check("E. max_retries=1: a single attempt, no sleep, ChemblUnavailableError",
      type(err) is ChemblUnavailableError and len(state["calls"]) == 1 and state["sleeps"] == [])

# -- F. request exceptions, then success -----------------------------------------------------------
out, err = call_get(3, [requests.Timeout("SYN-timeout-1"), requests.ConnectionError("SYN-conn-2"),
                        FakeResponse(200, {"SYN-key": "SYN-after-errors"})])
check("F. Timeout -> ConnectionError -> 200: three attempts, sleeps [1.0, 2.0], success returned",
      err is None and out == ({"SYN-key": "SYN-after-errors"}, 200) and len(state["calls"]) == 3
      and state["sleeps"] == [1.0, 2.0] and same_request_every_time(), f"{state['sleeps']}")

# -- G. exhausted request exceptions ---------------------------------------------------------------
final_exc = requests.ConnectionError("SYN-final-connection-error")
out, err = call_get(3, [requests.Timeout("SYN-t1"), requests.ConnectionError("SYN-c2"), final_exc])
check("G. three exceptions with max_retries=3: exactly 3 attempts, sleeps [1.0, 2.0] (between only)",
      len(state["calls"]) == 3 and state["sleeps"] == [1.0, 2.0] and state["script"] == [])
check("G. ChemblUnavailableError naming the request URL, the attempt count and the final exception",
      type(err) is ChemblUnavailableError and URL in str(err) and "after 3 attempts" in str(err)
      and "SYN-final-connection-error" in str(err) and "SYN-t1" not in str(err), f"{err}")
check("G. __cause__ is the exact final exception object (explicit chaining, context suppressed)",
      err is not None and err.__cause__ is final_exc and err.__suppress_context__ is True,
      f"{err.__cause__!r}" if err is not None else "no error")
same_exc = [requests.Timeout(f"SYN-same-{i}") for i in range(4)]
out, err = call_get(4, list(same_exc))
check("G. four Timeouts with max_retries=4: 4 attempts, sleeps [1.0, 2.0, 4.0], cause is the 4th object",
      type(err) is ChemblUnavailableError and len(state["calls"]) == 4
      and state["sleeps"] == [1.0, 2.0, 4.0] and err.__cause__ is same_exc[3]
      and all(err.__cause__ is not e for e in same_exc[:3]), f"{err.__cause__!r}")
mixed_final = requests.ConnectionError("SYN-mixed-final-conn")
mixed_first = requests.Timeout("SYN-mixed-first-timeout")
out, err = call_get(2, [mixed_first, mixed_final])
check("G. Timeout then ConnectionError (max_retries=2): cause is the final ConnectionError, not the Timeout",
      type(err) is ChemblUnavailableError and err.__cause__ is mixed_final
      and err.__cause__ is not mixed_first and type(err.__cause__) is requests.ConnectionError
      and len(state["calls"]) == 2 and state["sleeps"] == [1.0], f"{err.__cause__!r}")
check("G. mixed case message still names URL, attempt count and final exception text only",
      err is not None and URL in str(err) and "after 2 attempts" in str(err)
      and "SYN-mixed-final-conn" in str(err) and "SYN-mixed-first-timeout" not in str(err), f"{err}")
out, err = call_get(1, [requests.ConnectionError("SYN-only")])
check("G. max_retries=1 with one exception: one attempt, no sleep, that exception is the cause",
      type(err) is ChemblUnavailableError and len(state["calls"]) == 1 and state["sleeps"] == []
      and isinstance(err.__cause__, requests.ConnectionError) and str(err.__cause__) == "SYN-only")
out, err = call_get(2, [requests.ConnectionError("SYN-c1"), FakeResponse(503)])
check("G. an exception followed by an exhausted transient status: ChemblUnavailableError for the status",
      type(err) is ChemblUnavailableError and "HTTP 503" in str(err) and state["sleeps"] == [1.0])
check("G. ... and that status error has no request-exception cause or context attached",
      err is not None and err.__cause__ is None and err.__context__ is None,
      f"cause={err.__cause__!r} context={err.__context__!r}" if err is not None else "")
out, err = call_get(3, [FakeResponse(503), FakeResponse(503), FakeResponse(504)])
check("E/G. pure transient-status exhaustion: no __cause__ and no __context__",
      type(err) is ChemblUnavailableError and err.__cause__ is None and err.__context__ is None)

# -- H. non-transient HTTP errors ------------------------------------------------------------------
for status in (404, 400, 410):
    r = FakeResponse(status)
    out, err = call_get(4, [r, FakeResponse(200, {"SYN": "never reached"})])
    check(f"H. HTTP {status}: requests.HTTPError from raise_for_status(), no retry, no sleep, no json()",
          type(err) is requests.HTTPError and str(status) in str(err) and err.response is r
          and len(state["calls"]) == 1 and state["sleeps"] == [] and r.json_calls == 0, f"{err!r}")

# -- I. network isolation and restoration ----------------------------------------------------------
check("I. socket.connect guard never triggered in any case", state["net"] == [])
check("I. all patches restored: real Session, Session.get, socket.connect and time.sleep",
      requests.Session is real_session and client_mod.requests.Session is real_session
      and requests.Session.get.__qualname__ == "Session.get"
      and socket.socket.connect.__qualname__ == "socket.connect"
      and client_mod.time.sleep.__name__ == "sleep" and client_mod.time.sleep.__module__ == "time")

n_pass = sum(results)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if n_pass == len(results) else 1)
