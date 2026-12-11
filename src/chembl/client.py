"""
Minimal, provenance-recording client for the ChEMBL REST API.

DESIGN RULES (these encode the project's scientific requirements)
-----------------------------------------------------------------
1. Raw responses are written to disk verbatim, timestamped, and never
   overwritten. Every later processing step must be reproducible from them.
2. Every retrieval records provenance: full URL, UTC timestamp, HTTP status,
   record counts, and the ChEMBL release reported by the API `status` endpoint.
   A dataset without a recorded ChEMBL release is not reproducible, because
   activity records change between releases.
3. No field name is assumed. `probe_schema` dumps the observed keys of a real
   response so filters can be written against fields that actually exist.
4. Policy denials (HTTP 403/407 from an egress proxy) are reported, never
   retried or routed around. Transient conditions (429/503/timeouts) are
   retried with exponential backoff.

The only third-party dependency is `requests`. Proxy and CA settings are taken
from the standard environment variables (HTTPS_PROXY, REQUESTS_CA_BUNDLE),
which `requests` honours automatically.
"""

from __future__ import annotations

import json
import numbers
import os
import pathlib
import secrets
import time
from dataclasses import dataclass, field, asdict
from typing import Any, Iterator

import requests

BASE_URL = "https://www.ebi.ac.uk/chembl/api/data"
USER_AGENT = "kpc2-hybrid-qml/0.1 (high-school research project; contact via repository)"

# HTTP statuses that indicate a policy decision rather than a transient fault.
POLICY_STATUSES = {401, 403, 407, 451}
TRANSIENT_STATUSES = {408, 429, 500, 502, 503, 504}


class ChemblPolicyError(RuntimeError):
    """The request was refused (blocked host, auth, or egress policy)."""


class ChemblUnavailableError(RuntimeError):
    """The API could not be reached after retries."""


@dataclass
class Provenance:
    """Everything needed to reproduce or audit one retrieval."""
    endpoint: str
    params: dict[str, Any]
    urls: list[str] = field(default_factory=list)
    started_utc: str = ""
    finished_utc: str = ""
    http_statuses: list[int] = field(default_factory=list)
    n_records: int = 0
    total_count_reported: int | None = None
    chembl_release: str | None = None
    client_version: str = "0.1"
    # One entry per successfully parsed page, in page order: {"page": 1-based number,
    # "url": that page's prov.urls entry, "total_count_present": whether page_meta had
    # the key, "total_count": its raw value (None if absent)}. total_count_reported
    # keeps its legacy meaning (first non-None value); this keeps every page's value.
    total_count_observations: list[dict[str, Any]] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _utcnow() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


class ChemblClient:
    def __init__(self, base_url: str = BASE_URL, *,
                 timeout: int = 60, max_retries: int = 4,
                 pause: float = 0.25) -> None:
        # max_retries is the total number of request attempts per _get() call
        # (range(max_retries)), so it must be an integer >= 1; 0 would mean no
        # request at all. bool is rejected although it subclasses int.
        if (isinstance(max_retries, bool) or not isinstance(max_retries, numbers.Integral)
                or max_retries < 1):
            raise ValueError(
                f"ChemblClient: max_retries is the total number of request attempts and "
                f"must be an integer >= 1, got {type(max_retries).__name__} {max_retries!r}")
        self.base_url = base_url.rstrip("/")
        self.timeout = timeout
        self.max_retries = max_retries
        self.pause = pause
        self.session = requests.Session()
        self.session.headers.update({
            "User-Agent": USER_AGENT,
            "Accept": "application/json",
        })

    # -- low level --------------------------------------------------------
    def _get(self, url: str, params: dict | None = None) -> tuple[dict, int]:
        last_exc: Exception | None = None
        for attempt in range(self.max_retries):
            try:
                resp = self.session.get(url, params=params, timeout=self.timeout)
            except requests.RequestException as exc:
                last_exc = exc
                if attempt == self.max_retries - 1:
                    break
                time.sleep(2.0 ** attempt)
                continue

            if resp.status_code in POLICY_STATUSES:
                raise ChemblPolicyError(
                    f"HTTP {resp.status_code} for {resp.url}. This is a policy "
                    f"refusal (blocked host or egress policy), not a transient "
                    f"error. Do not retry; allow the host or run the script in "
                    f"an environment with access to www.ebi.ac.uk."
                )
            if resp.status_code in TRANSIENT_STATUSES:
                if attempt == self.max_retries - 1:
                    raise ChemblUnavailableError(
                        f"HTTP {resp.status_code} persisted for {resp.url}"
                    )
                time.sleep(2.0 ** attempt)
                continue
            resp.raise_for_status()
            return resp.json(), resp.status_code

        raise ChemblUnavailableError(
            f"could not reach {url} after {self.max_retries} attempts: {last_exc}"
        ) from last_exc

    # -- metadata ---------------------------------------------------------
    def status(self) -> dict:
        """API status, including the ChEMBL release. Call before any retrieval."""
        data, _ = self._get(f"{self.base_url}/status.json")
        return data

    def chembl_release(self) -> str | None:
        """
        Best-effort extraction of the release identifier.

        The `status` payload's field names have changed across ChEMBL versions,
        so several candidates are tried rather than one being assumed.
        """
        try:
            s = self.status()
        except (ChemblPolicyError, ChemblUnavailableError):
            return None
        for key in ("chembl_db_version", "chembl_release", "db_version", "version"):
            if isinstance(s.get(key), str):
                return s[key]
        rel = s.get("chembl_release")
        if isinstance(rel, dict):
            for key in ("name", "chembl_release"):
                if isinstance(rel.get(key), str):
                    return rel[key]
        return None

    # -- schema discovery -------------------------------------------------
    def probe_schema(self, endpoint: str, params: dict | None = None,
                     n: int = 3) -> dict[str, Any]:
        """
        Fetch a few records and report the keys that are actually present.

        This exists because the project must not filter on an assumed field
        such as `assay_confidence_score`. Run this first, read the output,
        then write filters against observed field names.
        """
        p = dict(params or {})
        p["limit"] = n
        data, _ = self._get(f"{self.base_url}/{endpoint}.json", p)
        if not isinstance(data, dict):
            raise TypeError(
                f"probe_schema({endpoint!r}): expected the response payload to be a "
                f"dict, got {type(data).__name__}")
        key = self._collection_key(endpoint, data)
        records = data.get(key, []) if key else []
        if not isinstance(records, list):
            raise TypeError(
                f"probe_schema({endpoint!r}): collection key {key!r} must hold a list, "
                f"got {type(records).__name__}")
        for i, rec in enumerate(records):
            if not isinstance(rec, dict):
                raise TypeError(
                    f"probe_schema({endpoint!r}): record at index {i} of collection key "
                    f"{key!r} must be a dict, got {type(rec).__name__}")
        observed: dict[str, str] = {}
        for rec in records:
            for k, v in rec.items():
                observed.setdefault(k, type(v).__name__)
        return {
            "endpoint": endpoint,
            "collection_key": key,
            "page_meta": data.get("page_meta"),
            "n_sampled": len(records),
            "fields": dict(sorted(observed.items())),
            "example_record": records[0] if records else None,
        }

    @staticmethod
    def _collection_key(endpoint: str, payload: dict) -> str | None:
        """ChEMBL wraps results in a plural key; find it without hardcoding."""
        if endpoint in payload:
            return endpoint
        for k, v in payload.items():
            if k != "page_meta" and isinstance(v, list):
                return k
        return None

    # -- paginated retrieval ----------------------------------------------
    def iter_records(self, endpoint: str, params: dict,
                     *, page_size: int = 1000,
                     max_records: int | None = None,
                     prov: Provenance | None = None) -> Iterator[dict]:
        """
        Yield records page by page, in page order, exactly as returned.

        `max_records`: None = no limit; 0 = yield nothing and request no page;
        N > 0 = yield at most N records; negative = ValueError (raised when
        iteration starts, before any request). `prov.n_records` is set before
        each record is yielded, so it always equals the number of records
        delivered so far, also when the limit stops iteration mid-page or the
        caller closes the generator early.
        """
        if max_records is not None and max_records < 0:
            raise ValueError(f"iter_records: max_records must be None or >= 0, got {max_records!r}")
        if prov is not None:
            prov.n_records = 0
        if max_records == 0:
            return
        p = dict(params)
        p["limit"] = page_size
        p.setdefault("offset", 0)
        url: str | None = f"{self.base_url}/{endpoint}.json"
        fetched = 0
        page_no = 0

        while url:
            data, status = self._get(url, p if "?" not in url else None)
            page_no += 1
            recorded_url = (url if "?" in url else
                            f"{url}?{'&'.join(f'{k}={v}' for k, v in p.items())}")
            if prov is not None:
                prov.urls.append(recorded_url)
                prov.http_statuses.append(status)
            # Validate the whole page before yielding any of its records.
            where = f"iter_records({endpoint!r})"
            if not isinstance(data, dict):
                raise TypeError(f"{where}: expected each page payload to be a dict, "
                                f"got {type(data).__name__}")
            meta = data.get("page_meta")
            if meta is None:
                meta = {}
            elif not isinstance(meta, dict):
                raise TypeError(f"{where}: page_meta must be a dict or None, "
                                f"got {type(meta).__name__}")
            nxt = meta.get("next")
            if nxt is not None and not isinstance(nxt, str):
                raise TypeError(f"{where}: page_meta.next must be a str or None, "
                                f"got {type(nxt).__name__}")
            key = self._collection_key(endpoint, data)
            records = data.get(key, []) if key else []
            if not isinstance(records, list):
                raise TypeError(f"{where}: collection key {key!r} must hold a list, "
                                f"got {type(records).__name__}")
            for i, rec in enumerate(records):
                if not isinstance(rec, dict):
                    raise TypeError(f"{where}: record at index {i} of collection key {key!r} "
                                    f"must be a dict, got {type(rec).__name__}")

            if prov is not None:
                prov.total_count_observations.append({
                    "page": page_no, "url": recorded_url,
                    "total_count_present": "total_count" in meta,
                    "total_count": meta.get("total_count")})
                if prov.total_count_reported is None:
                    prov.total_count_reported = meta.get("total_count")

            for rec in records:
                fetched += 1
                if prov is not None:
                    prov.n_records = fetched  # counted before delivery
                yield rec
                if max_records is not None and fetched >= max_records:
                    return

            if not nxt or not records:
                url = None
            else:
                url = nxt if nxt.startswith("http") else f"https://www.ebi.ac.uk{nxt}"
                p = {}
            time.sleep(self.pause)

    # -- raw persistence --------------------------------------------------
    def fetch_to_raw(self, endpoint: str, params: dict, out_dir: pathlib.Path,
                     label: str, *, page_size: int = 1000,
                     max_records: int | None = None) -> tuple[pathlib.Path, Provenance]:
        """
        Retrieve all matching records and write them verbatim to
        `out_dir/<label>__<timestamp>.json`, alongside a provenance sidecar.

        Existing files are never overwritten: the timestamp makes each
        retrieval a new, immutable artifact.

        A negative `max_records` raises ValueError before anything else: no
        directory is created, no timestamp or provenance is made, and no
        request (release or records) is sent. None and 0 behave as before.
        """
        if max_records is not None and max_records < 0:
            raise ValueError(f"fetch_to_raw: max_records must be None or >= 0, got {max_records!r}")
        out_dir = pathlib.Path(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        stamp = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())

        prov = Provenance(endpoint=endpoint, params=dict(params),
                          started_utc=_utcnow())
        prov.chembl_release = self.chembl_release()

        records = list(self.iter_records(endpoint, params,
                                         page_size=page_size,
                                         max_records=max_records, prov=prov))
        prov.n_records = len(records)
        prov.finished_utc = _utcnow()

        data_path = out_dir / f"{label}__{stamp}.json"
        prov_path = out_dir / f"{label}__{stamp}.provenance.json"
        _publish_staged([(data_path, json.dumps(records, indent=1)),
                         (prov_path, json.dumps(prov.to_dict(), indent=2))])
        return data_path, prov


def _publish_staged(items: list[tuple[pathlib.Path, str]]) -> None:
    """
    Write each (final_path, text) pair to a uniquely named temporary file in
    the final file's own directory, then, only once every temporary file is
    complete, move each into place with os.replace (same directory, so same
    filesystem).

    No final path may already exist, as a file, directory or symlink
    (dangling ones included): FileExistsError is raised before
    anything is written, and is re-checked just before each publish. If a
    write or publish raises, every temporary file and every final file
    published by this call is removed and the original exception re-raised;
    files that existed beforehand are never touched.

    This is rollback on a caught exception, not crash or power-loss
    atomicity: two final names cannot be published in one filesystem
    operation, and the re-check before os.replace narrows but does not close
    the window in which another process could create the same final name.
    """
    for final, _ in items:
        # lexists, not Path.exists: a dangling symlink is a collision too.
        if os.path.lexists(final):  # defensive; timestamps make this near-impossible
            raise FileExistsError(f"refusing to overwrite {final}")
    temps: list[pathlib.Path] = []
    published: list[pathlib.Path] = []
    try:
        for final, text in items:
            tmp = final.with_name(f".{final.name}.{secrets.token_hex(8)}.tmp")
            temps.append(tmp)
            # "x": never reuse or clobber an existing file; default encoding and
            # permissions, as Path.write_text used before.
            with tmp.open("x") as fh:
                fh.write(text)
        for (final, _), tmp in zip(items, temps):
            if os.path.lexists(final):
                raise FileExistsError(f"refusing to overwrite {final}")
            os.replace(tmp, final)
            published.append(final)
    except BaseException:
        for path in published + temps:
            try:
                path.unlink(missing_ok=True)
            except OSError:
                pass  # best effort; the original exception matters more
        raise
