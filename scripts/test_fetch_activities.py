"""
Offline test for scripts/02_fetch_activities.py: the target selected by --target is
validated before any ChEMBL client is built or any request is made.

The script module is loaded from its file, and its ROOT, CONFIG, RAW and REPORTS paths
are pointed at a fresh temporary directory per case, so the project's real config/,
data/ and reports/ are never read or written. Configuration files are synthetic
(SYN-* target IDs and labels). ChemblClient is replaced by a fake that counts
constructions, records probe_schema()/fetch_to_raw() calls and returns synthetic
payloads; requests.Session.get and socket.socket.connect are fail-fast guards; and
Path.read_text/write_text/mkdir are spied on so every filesystem path touched can be
checked to lie inside the temporary directory.

WHAT THIS ESTABLISHES: an invalid selected target (targets not a dict, missing key,
entry not a dict, target_chembl_id missing, empty, whitespace-only or not a string)
exits with code 2 and a target-specific stderr message, without constructing a
client, probing, retrieving or writing any report or raw artifact; valid primary and
transfer_eval targets pass their own ID unchanged to the activity schema probe and
the retrieval query; --probe-only probes and writes the schema report but retrieves
nothing. The primary entry is validated the same way whichever target is selected
(it must exist, be a dict and hold a string ID with no surrounding whitespace), and the
selected entry's label (or the target key it defaults to) must be a portable, non-empty
file-name component: no surrounding whitespace, no / or \\, no Windows-invalid or
control characters, not "." or "..". Invalid labels fail before any probe, also with
--probe-only.

WHAT THIS DOES NOT ESTABLISH: anything about real target IDs, the live ChEMBL API or
the real confirmed-targets file; nothing about T7h (SPEC_ONLY / NOT CONFIRMED), D-005,
Phase 2 or Phase 6.

Run:  python3 -I -B scripts/test_fetch_activities.py   (needs `requests`, a declared
project dependency, because the script imports src.chembl.client; makes no network
call)
"""
import contextlib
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

from src.chembl.client import Provenance  # noqa: E402

spec = importlib.util.spec_from_file_location("fetch_activities_under_test",
                                              HERE / "02_fetch_activities.py")
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""))


PRIMARY_ID = "SYN-TARGET-PRIMARY-1"
TRANSFER_ID = "SYN-TARGET-TRANSFER-2"
ASSAY_ID = "SYN-ASSAY-1"
real_client_cls = mod.ChemblClient
real_read, real_write, real_mkdir = (pathlib.Path.read_text, pathlib.Path.write_text,
                                     pathlib.Path.mkdir)
real_session_get, real_connect = requests.Session.get, socket.socket.connect

log = {}
touched = []        # every path read/written/created through pathlib, across all cases


class FakeClient:
    """Stands in for ChemblClient: synthetic payloads, no HTTP."""

    def __init__(self, *a, **k):
        log["constructed"] += 1

    def probe_schema(self, endpoint, params=None, n=3):
        log["probe"].append((endpoint, dict(params or {}), n))
        if endpoint == "activity":
            return {"endpoint": "activity", "collection_key": "activities", "page_meta": {},
                    "n_sampled": 1, "fields": {"assay_chembl_id": "str", "SYN_field": "str"},
                    "example_record": {"assay_chembl_id": ASSAY_ID, "SYN_field": "SYN-v"}}
        return {"endpoint": endpoint, "collection_key": "assays", "page_meta": {},
                "n_sampled": 1, "fields": {"confidence_score": "int"},
                "example_record": {"confidence_score": 9}}

    def fetch_to_raw(self, endpoint, params, out_dir, label, *, page_size=1000,
                     max_records=None):
        log["fetch"].append(dict(endpoint=endpoint, params=dict(params), out_dir=out_dir,
                                 label=label, page_size=page_size, max_records=max_records))
        prov = Provenance(endpoint=endpoint, params=dict(params))
        prov.n_records, prov.total_count_reported = 2, 2
        return pathlib.Path(out_dir) / f"{label}__SYN-STAMP.json", prov   # not written


def guard(name):
    def g(*a, **k):
        log["net"].append(name)
        raise AssertionError(f"network access attempted via {name}")
    return g


def spy(real, kind):
    def wrapper(self, *a, **k):
        touched.append((kind, pathlib.Path(self)))
        return real(self, *a, **k)
    return wrapper


def run(config, argv):
    """Run main() against a fresh temp project root. config: dict/list written as JSON,
    or None for no config file. Returns (exit code or exception, stdout, stderr, root)."""
    log.update(constructed=0, probe=[], fetch=[], net=[])
    root = pathlib.Path(tempfile.mkdtemp(prefix="syn_fetch_activities_", dir=TMP))
    (root / "config").mkdir()
    cfg_path = root / "config" / "targets_confirmed.json"
    if config is not None:
        cfg_path.write_text(json.dumps(config), encoding="utf-8")
    out, err = io.StringIO(), io.StringIO()
    with contextlib.ExitStack() as st:
        st.enter_context(mock.patch.object(mod, "ROOT", root))
        st.enter_context(mock.patch.object(mod, "CONFIG", cfg_path))
        st.enter_context(mock.patch.object(mod, "RAW", root / "data" / "raw"))
        st.enter_context(mock.patch.object(mod, "REPORTS", root / "reports"))
        st.enter_context(mock.patch.object(mod, "ChemblClient", FakeClient))
        st.enter_context(mock.patch.object(requests.Session, "get", guard("Session.get")))
        st.enter_context(mock.patch.object(socket.socket, "connect", guard("socket.connect")))
        st.enter_context(mock.patch.object(pathlib.Path, "read_text", spy(real_read, "read")))
        st.enter_context(mock.patch.object(pathlib.Path, "write_text", spy(real_write, "write")))
        st.enter_context(mock.patch.object(pathlib.Path, "mkdir", spy(real_mkdir, "mkdir")))
        st.enter_context(mock.patch.object(sys, "argv", ["02_fetch_activities.py", *argv]))
        st.enter_context(contextlib.redirect_stdout(out))
        st.enter_context(contextlib.redirect_stderr(err))
        try:
            rc = mod.main()
        except SystemExit as e:
            rc = e.code
        except Exception as e:  # noqa: BLE001 - old code fails with KeyError etc.
            rc = e
    return rc, out.getvalue(), err.getvalue(), root


def artifacts(root):
    """Files under reports/ and data/ of the temp root (the config file is excluded)."""
    return sorted(str(p.relative_to(root)) for sub in ("reports", "data")
                  for p in (root / sub).rglob("*") if p.is_file()) if root.exists() else []


def cfg(targets, **extra):
    return {"chembl_release_verified": "SYN-RELEASE-1", "targets": targets, **extra}


PRIMARY = {"target_chembl_id": PRIMARY_ID, "label": "SYN-primary"}
TRANSFER = {"target_chembl_id": TRANSFER_ID, "label": "SYN-transfer"}

tmp_ctx = tempfile.TemporaryDirectory(prefix="syn_fetch_activities_suite_")
TMP = pathlib.Path(tmp_ctx.name)


def fails_closed(case, rc, err, root, *fragments):
    check(f"{case}: exit code 2", rc == 2, f"{rc!r}")
    check(f"{case}: target-specific stderr message ({', '.join(fragments)})",
          err.startswith("ERROR:") and all(f in err for f in fragments), err.strip()[:200])
    check(f"{case}: no ChemblClient constructed, no probe_schema, no fetch_to_raw",
          log["constructed"] == 0 and log["probe"] == [] and log["fetch"] == [],
          f"{log['constructed']} {log['probe']} {log['fetch']}")
    check(f"{case}: no schema report or raw artifact written (reports/, data/ absent), "
          f"no network call",
          artifacts(root) == [] and not (root / "reports").exists()
          and not (root / "data").exists() and log["net"] == [], f"{artifacts(root)}")


# -- A. valid primary target ----------------------------------------------------------------
rc, out, err, root = run(cfg({"primary": PRIMARY, "transfer_eval": TRANSFER}), [])
check("A. valid primary: exit 0, one client, no stderr", rc == 0 and log["constructed"] == 1
      and err == "", f"{rc!r} {err.strip()[:200]}")
check("A. activity probe with the primary ID and IC50, then the assay probe",
      log["probe"] == [("activity", {"target_chembl_id": PRIMARY_ID, "standard_type": "IC50"}, 3),
                       ("assay", {"assay_chembl_id": ASSAY_ID}, 1)], f"{log['probe']}")
check("A. retrieval with the primary ID, raw/activities, label SYN-primary_IC50, page 1000",
      log["fetch"] == [dict(endpoint="activity",
                            params={"target_chembl_id": PRIMARY_ID, "standard_type": "IC50"},
                            out_dir=root / "data" / "raw" / "activities",
                            label="SYN-primary_IC50", page_size=1000, max_records=None)],
      f"{log['fetch']}")
report = root / "reports" / "activity_schema_IC50.json"
rep = json.loads(real_read(report)) if report.exists() else {}
check("A. schema report written with the synthetic fields and the roadmap field check",
      rep.get("activity", {}).get("fields") == {"assay_chembl_id": "str", "SYN_field": "str"}
      and rep.get("roadmap_field_check", {}).get("confidence_score_on_assay") is True
      and artifacts(root) == ["reports/activity_schema_IC50.json"])
check("A. stdout names the primary target and the retrieval summary",
      f"SYN-primary ({PRIMARY_ID})" in out and "retrieved 2 records" in out)

# -- B. valid transfer_eval target ------------------------------------------------------------
rc, out, err, root = run(cfg({"primary": PRIMARY, "transfer_eval": TRANSFER}),
                         ["--target", "transfer_eval", "--endpoint", "Ki"])
check("B. valid transfer_eval: exit 0, one client, no stderr",
      rc == 0 and log["constructed"] == 1 and err == "", f"{rc!r} {err.strip()[:200]}")
check("B. the transfer_eval ID (not the primary one) reaches the activity probe unchanged",
      log["probe"] and log["probe"][0] == ("activity", {"target_chembl_id": TRANSFER_ID,
                                                        "standard_type": "Ki"}, 3),
      f"{log['probe']}")
check("B. ... and the retrieval query, with its own label",
      len(log["fetch"]) == 1
      and log["fetch"][0]["params"] == {"target_chembl_id": TRANSFER_ID, "standard_type": "Ki"}
      and log["fetch"][0]["label"] == "SYN-transfer_Ki"
      and all(PRIMARY_ID not in json.dumps(c) for c in log["probe"]), f"{log['fetch']}")

# -- C. transfer_eval without an ID -----------------------------------------------------------
rc, out, err, root = run(cfg({"primary": PRIMARY, "transfer_eval": {"label": "SYN-transfer"}}),
                         ["--target", "transfer_eval"])
fails_closed("C. transfer_eval without target_chembl_id", rc, err, root,
             "targets.transfer_eval.target_chembl_id")

# -- D. empty / whitespace-only / non-string IDs on the selected target ---------------------------
for label, bad in (("empty string", ""), ("spaces", "   "), ("tabs/newlines", "\t\n "),
                   ("None", None), ("integer", 12345), ("list", [TRANSFER_ID])):
    rc, out, err, root = run(
        cfg({"primary": PRIMARY, "transfer_eval": {"target_chembl_id": bad, "label": "SYN-t"}}),
        ["--target", "transfer_eval"])
    fails_closed(f"D. transfer_eval ID {label}", rc, err, root,
                 "targets.transfer_eval.target_chembl_id")
rc, out, err, root = run(cfg({"primary": {"target_chembl_id": "   ", "label": "SYN-p"}}), [])
fails_closed("D. primary ID whitespace-only (selected by default)", rc, err, root,
             "targets.primary.target_chembl_id")

# -- E. selected key missing -----------------------------------------------------------------
rc, out, err, root = run(cfg({"primary": PRIMARY}), ["--target", "SYN_missing_key"])
fails_closed("E. --target key absent from targets", rc, err, root, "SYN_missing_key")
check("E. no uncaught KeyError; message lists the available keys",
      not isinstance(rc, KeyError) and "primary" in err, err.strip()[:200])

# -- F. selected entry of the wrong type / targets of the wrong type ------------------------------
for label, bad in (("string", TRANSFER_ID), ("list", [TRANSFER]), ("None", None), ("int", 7)):
    rc, out, err, root = run(cfg({"primary": PRIMARY, "transfer_eval": bad}),
                             ["--target", "transfer_eval"])
    fails_closed(f"F. transfer_eval entry is {label}", rc, err, root, "targets.transfer_eval",
                 "dict")
for label, bad in (("list", [PRIMARY]), ("string", "SYN-targets")):
    rc, out, err, root = run(cfg(bad), [])
    fails_closed(f"F. targets is a {label}", rc, err, root, "targets", "dict")

# -- G. --probe-only ---------------------------------------------------------------------------
rc, out, err, root = run(cfg({"primary": PRIMARY, "transfer_eval": TRANSFER}),
                         ["--target", "transfer_eval", "--probe-only"])
check("G. --probe-only: exit 0, schema probed with the selected ID, no retrieval",
      rc == 0 and log["constructed"] == 1 and log["fetch"] == []
      and log["probe"][0][1]["target_chembl_id"] == TRANSFER_ID, f"{rc!r} {log}")
check("G. --probe-only: schema report written, no raw data directory",
      artifacts(root) == ["reports/activity_schema_IC50.json"]
      and not (root / "data").exists(), f"{artifacts(root)}")

# -- H. primary entry validated whatever target is selected --------------------------------
PRIMARY_BAD_ENTRIES = (("missing", None, "targets.primary"),
                       ("string", "SYN-primary-as-string", "targets.primary"),
                       ("list", [PRIMARY], "targets.primary"),
                       ("int", 7, "targets.primary"),
                       ("None", "EXPLICIT_NONE", "targets.primary"))
for label, bad, frag in PRIMARY_BAD_ENTRIES:
    targets = {"transfer_eval": TRANSFER}
    if bad == "EXPLICIT_NONE":
        targets["primary"] = None
    elif bad is not None:
        targets["primary"] = bad
    for argv in ([], ["--target", "transfer_eval"]):
        rc, out, err, root = run(cfg(targets), argv)
        sel = argv[1] if argv else "primary"
        fails_closed(f"H. primary entry {label} (selected: {sel})", rc, err, root, frag)

PRIMARY_BAD_IDS = (("missing", "MISSING"), ("empty", ""), ("spaces", "   "),
                   ("int", 12345), ("list", [PRIMARY_ID]), ("True", True), ("float", 1.5),
                   ("leading space", " " + PRIMARY_ID), ("trailing space", PRIMARY_ID + " "),
                   ("tab/newline around", "\t" + PRIMARY_ID + "\n"))
for label, bad in PRIMARY_BAD_IDS:
    entry = {"label": "SYN-p"} if bad == "MISSING" else {"target_chembl_id": bad, "label": "SYN-p"}
    for argv in ([], ["--target", "transfer_eval"]):
        rc, out, err, root = run(cfg({"primary": entry, "transfer_eval": TRANSFER}), argv)
        sel = argv[1] if argv else "primary"
        fails_closed(f"H. primary ID {label} (selected: {sel})", rc, err, root,
                     "targets.primary.target_chembl_id")

for label, bad in (("leading space", " " + TRANSFER_ID), ("trailing space", TRANSFER_ID + " ")):
    rc, out, err, root = run(cfg({"primary": PRIMARY,
                                  "transfer_eval": {"target_chembl_id": bad, "label": "SYN-t"}}),
                             ["--target", "transfer_eval"])
    fails_closed(f"H. transfer_eval ID with {label}", rc, err, root,
                 "targets.transfer_eval.target_chembl_id")

# -- I. labels ---------------------------------------------------------------------------------
rc, out, err, root = run(cfg({"primary": PRIMARY,
                              "transfer_eval": {"target_chembl_id": TRANSFER_ID}}),
                         ["--target", "transfer_eval"])
check("I. label absent -> falls back to the target key for display and artifact naming",
      rc == 0 and f"transfer_eval ({TRANSFER_ID})" in out
      and [c["label"] for c in log["fetch"]] == ["transfer_eval_IC50"], f"{rc!r} {log['fetch']}")
rc, out, err, root = run(cfg({"primary": {"target_chembl_id": PRIMARY_ID}}), [])
check("I. primary without a label -> 'primary' used, as before",
      rc == 0 and [c["label"] for c in log["fetch"]] == ["primary_IC50"], f"{rc!r}")

for key, lab, endpoint in (("primary", "KPC-2", "IC50"), ("transfer_eval", "NDM-1", "Ki"),
                           ("transfer_eval", "SYN_label.v2", "Kd")):
    targets = {"primary": dict(PRIMARY), "transfer_eval": dict(TRANSFER)}
    targets[key]["label"] = lab
    rc, out, err, root = run(cfg(targets), ["--target", key, "--endpoint", endpoint])
    tid = PRIMARY_ID if key == "primary" else TRANSFER_ID
    check(f"I. valid label {lab!r} on {key} with {endpoint}: unchanged ID, label used for "
          f"display and as '{lab}_{endpoint}'",
          rc == 0 and f"{lab} ({tid})" in out and log["probe"][0][1]["target_chembl_id"] == tid
          and [c["label"] for c in log["fetch"]] == [f"{lab}_{endpoint}"]
          and log["fetch"][0]["params"]["target_chembl_id"] == tid,
          f"{rc!r} {err.strip()[:150]} {log['fetch']}")
rc, out, err, root = run(cfg({"primary": PRIMARY, "transfer_eval": dict(TRANSFER, label="NDM-1")}),
                         ["--target", "transfer_eval", "--probe-only", "--endpoint", "Ki"])
check("I. valid label with --probe-only: probe with the selected ID, report written, no retrieval",
      rc == 0 and log["fetch"] == [] and log["probe"][0][1] == {"target_chembl_id": TRANSFER_ID,
                                                                "standard_type": "Ki"}
      and artifacts(root) == ["reports/activity_schema_Ki.json"], f"{rc!r} {artifacts(root)}")

BAD_LABELS = (
    ("None", None), ("int", 5), ("float", 1.5), ("bool", True), ("list", ["SYN"]),
    ("dict", {"SYN": 1}),
    ("empty", ""), ("spaces", "   "), ("leading space", " SYN-L"), ("trailing space", "SYN-L "),
    ("POSIX traversal", "../SYN"), ("POSIX nested traversal", "SYN/../../x"),
    ("absolute POSIX", "/SYN"), ("slash inside", "SYN/L"),
    ("Windows traversal", "..\\SYN"), ("backslash inside", "SYN\\L"),
    ("Windows drive path", "C:\\SYN"),
    *((f"Windows-invalid {c!r}", f"SYN{c}L") for c in '<>:"|?*'),
    ("NUL", "SYN\x00L"), ("tab", "SYN\tL"), ("newline", "SYN\nL"), ("unit separator", "SYN\x1fL"),
    ("DEL", "SYN\x7fL"),
    ("dot", "."), ("dot-dot", ".."),
)
for label, bad in BAD_LABELS:
    rc, out, err, root = run(cfg({"primary": PRIMARY,
                                  "transfer_eval": dict(TRANSFER, label=bad)}),
                             ["--target", "transfer_eval"])
    fails_closed(f"I. label {label}", rc, err, root, "targets.transfer_eval.label")
for label, bad in (("None", None), ("traversal", "../SYN"), ("backslash", "SYN\\L"),
                   ("dot-dot", "..")):
    rc, out, err, root = run(cfg({"primary": dict(PRIMARY, label=bad), "transfer_eval": TRANSFER}),
                             ["--probe-only"])
    fails_closed(f"I. primary label {label} with --probe-only (no schema probe)", rc, err, root,
                 "targets.primary.label")
rc, out, err, root = run(cfg({"primary": PRIMARY, "SYN/../bad": {"target_chembl_id": TRANSFER_ID}}),
                         ["--target", "SYN/../bad"])
fails_closed("I. absent label falls back to a target key that is not a safe name", rc, err, root,
             "targets.SYN/../bad.label")

# -- existing guard kept -------------------------------------------------------------------------
rc, out, err, root = run(None, [])
check("missing config file still exits 2 with the existing message, no client",
      rc == 2 and "does not exist" in err and log["constructed"] == 0, f"{rc!r}")

# -- isolation -----------------------------------------------------------------------------------
outside = [(k, str(p)) for k, p in touched if TMP not in p.resolve().parents and p.resolve() != TMP]
check("every pathlib read/write/mkdir stayed inside the temporary directory "
      "(real config/, data/ and reports/ never touched)", outside == [] and touched != [],
      f"{outside[:5]}")
check("no network guard triggered in any case", log["net"] == [])
check("patches restored (ChemblClient, Path methods, Session.get, socket.connect)",
      mod.ChemblClient is real_client_cls and pathlib.Path.read_text is real_read
      and pathlib.Path.write_text is real_write and pathlib.Path.mkdir is real_mkdir
      and requests.Session.get is real_session_get and socket.socket.connect is real_connect)

tmp_ctx.cleanup()
check("temporary directory removed", not TMP.exists())

n_pass = sum(results)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if n_pass == len(results) else 1)
