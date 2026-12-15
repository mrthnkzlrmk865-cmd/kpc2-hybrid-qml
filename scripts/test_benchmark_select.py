"""
Regression tests for scripts/05_benchmark_select.py (the D-049 rule) using
SYNTHETIC inputs. No network, no files required for the core logic.

IMPORTANT: all target ids and counts below are invented fixtures, not ChEMBL
data. The test proves the PRE-REGISTERED selection rule is mechanical:
threshold at 300, highest count wins, ties broken by lowest CHEMBL id, no
qualifier -> escalate, and mixed endpoints / duplicate ids are refused.

Run:  python3 -I -B scripts/test_benchmark_select.py
"""
import importlib.util
import json
import pathlib
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

_spec = importlib.util.spec_from_file_location(
    "benchmark_select", ROOT / "scripts" / "05_benchmark_select.py")
mod = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mod)

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


def cand(tid, n, endpoint="IC50"):
    return {"target_chembl_id": tid, "n_unique_usable_compounds": n,
            "endpoint": endpoint, "chembl_release": "ChEMBL_37",
            "source": f"{tid}.json"}


# -- chembl_sort_key --------------------------------------------------------
check("chembl_sort_key parses the integer", mod.chembl_sort_key("CHEMBL1234") == 1234)
check("chembl_sort_key orders CHEMBL233 < CHEMBL1234",
      mod.chembl_sort_key("CHEMBL233") < mod.chembl_sort_key("CHEMBL1234"))
try:
    mod.chembl_sort_key("NOTACHEMBL")
    check("malformed id rejected", False)
except ValueError:
    check("malformed id rejected", True)

# -- highest count wins -----------------------------------------------------
d = mod.select_benchmark([cand("CHEMBL100", 420), cand("CHEMBL200", 350),
                          cand("CHEMBL300", 290)])
check("selects the highest qualifying count", d["selected_target_chembl_id"] == "CHEMBL100",
      detail=d["selected_target_chembl_id"])
check("counts qualifiers correctly (>=300 => 2)", d["n_qualifiers"] == 2)
check("sub-threshold candidate not selected", d["selected_count"] == 420)
check("ranking is highest-first", [c["target_chembl_id"] for c in d["ranking"]]
      == ["CHEMBL100", "CHEMBL200", "CHEMBL300"])

# -- tie on count -> lowest CHEMBL id --------------------------------------
d2 = mod.select_benchmark([cand("CHEMBL999", 400), cand("CHEMBL55", 400),
                           cand("CHEMBL700", 400)])
check("tie on count broken by lowest CHEMBL id", d2["selected_target_chembl_id"] == "CHEMBL55",
      detail=d2["selected_target_chembl_id"])
check("tie ranking order is by CHEMBL id ascending",
      [c["target_chembl_id"] for c in d2["ranking"]] == ["CHEMBL55", "CHEMBL700", "CHEMBL999"])

# -- boundary: exactly 300 qualifies, 299 does not --------------------------
d3 = mod.select_benchmark([cand("CHEMBL1", 300), cand("CHEMBL2", 299)])
check("exactly 300 qualifies", d3["selected_target_chembl_id"] == "CHEMBL1" and d3["n_qualifiers"] == 1)

# -- no qualifier -> escalate ----------------------------------------------
d4 = mod.select_benchmark([cand("CHEMBL1", 5), cand("CHEMBL2", 15), cand("CHEMBL3", 299)])
check("no qualifier -> not qualified", d4["qualified"] is False)
check("no qualifier -> escalate to owner", d4["escalate_to_owner"] is True)
check("no qualifier -> selected is None", d4["selected_target_chembl_id"] is None)

# -- custom threshold -------------------------------------------------------
d5 = mod.select_benchmark([cand("CHEMBL1", 5), cand("CHEMBL2", 15)], min_compounds=10)
check("custom threshold honored", d5["selected_target_chembl_id"] == "CHEMBL2")

# -- mixed endpoints refused -----------------------------------------------
try:
    mod.select_benchmark([cand("CHEMBL1", 400), cand("CHEMBL2", 400, endpoint="Ki")])
    check("mixed endpoints raise ValueError", False)
except ValueError:
    check("mixed endpoints raise ValueError", True)

# -- duplicate ids refused --------------------------------------------------
try:
    mod.select_benchmark([cand("CHEMBL1", 400), cand("CHEMBL1", 350)])
    check("duplicate target ids raise ValueError", False)
except ValueError:
    check("duplicate target ids raise ValueError", True)

# -- JSON ingestion mirrors the 03_feasibility_d005 schema ------------------
with tempfile.TemporaryDirectory() as _td:
    tmp = pathlib.Path(_td)
    doc = {
        "endpoint": "IC50",
        "n_unique_usable_compounds": 512,
        "chembl_release_activity": "ChEMBL_37",
        "activity_file": "BENCH_IC50__x.json",
        "activity_provenance": {"params": {"target_chembl_id": "CHEMBL333",
                                           "standard_type": "IC50"}},
    }
    p = tmp / "d005_feasibility_benchmark_X.json"
    p.write_text(json.dumps(doc))
    cands = mod.load_candidates([p])
    check("load_candidates extracts target id + count from 03 JSON",
          cands[0]["target_chembl_id"] == "CHEMBL333"
          and cands[0]["n_unique_usable_compounds"] == 512)

    _orig = mod.REPORTS
    try:
        mod.REPORTS = tmp / "reports"
        dec = mod.select_benchmark(cands)
        written = mod.write_reports(dec)
        check("write_reports emits md + json",
              {p.name for p in written} ==
              {"d005_benchmark_selection.json", "d005_benchmark_selection.md"})
        j = json.loads((mod.REPORTS / "d005_benchmark_selection.json").read_text())
        check("written json records the selected target",
              j["selected_target_chembl_id"] == "CHEMBL333")
    finally:
        mod.REPORTS = _orig

# -- missing required field is a hard error --------------------------------
try:
    mod._candidate_from_json({"endpoint": "IC50"}, "bad.json")
    check("missing fields raise ValueError", False)
except ValueError:
    check("missing fields raise ValueError", True)


print(f"\n{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
