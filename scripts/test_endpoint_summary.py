"""
Regression tests for scripts/04_endpoint_summary.py using SYNTHETIC CSVs.

IMPORTANT: the rows below are invented fixtures with made-up identifiers and
SMILES; they are not ChEMBL data. The test proves the cross-endpoint summary:
counts each endpoint separately, finds the compound-identity intersection, and
computes the distinct-compound union WITHOUT pooling or double-counting.

Run:  python3 -I -B scripts/test_endpoint_summary.py
"""
import csv
import importlib.util
import json
import pathlib
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

_spec = importlib.util.spec_from_file_location(
    "endpoint_summary", ROOT / "scripts" / "04_endpoint_summary.py")
mod = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mod)

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


def write_csv(path, rows):
    cols = ["std_smiles", "molecule_chembl_id"]
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow(r)


with tempfile.TemporaryDirectory() as _td:
    tmp = pathlib.Path(_td)
    rep = tmp / "reports"
    rep.mkdir()
    # IC50: 3 compounds A,B,C ; Ki: 2 compounds B,D (B shared, D new)
    write_csv(rep / "d005_unique_compounds_IC50.csv", [
        {"std_smiles": "SA", "molecule_chembl_id": "MA"},
        {"std_smiles": "SB", "molecule_chembl_id": "MB"},
        {"std_smiles": "SC", "molecule_chembl_id": "MC"},
    ])
    write_csv(rep / "d005_unique_compounds_Ki.csv", [
        {"std_smiles": "SB", "molecule_chembl_id": "MB"},
        {"std_smiles": "SD", "molecule_chembl_id": "MD"},
    ])
    _orig = mod.REPORTS
    try:
        mod.REPORTS = rep
        s = mod.summarize(["IC50", "Ki"])
        check("per-endpoint counts are independent (IC50=3, Ki=2)",
              s["per_endpoint"]["IC50"]["n_unique_usable_compounds"] == 3
              and s["per_endpoint"]["Ki"]["n_unique_usable_compounds"] == 2)
        check("not pooled flag is False", s["pooled_for_modelling"] is False)
        pw = s["pairwise_overlap"][0]
        check("intersection by molecule id is exactly {MB}",
              pw["intersection_molecule_ids"] == ["MB"]
              and pw["n_intersection_by_molecule_id"] == 1)
        check("intersection by std_smiles is 1 (SB)",
              pw["n_intersection_by_std_smiles"] == 1)
        check("union distinct by molecule id is 4 (MA,MB,MC,MD; MB not double-counted)",
              s["union_distinct_compounds_by_molecule_id"] == 4,
              detail=str(s["union_distinct_compounds_by_molecule_id"]))
        check("union distinct by std_smiles is 4",
              s["union_distinct_compounds_by_std_smiles"] == 4)

        written = mod.write_reports(s)
        check("writes exactly the md + json summary files",
              {p.name for p in written} ==
              {"d005_endpoint_summary.json", "d005_endpoint_summary.md"}
              and all(p.exists() for p in written))
        j = json.loads((rep / "d005_endpoint_summary.json").read_text())
        check("written json round-trips the union figure",
              j["union_distinct_compounds_by_molecule_id"] == 4)

        # missing file is a clean, explicit failure, not a silent zero
        (rep / "d005_unique_compounds_Ki.csv").unlink()
        try:
            mod.summarize(["IC50", "Ki"])
            check("missing endpoint CSV raises SystemExit", False)
        except SystemExit:
            check("missing endpoint CSV raises SystemExit", True)
    finally:
        mod.REPORTS = _orig


print(f"\n{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
