"""
Regression tests for scripts/03_feasibility_d005.py using SYNTHETIC raw files.

IMPORTANT: every record below is an invented test fixture with made-up
identifiers and made-up (but chemically valid) SMILES. None of it is ChEMBL
data and it must never be used as such. The only purpose is to prove that the
end-to-end feasibility runner:

  * loads raw JSON verbatim and reports the raw count as stage 1,
  * joins assay confidence and APPLIES the confidence filter when the field
    is present (and logs a SKIP when it is not),
  * drops mass-based units at the unit stage with the documented reason,
  * standardizes with RDKit and collapses duplicate structures to unique
    compounds (stereoisomers kept distinct),
  * median-aggregates duplicate measurements and FLAGS (never drops) spreads
    over one log unit,
  * keeps the accounting internally consistent (before/removed/after chain),
  * maps the final unique count to the documented D-005 band.

This test writes its fixtures to a temp directory and never touches
data/raw or reports/.

Run:  python3 -I -B scripts/test_feasibility_d005.py
"""
import importlib.util
import json
import pathlib
import sys
import tempfile

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

ROOT = pathlib.Path(__file__).resolve().parents[1]

# Load the runner as a module (its filename starts with a digit).
_spec = importlib.util.spec_from_file_location(
    "feasibility_d005", ROOT / "scripts" / "03_feasibility_d005.py")
feas = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(feas)

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


# Chemically valid, distinct SMILES for the fixtures.
SM_A = "CCO"                 # ethanol
SM_B = "c1ccccc1"            # benzene
SM_C = "CC(=O)Oc1ccccc1C(=O)O"   # aspirin
SM_D = "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"  # caffeine
# A and A' are the same structure written differently -> one unique compound.
SM_A_ALT = "OCC"


def _activity(aid, mol, smiles, value, units, assay, relation="=",
              dvc=None, doc="SYN-DOC-1", stype="IC50"):
    """One synthetic activity record (ChEMBL-shaped field names)."""
    return {
        "activity_id": aid,
        "molecule_chembl_id": mol,
        "canonical_smiles": smiles,
        "standard_type": stype,
        "standard_relation": relation,
        "standard_value": value,
        "standard_units": units,
        "standard_upper_value": None,
        "data_validity_comment": dvc,
        "assay_chembl_id": assay,
        "document_chembl_id": doc,
        "target_chembl_id": "SYN-TARGET",
    }


def _assay(aid, conf):
    return {"assay_chembl_id": aid, "confidence_score": conf,
            "confidence_description": "SYNTHETIC", "target_chembl_id": "SYN-TARGET"}


def write_fixtures(tmp: pathlib.Path):
    """A deliberately mixed set. Expected to survive to usable compounds:
    A (two nM measurements, same structure via SM_A/SM_A_ALT -> 1 compound,
      median aggregated),
    B (one nM measurement),
    C (one nM measurement).
    Expected to be removed:
    D by mass units, one '>' censored row, one Ki (wrong endpoint),
    one low-confidence assay row, one null-value row.
    => 3 unique usable IC50 compounds.
    """
    acts = [
        _activity("A1", "SYN-MOL-A", SM_A,     10.0, "nM", "SYN-AS-HI"),
        _activity("A2", "SYN-MOL-A2", SM_A_ALT, 1000.0, "nM", "SYN-AS-HI"),  # same struct, 2-log spread
        _activity("B1", "SYN-MOL-B", SM_B,     50.0, "nM", "SYN-AS-HI"),
        _activity("C1", "SYN-MOL-C", SM_C,     25.0, "nM", "SYN-AS-HI"),
        _activity("D1", "SYN-MOL-D", SM_D,     0.5, "ug.mL-1", "SYN-AS-HI"),   # mass unit -> dropped
        _activity("E1", "SYN-MOL-E", SM_B,     5.0, "nM", "SYN-AS-HI", relation=">"),  # censored
        _activity("F1", "SYN-MOL-F", SM_C,     7.0, "nM", "SYN-AS-HI", stype="Ki"),    # wrong endpoint
        _activity("G1", "SYN-MOL-G", SM_D,     9.0, "nM", "SYN-AS-LO"),  # low confidence -> dropped
        _activity("H1", "SYN-MOL-H", SM_B,    None, "nM", "SYN-AS-HI"),  # null value
    ]
    assays = [_assay("SYN-AS-HI", 9), _assay("SYN-AS-LO", 4)]
    apath = tmp / "SYN_IC50.json"
    spath = tmp / "SYN_assays.json"
    apath.write_text(json.dumps(acts, indent=1))
    spath.write_text(json.dumps(assays, indent=1))
    return apath, spath


def stage(log, name):
    for s in log.steps:
        if s.name == name:
            return s
    return None


with tempfile.TemporaryDirectory() as _td:
    tmp = pathlib.Path(_td)
    apath, spath = write_fixtures(tmp)

    # -- with the confidence join (filter applied) --------------------------
    res = feas.run("IC50", apath, spath)
    log = res["_log"]

    check("stage 1 reports the raw count verbatim", res["n_raw_records"] == 9,
          detail=f"n_raw={res['n_raw_records']}")
    s1 = log.steps[0]
    check("stage 1 removes nothing", s1.n_before == 9 and s1.n_removed == 0 and s1.n_after == 9)

    st = stage(log, "convertible concentration unit")
    check("mass unit (ug.mL-1) dropped exactly once at the unit stage",
          st is not None and st.n_removed == 1 and "ug.mL-1" in st.detail,
          detail=(st.detail if st else "stage missing"))

    check("confidence filter APPLIED (not skipped) when field present",
          stage(log, "confidence_score >= 8") is not None
          and stage(log, "confidence filter SKIPPED") is None)
    cst = stage(log, "confidence_score >= 8")
    check("low-confidence row removed by confidence filter",
          cst is not None and cst.n_removed == 1, detail=(f"removed={cst.n_removed}" if cst else ""))

    check("endpoint filter keeps only IC50 (Ki row removed)",
          stage(log, "standard_type matches endpoint").n_after == 8)  # 9 - 1 Ki
    check("censored '>' relation removed",
          stage(log, "exact standard_relation").n_removed == 1)

    check("unique usable IC50 compounds == 3 (A,B,C; A merged across stereo-free dup)",
          res["n_unique_usable_compounds"] == 3,
          detail=f"got {res['n_unique_usable_compounds']}")
    check("exactly one compound was multi-measurement (A)",
          res["n_compounds_multi_measurement"] == 1)
    check("the 2-log-spread compound is flagged, not dropped",
          res["n_compounds_flagged_high_spread"] == 1
          and res["n_unique_usable_compounds"] == 3)

    # accounting chain consistency: each step's n_after equals next removing
    # step's n_before, and removed = before - after everywhere.
    ok_chain = all(s.n_after == s.n_before - s.n_removed for s in log.steps)
    check("every step: n_after == n_before - n_removed", ok_chain)

    check("D-005 band for 3 compounds is '<150'", res["d005_band"] == "<150",
          detail=res["d005_band"])

    agg = res["_agg"]
    check("aggregated frame preserves molecule + assay + document provenance ids",
          {"contributing_molecule_ids", "assay_ids", "document_ids"}.issubset(agg.columns))
    check("median aggregation reported for the duplicate compound",
          (agg["n_records"] > 1).sum() == 1
          and "median" in set(agg["aggregation"]))

    # -- without the confidence join (filter must be a logged SKIP) ---------
    res2 = feas.run("IC50", apath, None)
    log2 = res2["_log"]
    check("confidence filter SKIPPED and logged when no assay file given",
          stage(log2, "confidence filter SKIPPED") is not None
          and stage(log2, "confidence_score >= 8") is None)
    check("without confidence filter the low-confidence row survives -> 4 compounds",
          res2["n_unique_usable_compounds"] == 4,
          detail=f"got {res2['n_unique_usable_compounds']}")

    # -- band boundaries via the documented rule ----------------------------
    check("d005_decision(300) band '>=300'", feas.d005_decision(300).band == ">=300")
    check("d005_decision(150) band '150-299'", feas.d005_decision(150).band == "150-299")
    check("d005_decision(149) band '<150'", feas.d005_decision(149).band == "<150")

    # -- report writing is self-contained -----------------------------------
    rep_dir = tmp / "reports"
    _orig = feas.REPORTS
    try:
        feas.REPORTS = rep_dir
        written = feas.write_reports(res)
        check("write_reports produces md + json + csv",
              {p.suffix for p in written} == {".md", ".json", ".csv"}
              and all(p.exists() for p in written))
        summary = json.loads((rep_dir / "d005_feasibility_IC50.json").read_text())
        check("written json carries the unique count and band",
              summary["n_unique_usable_compounds"] == 3 and summary["d005_band"] == "<150")
        check("written json includes a stages list covering all logged steps",
              len(summary["stages"]) == len(log.steps))
    finally:
        feas.REPORTS = _orig


# -- D-044 mass-unit -> nM upper-bound sensitivity --------------------------
# Two compounds: one already in nM (usable at baseline), one in ug.mL-1
# (dropped at baseline, admitted only under the D-044 conversion). Benzene's
# average MW is ~78.11 g/mol; 0.078 ug/mL -> 0.078 * 1e6 / 78.11 ~= 998.6 nM.
with tempfile.TemporaryDirectory() as _td2:
    tmp2 = pathlib.Path(_td2)
    acts = [
        _activity("N1", "SYN-MOL-N", SM_A, 10.0, "nM", "SYN-AS-HI"),
        _activity("M1", "SYN-MOL-M", SM_B, 0.078, "ug.mL-1", "SYN-AS-HI"),
    ]
    assays = [_assay("SYN-AS-HI", 9)]
    apath2 = tmp2 / "SYN_IC50.json"
    spath2 = tmp2 / "SYN_assays.json"
    apath2.write_text(json.dumps(acts, indent=1))
    spath2.write_text(json.dumps(assays, indent=1))

    base = feas.run("IC50", apath2, spath2)
    check("baseline (no D-044) drops the ug.mL-1 compound -> 1 usable",
          base["n_unique_usable_compounds"] == 1,
          detail=f"got {base['n_unique_usable_compounds']}")

    # the conversion helper itself
    df_raw = feas.load_raw_records(apath2)
    conv, detail, n_conv = feas._mw_convert_mass_units(df_raw)
    check("_mw_convert_mass_units converts exactly the 1 mass-unit row", n_conv == 1,
          detail=detail)
    mrow = conv[conv["mw_converted"]].iloc[0]
    check("converted row: units become 'nM'", mrow["standard_units"] == "nM")
    check("converted row: MW is benzene-like (~78.1 g/mol)",
          77.9 <= float(mrow["mw_g_per_mol"]) <= 78.3,
          detail=f"mw={float(mrow['mw_g_per_mol']):.3f}")
    check("converted row: value ~= 998.6 nM (0.078 ug/mL via MW)",
          990.0 <= float(mrow["standard_value"]) <= 1008.0,
          detail=f"nM={float(mrow['standard_value']):.2f}")
    nrow = conv[~conv["mw_converted"]].iloc[0]
    check("non-mass (nM) row left untouched by the converter",
          nrow["standard_units"] == "nM" and float(nrow["standard_value"]) == 10.0
          and nrow["_mw_orig_units"] == "nM")

    ub = feas.run_mw_sensitivity("IC50", apath2, spath2)
    check("D-044 upper bound admits the converted compound -> 2 usable",
          ub["n_unique_usable_compounds_upper_bound"] == 2,
          detail=f"got {ub['n_unique_usable_compounds_upper_bound']}")
    check("D-044 upper bound reports the conversion count and a band",
          ub["n_mass_unit_rows_converted"] == 1 and ub["d005_band_upper_bound"] == "<150")
    check("upper bound (2) >= baseline (1)",
          ub["n_unique_usable_compounds_upper_bound"] >= base["n_unique_usable_compounds"])

    # report isolation: the sensitivity writer touches ONLY sensitivity files
    rep_dir2 = tmp2 / "reports"
    _orig2 = feas.REPORTS
    try:
        feas.REPORTS = rep_dir2
        feas.write_reports(base)                      # primary files
        before = {p.name: p.read_bytes() for p in rep_dir2.iterdir()}
        written_ub = feas.write_mw_sensitivity_reports(ub)
        check("sensitivity writer emits exactly the two d005_sensitivity_mw_IC50 files",
              {p.name for p in written_ub} ==
              {"d005_sensitivity_mw_IC50.json", "d005_sensitivity_mw_IC50.md"})
        after_primary = {n: b for n, b in
                         {p.name: p.read_bytes() for p in rep_dir2.iterdir()}.items()
                         if n.startswith("d005_feasibility_") or n.startswith("d005_unique_")}
        check("primary feasibility files are byte-identical after the sensitivity write",
              all(after_primary[n] == before[n] for n in after_primary))
    finally:
        feas.REPORTS = _orig2


print(f"\n{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
