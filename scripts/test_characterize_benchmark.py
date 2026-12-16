#!/usr/bin/env python3
"""Synthetic, offline, deterministic regression test for
scripts/07_characterize_benchmark.py. No network, no real data files: builds
small synthetic frames with known properties and checks each pure metric
function and the mechanical rule application (both branches of every rule).

Run: python -I -B scripts/test_characterize_benchmark.py
"""
from __future__ import annotations
import importlib.util
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import pandas as pd  # noqa: E402

spec = importlib.util.spec_from_file_location(
    "charmod", str(ROOT / "scripts" / "07_characterize_benchmark.py"))
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

results = []
def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" — {detail}" if detail and not ok else ""))


# ----- (a) scaffold_metrics -------------------------------------------------
agg_scaf = pd.DataFrame({"scaffold": ["A", "A", "A", "B", "C"]})
sm = mod.scaffold_metrics(agg_scaf)
check("scaffold n_compounds", sm["n_compounds"] == 5)
check("scaffold n_unique_murcko", sm["n_unique_murcko"] == 3)
check("scaffold largest_family_size", sm["largest_family_size"] == 3)
check("scaffold largest_family_share", abs(sm["largest_family_share"] - 0.6) < 1e-9)
check("scaffold top10_cumulative_share (all fit)", abs(sm["top10_cumulative_share"] - 1.0) < 1e-9)
check("scaffold singleton_fraction", abs(sm["singleton_fraction"] - 0.4) < 1e-9, str(sm))


# ----- (c) label_noise_metrics ----------------------------------------------
# 4 compounds: one single-measurement, three multi (spreads 0.5, 1.5, 2.5).
agg_noise = pd.DataFrame({
    "n_records": [1, 2, 3, 4],
    "pIC50": [6.0, 6.0, 7.0, 6.0],
    "pIC50_min": [6.0, 5.75, 6.25, 4.75],
    "pIC50_max": [6.0, 6.25, 7.75, 7.25],
    "pIC50_spread": [0.0, 0.5, 1.5, 2.5],
})
ln = mod.label_noise_metrics(agg_noise, "pIC50")
check("label n_multi_measurement", ln["n_multi_measurement"] == 3, str(ln))
check("label n_flagged (>1.0 log)", ln["n_flagged"] == 2, str(ln))
check("label flagged_fraction", abs(ln["flagged_fraction"] - 0.5) < 1e-9)
check("label replicate_spread median (0.5,1.5,2.5)", abs(ln["replicate_spread"]["median"] - 1.5) < 1e-9)
check("label flagged_spread median (1.5,2.5)", abs(ln["flagged_spread"]["median"] - 2.0) < 1e-9)
# farthest-replicate gap for flagged: cmpd3 max(7-6.25,7.75-7)=0.75; cmpd4 max(6-4.75,7.25-6)=1.25 -> median 1.0
check("label median->farthest gap (flagged)",
      abs(ln["median_to_farthest_replicate_gap_flagged"]["median"] - 1.0) < 1e-9,
      str(ln["median_to_farthest_replicate_gap_flagged"]))


# ----- (b) assay_metrics ----------------------------------------------------
# compound X in assay a1 (pIC50 5) and a2 (pIC50 7) -> cross diff 2.0; Y single assay a1 (6).
std_ok = pd.DataFrame({
    "std_smiles": ["X", "X", "Y"],
    "assay_chembl_id": ["CHEMBL_a1", "CHEMBL_a2", "CHEMBL_a1"],
    "pIC50": [5.0, 7.0, 6.0],
    "assay_description": ["enzyme inhibition assay", "binding affinity", "cell viability"],
    "bao_format": ["BAO_1", "BAO_2", "BAO_3"],
    "assay_type": ["B", "B", "F"],
    "document_year": [2010, 2012, 2015],
})
agg_assay = pd.DataFrame({"std_smiles": ["X", "Y"], "n_assays": [2, 1]})
am = mod.assay_metrics(std_ok, agg_assay, "pIC50")
check("assay assays_per_compound median (2,1)", abs(am["assays_per_compound"]["median"] - 1.5) < 1e-9)
check("assay compounds_per_assay a1=2 a2=1 median", abs(am["compounds_per_assay"]["median"] - 1.5) < 1e-9, str(am["compounds_per_assay"]))
check("assay cross n_compounds_ge2_assays", am["cross_assay_abs_dpic50"]["n_compounds_ge2_assays"] == 1)
check("assay cross |ΔpIC50| median == 2.0", abs(am["cross_assay_abs_dpic50"]["median"] - 2.0) < 1e-9, str(am["cross_assay_abs_dpic50"]))
check("assay cross frac_gt_1_log == 1.0", abs(am["cross_assay_abs_dpic50"]["frac_gt_1_log"] - 1.0) < 1e-9)
check("assay coarse groups found", am["n_coarse_assay_groups"] >= 1, str(am["coarse_assay_groups"]))


# ----- (d) censoring + cliffs + skew ---------------------------------------
raw = pd.DataFrame({
    "standard_type": ["IC50"] * 10 + ["Ki"] * 3,
    "standard_relation": ["="] * 8 + [">", "<"] + ["="] * 3,
})
cf = mod._censored_fraction_raw(raw)
check("censored only over IC50 (n=10)", cf["n_raw_ic50"] == 10, str(cf))
check("censored_fraction == 0.2", abs(cf["censored_fraction"] - 0.2) < 1e-9, str(cf))

# cliffs: two real, valid structures; gate on |Δ| only (sim_thresh=0) to stay
# independent of exact Tanimoto, then prove sim gating removes the pair.
agg_cliff = pd.DataFrame({"std_smiles": ["CCO", "c1ccccc1"], "pIC50": [5.0, 8.0]})
cl0 = mod._activity_cliffs(agg_cliff, "pIC50", sim_thresh=0.0, dval_thresh=2.0)
check("cliffs: |Δ|≥2 with sim≥0 -> 1 pair", cl0["n_cliff_pairs"] == 1, str(cl0))
check("cliffs: 2 compounds involved", cl0["n_compounds_in_cliffs"] == 2)
cl1 = mod._activity_cliffs(agg_cliff, "pIC50", sim_thresh=1.1, dval_thresh=2.0)
check("cliffs: impossible sim -> 0 pairs", cl1["n_cliff_pairs"] == 0, str(cl1))
cld = mod._activity_cliffs(agg_cliff, "pIC50", sim_thresh=0.0, dval_thresh=4.0)
check("cliffs: |Δ|=3 < 4 -> 0 pairs", cld["n_cliff_pairs"] == 0, str(cld))

check("skewness symmetric ~0", abs(mod._skewness([1, 2, 3, 4, 5])) < 1e-6)
check("skewness right-skewed > 0", mod._skewness([1, 1, 1, 1, 10]) > 0)


# ----- (e) time_metrics -----------------------------------------------------
std_time = pd.DataFrame({
    "std_smiles": ["A", "B", "C", "D"],
    "document_year": [2000, 2020, 2020, 2021],
})
tm = mod.time_metrics(std_time, None)
check("time year_min/max", tm["year_min"] == 2000 and tm["year_max"] == 2021, str(tm))
check("time max_single_year_share (2020:2/4)", abs(tm["max_single_year_compound_share"] - 0.5) < 1e-9, str(tm))
check("time last-5-years fraction (2017-2021: 3/4)", abs(tm["fraction_last_5_years"] - 0.75) < 1e-9, str(tm))


# ----- rule application (both branches) -------------------------------------
def metrics_stub(largest=0.1, top10=0.3, singleton=0.6, cross_med=0.5, flagged_med=1.5,
                 cens=0.05, cliffs=0, skew=0.2, max_year=0.2):
    return {
        "scaffold_diversity": {"largest_family_share": largest, "top10_cumulative_share": top10,
                               "singleton_fraction": singleton},
        "assay_heterogeneity": {"cross_assay_abs_dpic50": {"median": cross_med}},
        "label_noise": {"flagged_spread": {"median": flagged_med}},
        "pic50_distribution": {"censoring": {"censored_fraction": cens},
                               "activity_cliffs": {"n_cliff_pairs": cliffs}, "skewness": skew},
        "time_distribution": {"max_single_year_compound_share": max_year},
    }

d = mod.apply_rules(metrics_stub())
check("R1 random when below thresholds", d["R1_subsampling_mode"] == "random_within_scaffold_split")
check("R1 balanced when largest>0.2", mod.apply_rules(metrics_stub(largest=0.25))["R1_subsampling_mode"] == "scaffold_balanced")
check("R1 balanced when top10>0.5", mod.apply_rules(metrics_stub(top10=0.6))["R1_subsampling_mode"] == "scaffold_balanced")
check("R2 HIGH when singleton>0.5", d["R2_scaffold_diversity_label"] == "HIGH")
check("R2 not-high when singleton<=0.5", mod.apply_rules(metrics_stub(singleton=0.4))["R2_scaffold_diversity_label"] == "MODERATE_OR_LOW")
check("R3 documented when cross<=1.0", d["R3_assay_policy"] == "documented_limitation")
check("R3 stratified when cross>1.0", mod.apply_rules(metrics_stub(cross_med=1.5))["R3_assay_policy"] == "stratified_sensitivity")
check("R4 keep when flagged<=2.0", d["R4_flagged_primary"] == "keep_median")
check("R4 exclude when flagged>2.0", mod.apply_rules(metrics_stub(flagged_med=2.5))["R4_flagged_primary"] == "exclude")
check("R5 negligible when cens<=0.1", d["R5_censoring"] == "negligible")
check("R5 explicit when cens>0.1", mod.apply_rules(metrics_stub(cens=0.15))["R5_censoring"] == "handle_explicitly")
check("R6 none when no cliffs", d["R6_activity_cliff_caveat"] == "none")
check("R6 caveat when cliffs>0", mod.apply_rules(metrics_stub(cliffs=5))["R6_activity_cliff_caveat"] == "record_caveat")
check("R7 symmetric when |skew|<=1", d["R7_skew"] == "approx_symmetric")
check("R7 asymmetry when |skew|>1", mod.apply_rules(metrics_stub(skew=1.5))["R7_skew"] == "record_asymmetry")
check("R8 optional when max_year<=0.3", d["R8_temporal_split"] == "optional")
check("R8 warranted when max_year>0.3", mod.apply_rules(metrics_stub(max_year=0.4))["R8_temporal_split"] == "warranted")


n_pass = sum(results)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
