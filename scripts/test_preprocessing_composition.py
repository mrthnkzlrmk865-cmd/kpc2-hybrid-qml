"""
Synthetic composition test for the preprocessing functions, chained on ONE
in-memory frame:

    FilterLog + basic_activity_filters(endpoint="IC50")      -> adds value_nM, pIC50
    aggregate_duplicates(value_col="pIC50", key_col="std_smiles",
                         endpoint_col="standard_type", return_accounting=True)
    FilterLog.record_aggregation(...)
    scaffold_split_indices(aggregated["scaffold"], n_folds=3)

IMPORTANT: every record below is an invented test fixture with opaque made-up
labels (SYN-...). They are NOT ChEMBL data, not molecular structures and not
activity values, and must never be used as such. The only domain strings are
the endpoint labels "IC50" / "Ki", the relation symbols and the unit names,
because the functions under test interpret them. `std_smiles` and `scaffold`
are fixture-provided placeholders standing in for upstream columns;
standardize_frame() is neither called nor imitated. Expected values are
computed independently in this file (own unit table, math.log10, statistics).

WHAT THIS ESTABLISHES: on this synthetic frame, the output columns of each
step are accepted by the next one (value_nM / pIC50 from the filters into
aggregate_duplicates, the carried `scaffold` of the aggregate into the
splitter), and row counts, accounting, the aggregation log entry, flagged
groups and fold assignment stay consistent across the whole chain.

WHAT THIS DOES NOT ESTABLISH: nothing about RDKit or standardize_frame();
nothing about loading real raw ChEMBL JSON into the filter schema; no
production integration (this is a test, not a production caller, so T7h
stays SPEC_ONLY / NOT CONFIRMED); nothing about D-005; it does not start
Phase 2 or Phase 6; nothing about biological prediction or quantum advantage.
In this composed path the endpoint filter runs first, so only IC50 rows reach
aggregation: the endpoint grouping dimension is exercised with a single
endpoint value here. Cross-endpoint separation inside aggregate_duplicates is
covered by scripts/test_aggregate_duplicates_endpoint.py.

Run:  python3 -I -B scripts/test_preprocessing_composition.py
"""
import math
import pathlib
import statistics
import sys

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.preprocess.filters import FilterLog, basic_activity_filters  # noqa: E402
from src.preprocess.standardize import aggregate_duplicates, scaffold_split_indices  # noqa: E402

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


# -- synthetic fixture --------------------------------------------------------
# (syn_row, standard_type, standard_relation, standard_value, standard_units,
#  canonical_smiles, std_smiles, scaffold, removed_by)   removed_by=None: kept
FIXTURE = [
    ("SYN-ROW-01", "IC50", "=", 100.0, "nM", "SYN-CANON-A", "SYN-KEY-A", "SYN-SCAF-A", None),
    ("SYN-ROW-02", "Ki", "=", 5.0, "nM", "SYN-CANON-A", "SYN-KEY-A", "SYN-SCAF-A",
     "standard_type matches endpoint"),
    ("SYN-ROW-03", "IC50", "=", 0.1, "uM", "SYN-CANON-A", "SYN-KEY-A", "SYN-SCAF-A", None),
    ("SYN-ROW-04", "IC50", "=", 10.0, "nM", "SYN-CANON-B", "SYN-KEY-B", "SYN-SCAF-A", None),
    ("SYN-ROW-05", "IC50", ">", 10.0, "nM", "SYN-CANON-B", "SYN-KEY-B", "SYN-SCAF-A",
     "exact standard_relation"),
    ("SYN-ROW-06", "IC50", "=", 10.0, "nM", "SYN-CANON-C", "SYN-KEY-C", "SYN-SCAF-B", None),
    ("SYN-ROW-07", "IC50", "=", 1000.0, "nM", "SYN-CANON-C", "SYN-KEY-C", "SYN-SCAF-B", None),
    ("SYN-ROW-08", "IC50", "=", None, "nM", "SYN-CANON-D", "SYN-KEY-D", "SYN-SCAF-C",
     "non-null standard_value"),
    ("SYN-ROW-09", "IC50", "=", 1.0, "uM", "SYN-CANON-D", "SYN-KEY-D", "SYN-SCAF-C", None),
    ("SYN-ROW-10", "IC50", "=", 5.0, "ug.mL-1", "SYN-CANON-E", "SYN-KEY-E", "SYN-SCAF-D",
     "convertible concentration unit"),
    ("SYN-ROW-11", "IC50", "=", 50.0, "nM", "SYN-CANON-E", "SYN-KEY-E", "SYN-SCAF-D", None),
    ("SYN-ROW-12", "IC50", "=", 10.0, "nM", "", "SYN-KEY-F", "SYN-SCAF-E",
     "canonical SMILES present"),
]
COLUMNS = ["syn_row", "standard_type", "standard_relation", "standard_value", "standard_units",
           "canonical_smiles", "std_smiles", "scaffold"]
raw = pd.DataFrame([r[:8] for r in FIXTURE], columns=COLUMNS)

# Independent expectations (own unit table; not the module's _TO_NM).
UNIT_NM = {"nM": 1.0, "uM": 1000.0}
KEPT = [r for r in FIXTURE if r[8] is None]
EXP_NM = {r[0]: r[3] * UNIT_NM[r[4]] for r in KEPT}
EXP_P = {k: 9.0 - math.log10(v) for k, v in EXP_NM.items()}
EXP_GROUPS = {}                                          # std_smiles -> list of syn_row
for r in KEPT:
    EXP_GROUPS.setdefault(r[6], []).append(r[0])
EXP_SCAF = {r[6]: r[7] for r in KEPT}
N_FOLDS = 3

labels = [v for c in ("canonical_smiles", "std_smiles", "scaffold", "syn_row")
          for v in raw[c] if v != ""]
check("fixture uses only synthetic SYN- labels for keys, structures and scaffolds",
      all(isinstance(v, str) and v.startswith("SYN-") for v in labels), f"{len(labels)} labels")

# -- step 1: filters ------------------------------------------------------------
log = FilterLog()
filtered = basic_activity_filters(raw, log, endpoint="IC50")

want_steps = [
    ("standard_type matches endpoint", 1), ("exact standard_relation", 1),
    ("non-null standard_value", 1), ("convertible concentration unit", 1),
    ("data_validity_comment filter SKIPPED", 0), ("confidence filter SKIPPED", 0),
    ("canonical SMILES present", 1), ("finite pIC50", 0),
]
got_steps = [(s.name, s.n_removed) for s in log.steps]
chained = all(a.n_after == b.n_before for a, b in zip(log.steps, log.steps[1:]))
check("filter log: one entry per step, exact removals, counts chain 12 -> 7",
      got_steps == want_steps and chained and log.steps[0].n_before == len(raw) == 12
      and log.steps[-1].n_after == len(filtered) == 7, f"{got_steps}")

check("filter removed exactly the rows designed to fail, each at its own step",
      sorted(set(raw["syn_row"]) - set(filtered["syn_row"]))
      == sorted(r[0] for r in FIXTURE if r[8] is not None)
      and list(filtered["syn_row"]) == [r[0] for r in KEPT],
      f"kept {list(filtered['syn_row'])}")

check("filtered frame keeps its original, non-contiguous index labels (no reset)",
      list(filtered.index) == [i for i, r in enumerate(FIXTURE) if r[8] is None],
      f"{list(filtered.index)}")

nm_ok = all(math.isfinite(v) and v > 0 and math.isclose(v, EXP_NM[k], rel_tol=1e-12)
            for k, v in zip(filtered["syn_row"], filtered["value_nM"]))
p_ok = all(math.isfinite(v) and math.isclose(v, EXP_P[k], rel_tol=0, abs_tol=1e-12)
           for k, v in zip(filtered["syn_row"], filtered["pIC50"]))
check("every retained row has finite value_nM and pIC50 equal to independent values",
      nm_ok and p_ok and "pIC50" in filtered.columns,
      f"value_nM {list(filtered['value_nM'])}, pIC50 {[round(v, 6) for v in filtered['pIC50']]}")

fx = {r[0]: (r[5], r[6], r[7]) for r in FIXTURE}
kept_fields = {k: (c, s, sc) for k, c, s, sc in
               zip(filtered["syn_row"], filtered["canonical_smiles"], filtered["std_smiles"],
                   filtered["scaffold"])}
check("retained rows keep their fixture canonical_smiles, std_smiles and scaffold unchanged",
      kept_fields == {k: fx[k] for k in kept_fields}, f"{len(kept_fields)} rows compared")

# -- step 2: aggregation -------------------------------------------------------
agg, flagged, acc = aggregate_duplicates(filtered, value_col="pIC50", key_col="std_smiles",
                                         endpoint_col="standard_type", return_accounting=True)

pairs = sorted(set(zip(filtered["std_smiles"], filtered["standard_type"])))
check("grouping uses std_smiles and standard_type as two separate dimensions",
      {"std_smiles", "standard_type"} <= set(agg.columns)
      and sorted(zip(agg["std_smiles"], agg["standard_type"])) == pairs
      and list(acc["key"]) == list(filtered["std_smiles"])
      and list(acc["endpoint"]) == list(filtered["standard_type"])
      and set(agg["standard_type"]) == {"IC50"},
      f"groups {pairs}")

got_n = dict(zip(agg["std_smiles"], agg["n_records"]))
want_n = {k: len(v) for k, v in EXP_GROUPS.items()}
check("repeated synthetic keys reduced: 7 rows -> 5 groups with the expected record counts",
      len(agg) == len(EXP_GROUPS) == 5 and got_n == want_n
      and dict(zip(agg["std_smiles"], agg["aggregation"]))
      == {k: ("median" if n > 1 else "single") for k, n in want_n.items()},
      f"n_records {got_n}")

want_med = {k: statistics.median(EXP_P[r] for r in rows) for k, rows in EXP_GROUPS.items()}
got_med = dict(zip(agg["std_smiles"], agg["pIC50"]))
check("aggregated pIC50 equals the independent median per group",
      got_med.keys() == want_med.keys()
      and all(math.isclose(got_med[k], want_med[k], rel_tol=0, abs_tol=1e-12) for k in want_med),
      f"{ {k: round(v, 6) for k, v in got_med.items()} }")

n_used = int((acc["status"] == "used").sum())
n_excl = int((acc["status"] == "excluded").sum())
check("accounting reconciles: one row per filtered row, used + excluded = 7, used = sum(n_records), "
      "raw 12 = 5 filtered out + 7",
      len(acc) == len(filtered) and n_used + n_excl == len(filtered) and n_excl == 0
      and n_used == int(agg["n_records"].sum())
      and list(acc["row_index"]) == list(filtered.index)
      and len(raw) == sum(s.n_removed for s in log.steps) + len(filtered),
      f"used {n_used}, excluded {n_excl}, sum n_records {int(agg['n_records'].sum())}")

rep_ok = all(filtered.iloc[p]["std_smiles"] == k and filtered.iloc[p]["scaffold"] == sc
             and filtered.iloc[p]["syn_row"] == EXP_GROUPS[k][0]
             for k, p, sc in zip(agg["std_smiles"], agg["representative_row_position"],
                                 agg["scaffold"]))
check("representative_row_position points into the filtered frame (by position) and the "
      "carried scaffold equals the fixture scaffold of each key",
      rep_ok and dict(zip(agg["std_smiles"], agg["scaffold"])) == EXP_SCAF,
      f"positions {list(agg['representative_row_position'])}")

# -- step 3: log the aggregation ---------------------------------------------
log.record_aggregation(len(filtered), len(agg), "duplicate aggregation (std_smiles, standard_type)",
                       "median of repeated synthetic measurements; flagged groups kept",
                       detail=f"{len(flagged)} flagged group(s) kept")
s = log.steps[-1]
check("record_aggregation logs before=7, after=5, removed=2 (= records merged into groups)",
      (s.n_before, s.n_after, s.n_removed) == (len(filtered), len(agg), len(filtered) - len(agg))
      == (7, 5, 2) and s.n_removed == int(agg["n_records"].sum()) - len(agg)
      and s.name in log.to_markdown(),
      f"before {s.n_before}, removed {s.n_removed}, after {s.n_after}")

# -- flagged groups are kept, not discarded -------------------------------------
flag_keys = list(flagged["std_smiles"])
check("the high-spread group is flagged (spread 2.0 > 1.0) and still present in the aggregate",
      flag_keys == ["SYN-KEY-C"]
      and math.isclose(float(flagged["pIC50_spread"].iloc[0]), 2.0, abs_tol=1e-12)
      and set(flag_keys) <= set(agg["std_smiles"]),
      f"flagged {flag_keys}")

# -- step 4: scaffold split of the aggregate -----------------------------------------
scaffolds = list(agg["scaffold"])
folds = scaffold_split_indices(scaffolds, n_folds=N_FOLDS)
check(f"splitter returns exactly {N_FOLDS} non-empty folds",
      len(folds) == N_FOLDS and all(len(f) > 0 for f in folds), f"folds {folds}")

flat = [i for f in folds for i in f]
check("every aggregated row is assigned to exactly one fold",
      sorted(flat) == list(range(len(agg))) and len(flat) == len(set(flat)),
      f"{len(flat)} assignments for {len(agg)} rows")

fold_of_scaf = {}
for fi, f in enumerate(folds):
    for i in f:
        fold_of_scaf.setdefault(scaffolds[i], set()).add(fi)
check("no scaffold group is split across folds",
      all(len(v) == 1 for v in fold_of_scaf.values()) and len(fold_of_scaf) == 4,
      f"{ {k: sorted(v) for k, v in fold_of_scaf.items()} }")

pos_of = {k: i for i, k in enumerate(agg["std_smiles"])}
check("flagged groups are carried into the split, not dropped before it",
      bool(flag_keys) and all(k in pos_of and pos_of[k] in flat for k in flag_keys),
      f"flagged positions {[pos_of.get(k) for k in flag_keys]}")

print(f"{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
