"""
Synthetic composition test with the real standardize_frame() wrapper in the path:

    json_path
      -> load_raw_records(json_path)                                     -> loaded
      -> basic_activity_filters(loaded, log, endpoint="IC50")            -> filtered
      -> standardize_frame(filtered, smiles_col="canonical_smiles")      -> standardized
             (standardize_smiles and _require_rdkit mocked; see below)
      -> aggregate_duplicates(standardized, value_col="pIC50", key_col="std_smiles",
                              endpoint_col="standard_type", return_accounting=True)
                                                                         -> agg, flagged, acc
      -> log.record_aggregation(len(standardized), len(agg), ...)        (audit entry only)
      -> scaffold_split_indices(agg["scaffold"], n_folds=3)              -> folds

Unlike scripts/test_raw_loader_full_pipeline_composition.py, the raw records here have
NO std_smiles or scaffold field: both are produced by standardize_frame() from a
deterministic stub. Each stage's output is passed to the next as returned; nothing is
renamed, cast, filled or generated in between.

Mocking (for the pipeline calls only, removed afterwards): standardize._require_rdkit is
a no-op; standardize.standardize_smiles is a stub that looks up each canonical_smiles
placeholder in a fixed table and returns a real StandardizationResult; the module's
RDKit names (Chem, Descriptors, MurckoScaffold, rdMolStandardize) are tripwires that
record and fail on any use. No RDKit API, descriptor, scaffold, tautomer or charge
processing is executed.

IMPORTANT: every value is an invented placeholder written to a temporary directory by
this script (SYN-STRUCT-*, SYN-STD-*, SYN-SCAF-*, SYN-ASSAY-*, SYN-DOC-*, SYN-MOL-*).
None is ChEMBL data, a molecular structure or an activity measurement. Expected values
are computed independently in this file.

WHAT THIS ESTABLISHES: on one synthetic file, the outputs of the loader, the filters,
the real standardize_frame() wrapper (with a stubbed standardizer), duplicate
aggregation and the scaffold splitter are each accepted by the next stage as returned;
std_smiles and scaffold come from the standardizer stub (a different stub table gives
different groups and folds); grouping follows the generated std_smiles; a failed
standardization reaches aggregation as a missing molecular key and is excluded with
an accounting row; JSON positions stay traceable; folds are a deterministic,
scaffold-disjoint partition of the aggregates; no stage mutates its input.

WHAT THIS DOES NOT ESTABLISH: anything about RDKit, chemistry or standardization
quality (standardize_smiles itself is never executed); real ChEMBL data; joins;
any production pipeline or caller (this is a test, so T7h stays SPEC_ONLY / NOT
CONFIRMED); nothing about D-005, Phase 2 or Phase 6, biological prediction, model
performance or quantum advantage.

Run:  python3 -I -B scripts/test_standardize_frame_pipeline_composition.py
"""
import contextlib
import json
import math
import pathlib
import statistics
import sys
import tempfile
from unittest import mock

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.preprocess import standardize  # noqa: E402
from src.preprocess.filters import FilterLog, basic_activity_filters  # noqa: E402
from src.preprocess.raw_loader import load_raw_records  # noqa: E402
from src.preprocess.standardize import (  # noqa: E402
    STANDARDIZATION_OUTPUT_COLUMNS, StandardizationResult, aggregate_duplicates,
    scaffold_split_indices, standardize_frame,
)

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""))


N_FOLDS = 3
SPREAD_LIMIT = 1.0  # aggregate_duplicates' default max_spread_log
RDKIT_NAMES = ("Chem", "Descriptors", "MurckoScaffold", "rdMolStandardize")
OUTPUT_COLUMNS = ["std_smiles", "std_smiles_no_stereo", "scaffold", "std_mw", "std_n_fragments",
                  "std_had_charge", "std_tautomer_changed", "std_ok", "std_failure_reason"]


def ok_result(std, scaf, n):
    return StandardizationResult(True, std_smiles=std, std_smiles_no_stereo=f"{std}-NS",
                                 scaffold=scaf, mw=100.0 + n, n_fragments=1,
                                 had_charge=False, tautomer_changed=False)


# canonical_smiles placeholder -> synthetic standardization result. SYN-STRUCT-A1 and
# SYN-STRUCT-A2 are different raw placeholders with the same generated SYN-STD-A, so the
# aggregation group can only come from the generated key. SYN-STD-D shares SYN-SCAF-1
# with SYN-STD-A. SYN-STRUCT-FAIL is a failed standardization.
TABLE = {
    "SYN-STRUCT-A1": ok_result("SYN-STD-A", "SYN-SCAF-1", 1),
    "SYN-STRUCT-A2": ok_result("SYN-STD-A", "SYN-SCAF-1", 2),
    "SYN-STRUCT-B": ok_result("SYN-STD-B", "SYN-SCAF-2", 3),
    "SYN-STRUCT-C": ok_result("SYN-STD-C", "SYN-SCAF-3", 4),
    "SYN-STRUCT-D": ok_result("SYN-STD-D", "SYN-SCAF-1", 5),
    "SYN-STRUCT-E": ok_result("SYN-STD-E", "SYN-SCAF-4", 6),
    "SYN-STRUCT-F": ok_result("SYN-STD-F", "SYN-SCAF-5", 7),
    "SYN-STRUCT-G": ok_result("SYN-STD-G", "SYN-SCAF-6", 8),
    "SYN-STRUCT-FAIL": StandardizationResult(False, failure_reason="SYN-failure"),
}
# A second table for the stub-dependence check: SYN-STRUCT-A2 now gets its own key and
# scaffold, and every scaffold label is renamed.
ALT_TABLE = {k: (ok_result(("SYN-STD-A2-ALT" if k == "SYN-STRUCT-A2" else v.std_smiles),
                           ("SYN-SCAF-ALT-7" if k == "SYN-STRUCT-A2"
                            else v.scaffold.replace("SYN-SCAF-", "SYN-SCAF-ALT-")), 0)
                 if v.ok else v)
             for k, v in TABLE.items()}


def rec(struct, value, unit, assay, doc, mol, endpoint="IC50"):
    return {"molecule_chembl_id": mol, "standard_type": endpoint, "standard_relation": "=",
            "standard_value": value, "standard_units": unit, "canonical_smiles": struct,
            "assay_chembl_id": assay, "document_chembl_id": doc}


# JSON array position = list position.
RECORDS = [
    rec("SYN-STRUCT-A1", 100.0, "nM", "SYN-ASSAY-1", "SYN-DOC-1", "SYN-MOL-1"),           # 0
    rec("SYN-STRUCT-B", 5.0, "nM", "SYN-ASSAY-2", "SYN-DOC-2", "SYN-MOL-2"),              # 1
    rec("SYN-STRUCT-A1", 40.0, "nM", "SYN-ASSAY-KI", "SYN-DOC-KI", "SYN-MOL-KI", "Ki"),   # 2 Ki
    rec("SYN-STRUCT-C", 50.0, "nM", "SYN-ASSAY-3", "SYN-DOC-3", "SYN-MOL-3"),             # 3
    rec("SYN-STRUCT-A2", 120.0, "nM", "SYN-ASSAY-4", "SYN-DOC-1", "SYN-MOL-4"),           # 4
    rec("SYN-STRUCT-FAIL", 30.0, "nM", "SYN-ASSAY-FAIL", "SYN-DOC-FAIL", "SYN-MOL-FAIL"),  # 5
    rec("SYN-STRUCT-D", 300.0, "nM", "SYN-ASSAY-5", "SYN-DOC-4", "SYN-MOL-5"),            # 6
    rec("SYN-STRUCT-B", 2.0, "uM", "SYN-ASSAY-6", "SYN-DOC-5", "SYN-MOL-6"),              # 7
    rec("SYN-STRUCT-E", 1.0, "nM", "SYN-ASSAY-7", "SYN-DOC-6", "SYN-MOL-7"),              # 8
    rec("SYN-STRUCT-A1", 0.08, "uM", "SYN-ASSAY-1", "SYN-DOC-7", "SYN-MOL-8"),            # 9
    rec("SYN-STRUCT-F", 7.0, "nM", "SYN-ASSAY-8", "SYN-DOC-8", "SYN-MOL-9"),              # 10
    rec("SYN-STRUCT-E", 2.0, "nM", "SYN-ASSAY-9", "SYN-DOC-9", "SYN-MOL-10"),             # 11
    rec("SYN-STRUCT-G", 0.9, "uM", "SYN-ASSAY-10", "SYN-DOC-10", "SYN-MOL-11"),           # 12
]

# -- independent expectations ------------------------------------------------------
OWN_FACTOR = {"nM": 1.0, "uM": 1000.0}
KEPT_POS = [i for i, r in enumerate(RECORDS) if r["standard_type"] == "IC50"]
OWN_P = {i: 9.0 - math.log10(RECORDS[i]["standard_value"] * OWN_FACTOR[RECORDS[i]["standard_units"]])
         for i in KEPT_POS}


def expected_groups(table):
    """(generated key, endpoint) -> JSON positions of its used rows, plus excluded positions."""
    groups, excluded = {}, []
    for i in KEPT_POS:
        res = table[RECORDS[i]["canonical_smiles"]]
        if res.std_smiles is None:
            excluded.append(i)
        else:
            groups.setdefault((res.std_smiles, RECORDS[i]["standard_type"]), []).append(i)
    return groups, excluded


GROUPS, EXCLUDED_POS = expected_groups(TABLE)
EXP = {}
for gk, pos in GROUPS.items():
    vals = [OWN_P[i] for i in pos]
    EXP[gk] = dict(positions=pos, n=len(pos), median=statistics.median(vals),
                   spread=max(vals) - min(vals), rep=pos[0],
                   assays=sorted({RECORDS[i]["assay_chembl_id"] for i in pos}),
                   docs=sorted({RECORDS[i]["document_chembl_id"] for i in pos}),
                   mols=sorted({RECORDS[i]["molecule_chembl_id"] for i in pos}))
EXP_FLAGGED = {gk for gk, e in EXP.items() if e["n"] > 1 and e["spread"] > SPREAD_LIMIT}
EXP_DUP_MERGED = sum(e["n"] - 1 for e in EXP.values())

# -- mocks -------------------------------------------------------------------------
calls = []
rdkit_hits = []


class Tripwire:
    """Replaces an RDKit module name; any use is recorded and fails loudly."""

    def __init__(self, name):
        object.__setattr__(self, "_name", name)

    def __getattr__(self, attr):
        rdkit_hits.append(f"{self._name}.{attr}")
        raise AssertionError(f"RDKit name used: {self._name}.{attr}")

    def __call__(self, *a, **k):
        rdkit_hits.append(f"{self._name}()")
        raise AssertionError(f"RDKit name called: {self._name}")


@contextlib.contextmanager
def mocked_standardization(table):
    """Patch the RDKit gate, the per-structure standardizer and the RDKit names."""
    def stub(smiles, **kwargs):
        calls.append((smiles, dict(kwargs)))
        return table[smiles]
    with contextlib.ExitStack() as stack:
        stack.enter_context(mock.patch.object(standardize, "_require_rdkit", lambda: None))
        stack.enter_context(mock.patch.object(standardize, "standardize_smiles", stub))
        for n in RDKIT_NAMES:
            stack.enter_context(mock.patch.object(standardize, n, Tripwire(n), create=True))
        yield


def snapshot(frame):
    """Structure, a deep copy for value comparison, and object-column cell identity."""
    return (list(frame.columns), list(frame.dtypes), list(frame.index), frame.copy(deep=True),
            {c: [id(v) for v in frame[c]] for c in frame.columns if frame[c].dtype == object})


def unchanged(frame, snap):
    cols, dtypes, index, copy, ids = snap
    return (list(frame.columns) == cols and list(frame.dtypes) == dtypes
            and list(frame.index) == index and frame.equals(copy)
            and {c: [id(v) for v in frame[c]] for c in ids} == ids)


tmp_ctx = tempfile.TemporaryDirectory(prefix="syn_std_pipeline_")
TMP = pathlib.Path(tmp_ctx.name)


def run_pipeline(table, name):
    """The composed path. Returns every intermediate, the log, snapshots and stub calls."""
    path = TMP / name
    path.write_text(json.dumps(RECORDS, indent=1), encoding="utf-8")
    calls.clear()
    loaded = load_raw_records(path)
    snaps = {"loaded": snapshot(loaded)}
    log = FilterLog()
    filtered = basic_activity_filters(loaded, log, endpoint="IC50")
    snaps["filtered"] = snapshot(filtered)
    with mocked_standardization(table):
        standardized = standardize_frame(filtered, smiles_col="canonical_smiles")
    stub_calls = list(calls)
    snaps["standardized"] = snapshot(standardized)
    agg, flagged, acc = aggregate_duplicates(standardized, value_col="pIC50", key_col="std_smiles",
                                             endpoint_col="standard_type", return_accounting=True)
    snaps["agg"] = snapshot(agg)
    n_log_before = len(log.steps)
    log.record_aggregation(len(standardized), len(agg),
                           "duplicate aggregation (std_smiles, standard_type)",
                           "median of repeated measurements per (generated key, endpoint) group")
    folds = scaffold_split_indices(agg["scaffold"], n_folds=N_FOLDS)
    return dict(loaded=loaded, filtered=filtered, standardized=standardized, agg=agg,
                flagged=flagged, acc=acc, folds=folds, log=log, n_log_before=n_log_before,
                snaps=snaps, calls=stub_calls)


P = run_pipeline(TABLE, "SYN-std-pipeline.json")
loaded, filtered, standardized = P["loaded"], P["filtered"], P["standardized"]
agg, flagged, acc, folds, log = P["agg"], P["flagged"], P["acc"], P["folds"], P["log"]

# fixture sanity
check("fixture: raw records carry no std_smiles or scaffold field (they must come from the stub)",
      all("std_smiles" not in r and "scaffold" not in r for r in RECORDS)
      and not set(OUTPUT_COLUMNS) & {k for r in RECORDS for k in r})
check("fixture: duplicates by generated key, one group spread > 1, >= 3 scaffolds, a Ki record, "
      "a failed standardization",
      any(e["n"] > 1 for e in EXP.values()) and EXP_FLAGGED
      and len({TABLE[RECORDS[e["rep"]]["canonical_smiles"]].scaffold for e in EXP.values()}) >= N_FOLDS
      and 2 not in KEPT_POS and EXCLUDED_POS == [5],
      f"groups {len(EXP)}, flagged {sorted(k for k, _ in EXP_FLAGGED)}, excluded {EXCLUDED_POS}")

# -- loader and filter ----------------------------------------------------------------
check("loader: record order preserved, RangeIndex label = JSON position",
      list(loaded["molecule_chembl_id"]) == [r["molecule_chembl_id"] for r in RECORDS]
      and isinstance(loaded.index, pd.RangeIndex) and list(loaded.index) == list(range(len(RECORDS))))
check("loader: no std_smiles / scaffold column before standardization",
      "std_smiles" not in loaded.columns and "scaffold" not in loaded.columns)
check("filter: the synthetic Ki record (position 2) is the only row removed",
      list(filtered.index) == KEPT_POS and "SYN-MOL-KI" not in set(filtered["molecule_chembl_id"])
      and [s.name for s in log.steps[:P["n_log_before"]] if s.n_removed]
      == ["standard_type matches endpoint"], f"{list(filtered.index)}")

# -- standardize_frame ---------------------------------------------------------------
check("standardize: stub called exactly once per filtered row, in row order, with no extra arguments",
      [v for v, _ in P["calls"]] == list(filtered["canonical_smiles"])
      and all(kw == {} for _, kw in P["calls"]), f"{len(P['calls'])} calls")
check("standardize: output = filtered columns unchanged + the nine output fields",
      list(standardized.columns) == list(filtered.columns) + OUTPUT_COLUMNS
      and tuple(OUTPUT_COLUMNS) == STANDARDIZATION_OUTPUT_COLUMNS
      and standardized[list(filtered.columns)].equals(filtered)
      and list(standardized.index) == KEPT_POS)
check("standardize: std_smiles and scaffold are exactly the stub's results for each row",
      all(standardized.loc[i, "std_smiles"] == TABLE[RECORDS[i]["canonical_smiles"]].std_smiles
          and standardized.loc[i, "scaffold"] == TABLE[RECORDS[i]["canonical_smiles"]].scaffold
          for i in KEPT_POS if TABLE[RECORDS[i]["canonical_smiles"]].ok))
check("standardize: the failed placeholder yields std_ok=False, its reason, and no key or scaffold",
      not standardized.loc[5, "std_ok"] and standardized.loc[5, "std_failure_reason"] == "SYN-failure"
      and standardized.loc[5, "std_smiles"] is None and standardized.loc[5, "scaffold"] is None)
check("standardize: no RDKit name touched; mocks restored afterwards",
      rdkit_hits == [] and standardize.standardize_smiles.__module__ == standardize.__name__
      and standardize._require_rdkit.__module__ == standardize.__name__
      and not any(isinstance(getattr(standardize, n, None), Tripwire) for n in RDKIT_NAMES),
      f"{rdkit_hits}")

# -- aggregation --------------------------------------------------------------------
agg_by = {(r["std_smiles"], r["standard_type"]): r for _, r in agg.iterrows()}
check("aggregation: groups are the generated std_smiles (two raw placeholders merged into SYN-STD-A)",
      set(agg_by) == set(EXP) and len(agg) == 7
      and agg_by[("SYN-STD-A", "IC50")]["n_records"] == 3
      and set(filtered.loc[EXP[("SYN-STD-A", "IC50")]["positions"], "canonical_smiles"])
      == {"SYN-STRUCT-A1", "SYN-STRUCT-A2"},
      f"{sorted(k for k, _ in agg_by)}")
check("aggregation: n_records and median pIC50 match independent expectations",
      all(agg_by[gk]["n_records"] == e["n"]
          and math.isclose(agg_by[gk]["pIC50"], e["median"], rel_tol=1e-12, abs_tol=0)
          for gk, e in EXP.items()),
      f"{ {k: round(agg_by[(k, ep)]['pIC50'], 6) for (k, ep) in EXP} }")
check("aggregation: the high-spread group is flagged and still in the aggregate",
      {(r["std_smiles"], r["standard_type"]) for _, r in flagged.iterrows()} == EXP_FLAGGED
      == {("SYN-STD-B", "IC50")} and ("SYN-STD-B", "IC50") in agg_by)
n_used = int((acc["status"] == "used").sum())
n_excl = int((acc["status"] == "excluded").sum())
check("accounting: one row per standardized row, row_index = JSON position, used + excluded = input",
      len(acc) == len(standardized) and list(acc["row_index"]) == KEPT_POS
      and n_used + n_excl == len(standardized) and n_used == int(agg["n_records"].sum()) == 11,
      f"used {n_used}, excluded {n_excl}")
excl = acc[acc["status"] == "excluded"]
check("accounting: the failed standardization is the only exclusion, as missing_molecular_key",
      list(excl["row_index"]) == EXCLUDED_POS and list(excl["reason"]) == ["missing_molecular_key"])
all_ids = "|".join(agg[c].str.cat(sep="|") for c in ("assay_ids", "document_ids",
                                                     "contributing_molecule_ids"))
check("provenance: each group's assay / document / molecule ids are exactly its used rows' ids",
      all(agg_by[gk]["assay_ids"] == "|".join(e["assays"])
          and agg_by[gk]["document_ids"] == "|".join(e["docs"])
          and agg_by[gk]["contributing_molecule_ids"] == "|".join(e["mols"]) for gk, e in EXP.items()))
check("provenance: ids of the filtered-out Ki row and of the excluded failed row reach no aggregate",
      not any(x in all_ids for x in ("SYN-ASSAY-KI", "SYN-DOC-KI", "SYN-MOL-KI",
                                      "SYN-ASSAY-FAIL", "SYN-DOC-FAIL", "SYN-MOL-FAIL")))
rep_json = {gk: standardized.index[int(agg_by[gk]["representative_row_position"])] for gk in EXP}
check("representative: first used row of each group, traceable to its JSON position",
      all(rep_json[gk] == e["rep"] for gk, e in EXP.items()),
      f"{ {k: int(v) for (k, _), v in rep_json.items()} }")
check("representative: generated scaffold, std_smiles_no_stereo and std_mw carried from that row",
      all(agg_by[gk][c] == standardized.loc[e["rep"], c]
          for gk, e in EXP.items() for c in ("scaffold", "std_smiles_no_stereo", "std_mw",
                                             "canonical_smiles", "molecule_chembl_id")))

s = log.steps[-1]
check("log: record_aggregation uses the actual counts (12 -> 7); reduction = merged duplicates "
      "+ excluded rows",
      (s.n_before, s.n_after) == (len(standardized), len(agg)) == (12, 7)
      and s.n_removed == EXP_DUP_MERGED + n_excl == 4 + 1, f"removed {s.n_removed}")
check("log: whole log consistent (before - removed = after, steps chain, 13 -> 7)",
      all(x.n_before - x.n_removed == x.n_after for x in log.steps)
      and all(a.n_after == b.n_before for a, b in zip(log.steps, log.steps[1:]))
      and log.steps[0].n_before == len(loaded) == 13 and log.steps[-1].n_after == len(agg))

# -- scaffold split ---------------------------------------------------------------------
scaf = list(agg["scaffold"])
fold_of = {}
for fi, f in enumerate(folds):
    for i in f:
        fold_of.setdefault(scaf[i], set()).add(fi)
check("split: labels are the generated scaffolds carried by the aggregate",
      set(scaf) <= {r.scaffold for r in TABLE.values() if r.ok}
      and all(sc.startswith("SYN-SCAF-") for sc in scaf) and len(set(scaf)) == 6)
check("split: 3 non-empty folds; every aggregate row assigned exactly once",
      len(folds) == N_FOLDS and all(folds) and sorted(i for f in folds for i in f) == list(range(len(agg)))
      and isinstance(agg.index, pd.RangeIndex), f"sizes {[len(f) for f in folds]}")
check("split: no scaffold group split across folds (SYN-SCAF-1 holds SYN-STD-A and SYN-STD-D)",
      all(len(v) == 1 for v in fold_of.values())
      and sorted(agg.loc[agg["scaffold"] == "SYN-SCAF-1", "std_smiles"]) == ["SYN-STD-A", "SYN-STD-D"],
      f"{ {k: sorted(v) for k, v in fold_of.items()} }")
check("split: repeated calls are deterministic",
      scaffold_split_indices(agg["scaffold"], n_folds=N_FOLDS) == folds
      == scaffold_split_indices(list(agg["scaffold"]), n_folds=N_FOLDS))

# -- no stage mutated its input ------------------------------------------------------------
for name, frame, stage in (("loaded", loaded, "basic_activity_filters"),
                           ("filtered", filtered, "standardize_frame"),
                           ("standardized", standardized, "aggregate_duplicates"),
                           ("agg", agg, "scaffold_split_indices")):
    check(f"hand-off: {stage} left its input ({name}) unchanged", unchanged(frame, P["snaps"][name]))

# -- stub dependence: a different stub table changes keys, groups and scaffolds ---------------
Q = run_pipeline(ALT_TABLE, "SYN-std-pipeline-alt.json")
alt_groups, _ = expected_groups(ALT_TABLE)
q_keys = {(r["std_smiles"], r["standard_type"]) for _, r in Q["agg"].iterrows()}
check("stub dependence: with another stub table the same raw file gives that table's groups "
      "(SYN-STRUCT-A2 split off) and scaffolds",
      q_keys == set(alt_groups) and len(Q["agg"]) == 8
      and set(Q["agg"]["scaffold"]) == {r.scaffold for r in ALT_TABLE.values() if r.ok}
      and all(sc.startswith("SYN-SCAF-ALT-") for sc in Q["agg"]["scaffold"])
      and Q["loaded"].equals(loaded) and Q["filtered"].equals(filtered),
      f"{len(Q['agg'])} groups")
q_fold_of = {}
for fi, f in enumerate(Q["folds"]):
    for i in f:
        q_fold_of.setdefault(Q["agg"]["scaffold"].iloc[i], set()).add(fi)
check("stub dependence: the split uses the new generated scaffolds and stays scaffold-disjoint",
      set(q_fold_of) == set(Q["agg"]["scaffold"]) and all(len(v) == 1 for v in q_fold_of.values())
      and sorted(i for f in Q["folds"] for i in f) == list(range(len(Q["agg"]))))
check("no RDKit name touched in either run", rdkit_hits == [], f"{rdkit_hits}")

print("\n--- data flow (synthetic) ---")
print(f"JSON {len(RECORDS)} -> loaded {len(loaded)} -> filtered {len(filtered)} -> standardized "
      f"{len(standardized)} ({int(standardized['std_ok'].sum())} ok) -> aggregated {len(agg)} "
      f"(flagged {len(flagged)}, excluded {n_excl}) -> folds {[len(f) for f in folds]}")
for fi, f in enumerate(folds):
    print(f"fold {fi}: {[(agg['std_smiles'].iloc[i], agg['scaffold'].iloc[i]) for i in f]}")
print("\n--- rendered audit trail (synthetic data) ---")
print(log.to_markdown())

tmp_ctx.cleanup()
check("temporary directory removed", not TMP.exists())

n_pass = sum(results)
print(f"\n{n_pass}/{len(results)} checks passed")
sys.exit(0 if n_pass == len(results) else 1)
