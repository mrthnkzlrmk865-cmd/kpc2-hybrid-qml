"""
Unit tests for src/preprocess/filters.py using SYNTHETIC fixtures.

IMPORTANT: the records below are invented test fixtures with made-up
identifiers. They are NOT ChEMBL data and must never be used as such. Their
only purpose is to prove that the filter chain removes what it claims to
remove and that the audit trail adds up.

Run:  python3 -I scripts/test_filters.py
"""
import math
import pathlib
import sys

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.preprocess.filters import (  # noqa: E402
    FilterLog, basic_activity_filters, p_activity, to_nM,
)

results = []


def check(name, ok, detail=""):
    results.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


# -- unit conversion -------------------------------------------------------
check("to_nM: 1 uM == 1000 nM", to_nM(1, "uM") == 1000.0)
check("to_nM: 1 M == 1e9 nM", to_nM(1, "M") == 1e9)
check("to_nM: 500 nM unchanged", to_nM(500, "nM") == 500.0)
check("to_nM: mass unit rejected", to_nM(10, "ug.mL-1") is None)
check("to_nM: negative rejected", to_nM(-5, "nM") is None)
check("to_nM: zero rejected", to_nM(0, "nM") is None)
check("to_nM: None unit rejected", to_nM(10, None) is None)

# -- pX conversion ---------------------------------------------------------
check("p_activity(1 nM) == 9", abs(p_activity(1.0) - 9.0) < 1e-12)
check("p_activity(1000 nM) == 6", abs(p_activity(1000.0) - 6.0) < 1e-12)
check("p_activity(100 nM) == 7", abs(p_activity(100.0) - 7.0) < 1e-12)
check("p_activity(0) is None", p_activity(0.0) is None)

# -- the filter chain ------------------------------------------------------
# 10 synthetic rows, each designed to be removed by exactly one filter
# (or to survive). Expected survivors are marked in the `_expect` column.
rows = [
    # survives everything
    dict(id="SYN-1", standard_type="IC50", standard_relation="=",
         standard_value=50.0, standard_units="nM", data_validity_comment=None,
         canonical_smiles="CCO", conf=9, _expect=True),
    # survives; uM converted
    dict(id="SYN-2", standard_type="IC50", standard_relation="=",
         standard_value=2.0, standard_units="uM", data_validity_comment=None,
         canonical_smiles="CCN", conf=9, _expect=True),
    # wrong endpoint
    dict(id="SYN-3", standard_type="Ki", standard_relation="=",
         standard_value=50.0, standard_units="nM", data_validity_comment=None,
         canonical_smiles="CCO", conf=9, _expect=False),
    # censored relation
    dict(id="SYN-4", standard_type="IC50", standard_relation=">",
         standard_value=10000.0, standard_units="nM", data_validity_comment=None,
         canonical_smiles="CCO", conf=9, _expect=False),
    # missing value
    dict(id="SYN-5", standard_type="IC50", standard_relation="=",
         standard_value=None, standard_units="nM", data_validity_comment=None,
         canonical_smiles="CCO", conf=9, _expect=False),
    # mass-based unit
    dict(id="SYN-6", standard_type="IC50", standard_relation="=",
         standard_value=12.0, standard_units="ug.mL-1",
         data_validity_comment=None, canonical_smiles="CCO", conf=9,
         _expect=False),
    # flagged by ChEMBL
    dict(id="SYN-7", standard_type="IC50", standard_relation="=",
         standard_value=50.0, standard_units="nM",
         data_validity_comment="Outside typical range",
         canonical_smiles="CCO", conf=9, _expect=False),
    # low confidence
    dict(id="SYN-8", standard_type="IC50", standard_relation="=",
         standard_value=50.0, standard_units="nM", data_validity_comment=None,
         canonical_smiles="CCO", conf=4, _expect=False),
    # no structure
    dict(id="SYN-9", standard_type="IC50", standard_relation="=",
         standard_value=50.0, standard_units="nM", data_validity_comment=None,
         canonical_smiles=None, conf=9, _expect=False),
    # non-positive value
    dict(id="SYN-10", standard_type="IC50", standard_relation="=",
         standard_value=0.0, standard_units="nM", data_validity_comment=None,
         canonical_smiles="CCO", conf=9, _expect=False),
]
df = pd.DataFrame(rows)

log = FilterLog()
out = basic_activity_filters(df, log, endpoint="IC50",
                             confidence_field="conf", min_confidence=8)

expected_ids = {r["id"] for r in rows if r["_expect"]}
got_ids = set(out["id"])
check("exactly the expected rows survive", got_ids == expected_ids,
      f"expected {sorted(expected_ids)}, got {sorted(got_ids)}")

check("pIC50 of 50 nM row == 7.301",
      abs(float(out.loc[out["id"] == "SYN-1", "pIC50"].iloc[0]) - (9 - math.log10(50))) < 1e-12)
check("2 uM converted to 2000 nM",
      abs(float(out.loc[out["id"] == "SYN-2", "value_nM"].iloc[0]) - 2000.0) < 1e-9)

# audit trail must be internally consistent
steps = log.steps
consistent = all(s.n_before - s.n_removed == s.n_after for s in steps)
check("every step's arithmetic is consistent", consistent)
chained = all(steps[i].n_after == steps[i + 1].n_before for i in range(len(steps) - 1))
check("steps chain (after[i] == before[i+1])", chained)
check("audit starts at full input", steps[0].n_before == len(df))
check("audit ends at output size", steps[-1].n_after == len(out))

# skipping a missing confidence field must be RECORDED, not silent
log2 = FilterLog()
basic_activity_filters(df, log2, endpoint="IC50", confidence_field="does_not_exist")
skipped = [s for s in log2.steps if "SKIPPED" in s.name]
check("missing confidence field is recorded as skipped", len(skipped) == 1,
      skipped[0].name if skipped else "no skip recorded")

# a missing data_validity_comment column must also be recorded
log3 = FilterLog()
basic_activity_filters(df.drop(columns=["data_validity_comment"]), log3,
                       endpoint="IC50", confidence_field="conf")
skipped3 = [s for s in log3.steps if "SKIPPED" in s.name]
check("missing validity column is recorded as skipped", len(skipped3) == 1)

print("\n--- rendered audit trail (synthetic data) ---")
print(log.to_markdown())

print(f"{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
