#!/usr/bin/env python3
"""
D-062 application — secondary (loose) activity-cliff count for BACE-1.

The primary cliff definition (ECFP4 Tanimoto >= 0.90 AND |dpIC50| >= 2.0) is
frozen in scripts/07_characterize_benchmark.py (128 pairs / 214 compounds, a
LOWER bound). This script computes the PRE-REGISTERED secondary, looser
definition (Tanimoto >= 0.80 AND |dpIC50| >= 1.0, D-062) used only to
strengthen/weaken the D-058 R6 `record_caveat` branch — NOT to change the
primary count. scripts/07 is frozen and is not modified.

Fetches nothing. Rebuilds the per-compound aggregated frame from the committed
BACE-1 dataset (data/processed/bace1_dataset.csv, Phase 2) so it does not
recompute the audit.

Output: reports/d062_activity_cliffs_secondary.{json,md}
Usage:  python -I -B scripts/21_activity_cliffs_secondary.py [--dataset <csv>]
"""
from __future__ import annotations

import argparse
import datetime
import json
import math
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import pandas as pd  # noqa: E402

PROCESSED = ROOT / "data" / "processed"
REPORTS = ROOT / "reports"

PRIMARY = {"sim_thresh": 0.90, "dval_thresh": 2.0}     # D-058 (frozen)
SECONDARY = {"sim_thresh": 0.80, "dval_thresh": 1.0}   # D-062


def _utcnow() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def count_cliffs(smiles: list[str], values: list[float],
                 sim_thresh: float, dval_thresh: float) -> dict:
    """ECFP4 (r2, 2048-bit) Tanimoto >= sim_thresh AND |delta value| >=
    dval_thresh. Pure: lists in, counts out."""
    from rdkit import Chem, DataStructs
    from rdkit.Chem import AllChem

    fps, vv = [], []
    for s, v in zip(smiles, values):
        m = Chem.MolFromSmiles(str(s))
        if m is None or not math.isfinite(v):
            continue
        fps.append(AllChem.GetMorganFingerprintAsBitVect(m, 2, nBits=2048))
        vv.append(float(v))
    n = len(fps)
    n_pairs = 0
    involved = set()
    for i in range(n - 1):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[i + 1:])
        vi = vv[i]
        for off, sim in enumerate(sims):
            j = i + 1 + off
            if sim >= sim_thresh and abs(vi - vv[j]) >= dval_thresh:
                n_pairs += 1
                involved.add(i); involved.add(j)
    return {
        "n_fingerprinted": n, "sim_threshold": sim_thresh, "dvalue_threshold": dval_thresh,
        "n_cliff_pairs": int(n_pairs), "n_compounds_in_cliffs": int(len(involved)),
        "frac_compounds_in_cliffs": (len(involved) / n) if n else None,
    }


def interpret(primary: dict, secondary: dict) -> str:
    """Whether the looser definition strengthens or weakens the R6 caveat."""
    ps = primary["frac_compounds_in_cliffs"] or 0.0
    ss = secondary["frac_compounds_in_cliffs"] or 0.0
    if ss >= 0.10 and ss >= 2 * ps:
        return ("STRENGTHENS the R6 caveat: cliffs are substantially more "
                "prevalent under the looser definition; the strict count "
                "understated cliff prevalence.")
    if ss < 0.05:
        return ("WEAKENS the R6 caveat: cliffs are rare under either "
                "definition.")
    return ("NEUTRAL: the looser definition increases the count as expected "
            "but does not change the qualitative R6 caveat.")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default=str(PROCESSED / "bace1_dataset.csv"))
    args = ap.parse_args()

    ds = pd.read_csv(args.dataset)
    smi = ds["std_smiles"].astype(str).tolist()
    val = ds["pIC50"].astype(float).tolist()

    prim = count_cliffs(smi, val, **PRIMARY)
    sec = count_cliffs(smi, val, **SECONDARY)
    note = interpret(prim, sec)

    out = {
        "decision_id": "D-062-APPLICATION",
        "target": "CHEMBL4822 (human BACE-1)",
        "primary_definition_frozen_in": "scripts/07_characterize_benchmark.py (D-058)",
        "primary": prim,
        "secondary": sec,
        "interpretation": note,
        "note": "The PRIMARY cliff count and the D-058 R6 branch are UNCHANGED; "
                "this only brackets cliff prevalence (D-062).",
        "provenance": {"generated_utc": _utcnow(), "dataset": pathlib.Path(args.dataset).name},
    }
    REPORTS.mkdir(parents=True, exist_ok=True)
    (REPORTS / "d062_activity_cliffs_secondary.json").write_text(json.dumps(out, indent=2))

    L = [
        "# D-062 — secondary (loose) activity-cliff count (BACE-1)",
        "",
        f"Generated (UTC): `{out['provenance']['generated_utc']}` · dataset "
        f"`{out['provenance']['dataset']}`",
        "",
        "The primary definition (Tanimoto ≥ 0.90, |ΔpIC50| ≥ 2.0) is frozen in "
        "`scripts/07_characterize_benchmark.py` and is **not** changed; this is "
        "the pre-registered secondary bracket (D-062).",
        "",
        "| definition | Tanimoto | \\|ΔpIC50\\| | cliff pairs | compounds | fraction |",
        "|---|---:|---:|---:|---:|---:|",
        f"| primary (frozen, D-058) | ≥ {prim['sim_threshold']} | ≥ {prim['dvalue_threshold']} | "
        f"{prim['n_cliff_pairs']} | {prim['n_compounds_in_cliffs']} | "
        f"{prim['frac_compounds_in_cliffs']:.3f} |",
        f"| secondary (loose, D-062) | ≥ {sec['sim_threshold']} | ≥ {sec['dvalue_threshold']} | "
        f"{sec['n_cliff_pairs']} | {sec['n_compounds_in_cliffs']} | "
        f"{sec['frac_compounds_in_cliffs']:.3f} |",
        "",
        f"**Interpretation:** {note}",
        "",
    ]
    (REPORTS / "d062_activity_cliffs_secondary.md").write_text("\n".join(L))
    print(f"primary: {prim['n_cliff_pairs']} pairs / {prim['n_compounds_in_cliffs']} compounds")
    print(f"secondary: {sec['n_cliff_pairs']} pairs / {sec['n_compounds_in_cliffs']} compounds")
    print(note)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
