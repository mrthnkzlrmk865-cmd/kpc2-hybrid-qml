"""
Phase 2 — RDKit molecular standardization with full traceability.

REQUIRES RDKit. It is absent in some environments; import errors are raised
with an explicit message rather than being silently caught, because a dataset
built without standardization is not comparable to one built with it.

DESIGN RULES
------------
1. The original SMILES and the original molecule identifier are always kept
   alongside the standardized structure. Nothing is replaced in place.
2. Stereochemistry is PRESERVED. The roadmap requires that standardization
   must not silently merge chemically meaningful stereoisomers, so duplicate
   grouping uses isomeric canonical SMILES by default. An explicit
   `stereo_insensitive` mode exists for a documented ablation, but it is not
   the default.
3. Failures are recorded, never dropped silently.
4. Aggregation of duplicate measurements records how many records contributed
   and the spread between them, so the >1 log-unit rule can be applied with
   assay context rather than blindly.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import pandas as pd

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors
    from rdkit.Chem.MolStandardize import rdMolStandardize
    from rdkit.Chem.Scaffolds import MurckoScaffold
    RDLogger.DisableLog("rdApp.*")
    _HAVE_RDKIT = True
except ImportError as _exc:  # pragma: no cover
    _HAVE_RDKIT = False
    _IMPORT_ERROR = _exc


def _require_rdkit() -> None:
    if not _HAVE_RDKIT:
        raise ImportError(
            "RDKit is required for molecular standardization but is not "
            f"installed ({_IMPORT_ERROR}). Build the environment from "
            "environment.yml (conda-forge::rdkit). Do not proceed with an "
            "unstandardized dataset."
        )


@dataclass
class StandardizationResult:
    ok: bool
    std_smiles: str | None = None
    std_smiles_no_stereo: str | None = None
    scaffold: str | None = None
    mw: float | None = None
    n_fragments: int | None = None
    had_charge: bool | None = None
    tautomer_changed: bool | None = None
    failure_reason: str | None = None


def standardize_smiles(smiles: str, *, canonical_tautomer: bool = True
                       ) -> StandardizationResult:
    """
    Standardize one SMILES string, reporting what was changed.

    Pipeline: parse -> cleanup -> largest organic fragment -> uncharge
              -> (optional) canonical tautomer -> canonical SMILES.
    """
    _require_rdkit()
    if not isinstance(smiles, str) or not smiles.strip():
        return StandardizationResult(False, failure_reason="empty_smiles")

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return StandardizationResult(False, failure_reason="parse_failed")

    try:
        n_frags = len(Chem.GetMolFrags(mol))
        had_charge = any(a.GetFormalCharge() != 0 for a in mol.GetAtoms())

        mol = rdMolStandardize.Cleanup(mol)
        mol = rdMolStandardize.LargestFragmentChooser().choose(mol)
        if mol is None:
            return StandardizationResult(False, failure_reason="fragment_choice_failed")
        mol = rdMolStandardize.Uncharger().uncharge(mol)

        tautomer_changed = False
        if canonical_tautomer:
            before = Chem.MolToSmiles(mol)
            mol = rdMolStandardize.TautomerEnumerator().Canonicalize(mol)
            tautomer_changed = Chem.MolToSmiles(mol) != before

        # Reject structures with no carbon (inorganics / salts that survived).
        if not any(a.GetSymbol() == "C" for a in mol.GetAtoms()):
            return StandardizationResult(False, failure_reason="no_carbon")

        # isomericSmiles=True keeps stereochemistry; this is the default key.
        std = Chem.MolToSmiles(mol, isomericSmiles=True)
        std_ns = Chem.MolToSmiles(mol, isomericSmiles=False)
        scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
        return StandardizationResult(
            True, std_smiles=std, std_smiles_no_stereo=std_ns,
            scaffold=scaffold, mw=float(Descriptors.MolWt(mol)),
            n_fragments=n_frags, had_charge=had_charge,
            tautomer_changed=tautomer_changed,
        )
    except Exception as exc:  # RDKit can raise on pathological inputs
        return StandardizationResult(False,
                                     failure_reason=f"exception:{type(exc).__name__}")


def standardize_frame(df: pd.DataFrame, smiles_col: str = "canonical_smiles",
                      **kwargs) -> pd.DataFrame:
    """Add standardization columns; keep every original column untouched."""
    _require_rdkit()
    recs = [standardize_smiles(s, **kwargs) for s in df[smiles_col]]
    out = df.copy()
    out["std_smiles"] = [r.std_smiles for r in recs]
    out["std_smiles_no_stereo"] = [r.std_smiles_no_stereo for r in recs]
    out["scaffold"] = [r.scaffold for r in recs]
    out["std_mw"] = [r.mw for r in recs]
    out["std_n_fragments"] = [r.n_fragments for r in recs]
    out["std_had_charge"] = [r.had_charge for r in recs]
    out["std_tautomer_changed"] = [r.tautomer_changed for r in recs]
    out["std_ok"] = [r.ok for r in recs]
    out["std_failure_reason"] = [r.failure_reason for r in recs]
    return out


def aggregate_duplicates(df: pd.DataFrame, *, value_col: str,
                         key_col: str = "std_smiles",
                         assay_col: str | None = "assay_chembl_id",
                         doc_col: str | None = "document_chembl_id",
                         max_spread_log: float | None = 1.0,
                         ) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Collapse repeated measurements of the same standardized structure.

    Returns (aggregated, flagged) where `flagged` holds the groups whose
    spread exceeds `max_spread_log`. Those are NOT dropped automatically:
    the roadmap requires that large disagreements be investigated with assay
    context first, because different assay conditions legitimately give
    different values.

    Set `max_spread_log=None` to aggregate everything without flagging.
    """
    g = df.groupby(key_col, sort=False)
    rows = []
    for key, sub in g:
        vals = pd.to_numeric(sub[value_col], errors="coerce").dropna()
        if vals.empty:
            continue
        spread = float(vals.max() - vals.min())
        rec = {
            key_col: key,
            value_col: float(vals.median()),
            f"{value_col}_mean": float(vals.mean()),
            f"{value_col}_min": float(vals.min()),
            f"{value_col}_max": float(vals.max()),
            f"{value_col}_spread": spread,
            "n_records": int(len(vals)),
            "aggregation": "median" if len(vals) > 1 else "single",
        }
        if assay_col and assay_col in sub.columns:
            rec["n_assays"] = int(sub[assay_col].nunique())
            rec["assay_ids"] = "|".join(sorted(set(map(str, sub[assay_col].dropna()))))
        if doc_col and doc_col in sub.columns:
            rec["n_documents"] = int(sub[doc_col].nunique())
            rec["document_ids"] = "|".join(sorted(set(map(str, sub[doc_col].dropna()))))
        # carry through the first value of non-aggregated columns for traceability
        for col in ("molecule_chembl_id", "canonical_smiles", "scaffold",
                    "std_mw", "std_smiles_no_stereo"):
            if col in sub.columns:
                rec[col] = sub[col].iloc[0]
        rec["contributing_molecule_ids"] = "|".join(
            sorted(set(map(str, sub.get("molecule_chembl_id", pd.Series(dtype=str)).dropna()))))
        rows.append(rec)

    agg = pd.DataFrame(rows)
    if agg.empty or max_spread_log is None:
        return agg, agg.iloc[0:0]
    flagged = agg[(agg["n_records"] > 1)
                  & (agg[f"{value_col}_spread"] > max_spread_log)].copy()
    return agg, flagged


def scaffold_split_indices(scaffolds: Iterable[str], n_folds: int = 5,
                           seed: int = 0) -> list[list[int]]:
    """
    Bemis-Murcko scaffold-based folds, balanced by greedy largest-first
    assignment so that no scaffold appears in two folds.

    Returns a list of index lists (one per fold). Reports nothing; the caller
    must report fold sizes and the scaffold distribution, as Phase 4 requires.
    """
    groups: dict[str, list[int]] = {}
    for i, s in enumerate(scaffolds):
        groups.setdefault(s if isinstance(s, str) else "", []).append(i)
    # Largest scaffold groups first; ties broken deterministically by key.
    order = sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    folds: list[list[int]] = [[] for _ in range(n_folds)]
    for _, idxs in order:
        target = min(range(n_folds), key=lambda f: len(folds[f]))
        folds[target].extend(idxs)
    return folds
