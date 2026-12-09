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

import math
import numbers
import re
from dataclasses import dataclass
from typing import Iterable

import numpy as np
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


# The columns standardize_frame() adds, in this order, each paired with the
# StandardizationResult field it is filled from.
_STANDARDIZATION_OUTPUT_FIELDS = (
    ("std_smiles", "std_smiles"),
    ("std_smiles_no_stereo", "std_smiles_no_stereo"),
    ("scaffold", "scaffold"),
    ("std_mw", "mw"),
    ("std_n_fragments", "n_fragments"),
    ("std_had_charge", "had_charge"),
    ("std_tautomer_changed", "tautomer_changed"),
    ("std_ok", "ok"),
    ("std_failure_reason", "failure_reason"),
)
STANDARDIZATION_OUTPUT_COLUMNS = tuple(col for col, _ in _STANDARDIZATION_OUTPUT_FIELDS)


def standardize_frame(df: pd.DataFrame, smiles_col: str = "canonical_smiles",
                      **kwargs) -> pd.DataFrame:
    """
    Add standardization columns; keep every original column untouched.

    The added columns are STANDARDIZATION_OUTPUT_COLUMNS, appended in that
    order. If `df` already has any of them, ValueError is raised naming every
    colliding column in that order: existing values are never overwritten,
    dropped or renamed. This check runs first, before the RDKit dependency
    check and before any standardize_smiles() call; `df` is not modified.
    """
    collisions = [c for c in STANDARDIZATION_OUTPUT_COLUMNS if c in df.columns]
    if collisions:
        raise ValueError(
            f"standardize_frame: input already has standardization output column(s) "
            f"{collisions}; refusing to overwrite them. Rename or drop them before "
            f"standardizing. Output columns are {list(STANDARDIZATION_OUTPUT_COLUMNS)}.")
    _require_rdkit()
    recs = [standardize_smiles(s, **kwargs) for s in df[smiles_col]]
    out = df.copy()
    for col, field_name in _STANDARDIZATION_OUTPUT_FIELDS:
        out[col] = [getattr(r, field_name) for r in recs]
    return out


# -- measurement validity and row accounting (T5) ---------------------------

EXCLUSION_REASONS = ("missing_molecular_key", "missing_measurement", "invalid_measurement")
ACCOUNTING_COLUMNS = ("row_position", "row_index", "key", "endpoint", "status", "reason")
_CARRY_COLUMNS = ("molecule_chembl_id", "canonical_smiles", "scaffold",
                  "std_mw", "std_smiles_no_stereo")
# plain decimal or scientific notation, ASCII digits only; no thousands or
# decimal comma, no underscores, no "inf"/"nan" words
_NUMERIC_TEXT = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", re.ASCII)
# T6 provenance lists are ID_SEPARATOR-joined, so an id may not contain it
ID_SEPARATOR = "|"
_MOLECULE_ID_COL = "molecule_chembl_id"


def parse_measurement(value) -> tuple[float | None, str | None]:
    """
    Validate one measurement. Returns (finite float, None) if it is usable,
    otherwise (None, reason) with reason "missing_measurement" (None, NaN,
    pd.NA, NaT) or "invalid_measurement" (anything else that is not a finite
    real number: unparseable or empty text, decimal-comma text, +/-inf, NaN
    or inf text, booleans, complex numbers, containers, other objects).
    Numeric text is accepted after stripping surrounding whitespace.
    """
    if value is None:
        return None, "missing_measurement"
    if pd.api.types.is_scalar(value) and not isinstance(value, str):
        try:
            if pd.isna(value):
                return None, "missing_measurement"
        except (TypeError, ValueError):
            pass
    if isinstance(value, (bool, np.bool_, complex, np.complexfloating)):
        return None, "invalid_measurement"
    if isinstance(value, str):
        text = value.strip()
        if not _NUMERIC_TEXT.fullmatch(text):
            return None, "invalid_measurement"
        number = float(text)
    elif isinstance(value, numbers.Real):
        number = float(value)
    else:
        return None, "invalid_measurement"
    if not math.isfinite(number):
        return None, "invalid_measurement"
    return number, None


def _validate_ids(df: pd.DataFrame, col: str, original_index: list) -> None:
    """
    T6 id format contract for one provenance column, checked on every input
    row (used, excluded and missing-key rows alike) before aggregation.
    Null ids (None, NaN, pd.NA, NaT) are allowed and ignored. Every other id
    must be a str that is not empty or whitespace-only and does not contain
    ID_SEPARATOR. Ids are never converted (7 is rejected, not turned into
    "7") or normalised (case and surrounding whitespace are kept as given).
    Raises ValueError naming the column, the row position(s), the index
    label(s) and the offending value(s).
    """
    problems = []
    for pos, v in enumerate(df[col].tolist()):
        if isinstance(v, str):
            if not v.strip():
                problems.append((pos, v, "is empty or whitespace-only"))
            elif ID_SEPARATOR in v:
                problems.append((pos, v, f"contains the list separator {ID_SEPARATOR!r}"))
            continue
        if v is None:
            continue
        try:
            if pd.isna(v):
                continue
        except (TypeError, ValueError):
            pass
        problems.append((pos, v, f"is not a string ({type(v).__name__})"))
    if problems:
        shown = "; ".join(f"row_position={pos} (index {original_index[pos]!r}) value {v!r} {why}"
                          for pos, v, why in problems[:5])
        more = f"; and {len(problems) - 5} more" if len(problems) > 5 else ""
        raise ValueError(
            f"aggregate_duplicates: {len(problems)} invalid id(s) in column '{col}': {shown}{more}. "
            f"Ids must be non-empty strings without {ID_SEPARATOR!r}; null ids are ignored")


def _id_list(values) -> list[str]:
    """Distinct non-null ids, sorted (ids are already validated: non-null means str)."""
    return sorted({v for v in values if isinstance(v, str)})


def _empty_aggregate(df: pd.DataFrame, value_col: str, key_col: str,
                     endpoint_col: str | None, assay_col: str | None,
                     doc_col: str | None) -> pd.DataFrame:
    """Zero-row aggregate with the same columns a non-empty result would have."""
    cols: dict[str, str] = {key_col: "object"}
    if endpoint_col is not None:
        cols[endpoint_col] = "object"
    for c in (value_col, f"{value_col}_mean", f"{value_col}_min",
              f"{value_col}_max", f"{value_col}_spread"):
        cols[c] = "float64"
    cols["n_records"] = "int64"
    cols["aggregation"] = "object"
    if assay_col and assay_col in df.columns:
        cols["n_assays"] = "int64"
        cols["assay_ids"] = "object"
    if doc_col and doc_col in df.columns:
        cols["n_documents"] = "int64"
        cols["document_ids"] = "object"
    cols["representative_row_position"] = "int64"
    for c in _CARRY_COLUMNS:
        if c in df.columns:
            cols[c] = "object"
    cols["contributing_molecule_ids"] = "object"
    return pd.DataFrame({c: pd.Series(dtype=t) for c, t in cols.items()})


def aggregate_duplicates(df: pd.DataFrame, *, value_col: str,
                         key_col: str = "std_smiles",
                         assay_col: str | None = "assay_chembl_id",
                         doc_col: str | None = "document_chembl_id",
                         max_spread_log: float | None = 1.0,
                         endpoint_col: str | None = "standard_type",
                         return_accounting: bool = False,
                         ):
    """
    Collapse repeated measurements of the same standardized structure.

    Returns (aggregated, flagged) where `flagged` holds the groups whose
    spread exceeds `max_spread_log`. Those are NOT dropped automatically:
    the roadmap requires that large disagreements be investigated with assay
    context first, because different assay conditions legitimately give
    different values.

    Set `max_spread_log=None` to aggregate everything without flagging.

    Endpoint separation (D-006): a group is one (key, endpoint) pair, so
    records of different endpoints (e.g. IC50 and Ki) are never pooled, and
    the endpoint value is kept in the output. Endpoint values are compared
    exactly as given; no case or synonym normalisation is applied.
    - `endpoint_col` names a column of `df` (default "standard_type"): the
      column must exist, otherwise ValueError; a missing endpoint value
      (None/NaN/NA/NaT) raises ValueError instead of being dropped or merged.
    - `endpoint_col=None`: explicit opt-out, grouping by key only. Use it only
      for a frame the caller knows to hold a single endpoint.

    Measurements (T5): only values accepted by `parse_measurement` (finite
    real numbers, or numeric text) enter the statistics.

    Row accounting (T5): with `return_accounting=True` the result is
    (aggregated, flagged, accounting). `accounting` has exactly one row per
    input row, in input order, with the columns
        row_position  0..N-1, the row's position in `df` (unique even when
                      the index has duplicate labels)
        row_index     the row's original index label
        key           the row's grouping-key value as given
        endpoint      the row's endpoint value (None when endpoint_col=None)
        status        "used" (the value entered its group's statistics) or
                      "excluded"
        reason        None for used rows; for excluded rows the FIRST that
                      applies of "missing_molecular_key" (None/NaN/NA/NaT
                      key; "" is a real key), "missing_measurement",
                      "invalid_measurement"
    so N_input = N_used + N_excluded holds row by row. A group whose rows are
    all excluded produces no aggregate row and no extra record. Missing
    endpoint values are not exclusions: they raise ValueError (see above).
    When every row is excluded, or `df` is empty, aggregated and flagged are
    zero-row frames with the usual columns.

    Provenance (T6): `assay_ids`, `document_ids` and
    `contributing_molecule_ids` list the distinct non-null ids of the USED
    rows of the group only (sorted, joined with ID_SEPARATOR; "" when no used
    row has an id); excluded rows never contribute, not even to fill a gap.
    `n_assays` / `n_documents` equal the number of ids in their list. The id
    columns (assay_col, doc_col, molecule_chembl_id, where present) must meet
    the id format contract of `_validate_ids`, otherwise ValueError.

    Representative metadata (T6): the group's representative row is its
    first USED row in input order (by position, never by index label). Its
    position is reported as `representative_row_position`, and
    molecule_chembl_id, canonical_smiles, scaffold, std_mw and
    std_smiles_no_stereo (where present) are copied from that row exactly as
    stored, missing values included; no field is filled from other rows.
    """
    use_ep = endpoint_col is not None
    if use_ep and endpoint_col not in df.columns:
        raise ValueError(
            f"aggregate_duplicates: endpoint column '{endpoint_col}' not found; endpoint-aware "
            f"aggregation needs it (pass endpoint_col=None only for a single-endpoint frame)")
    if use_ep and df[endpoint_col].isna().any():
        raise ValueError(
            f"aggregate_duplicates: {int(df[endpoint_col].isna().sum())} row(s) have a missing "
            f"'{endpoint_col}'; endpoint-aware aggregation refuses to drop or merge them")
    original_index = list(df.index)
    df = df.reset_index(drop=True)      # positions 0..N-1 identify rows from here on
    id_cols = [c for c in (assay_col, doc_col, _MOLECULE_ID_COL) if c and c in df.columns]
    for c in dict.fromkeys(id_cols):
        _validate_ids(df, c, original_index)
    parsed = [parse_measurement(v) for v in df[value_col]]
    key_missing = df[key_col].isna().tolist()
    reasons = ["missing_molecular_key" if km else reason
               for km, (_, reason) in zip(key_missing, parsed)]
    valid_value = pd.Series([v if r is None else math.nan for (v, _), r in zip(parsed, reasons)],
                            dtype="float64")
    g = df.groupby(key_col if not use_ep else [key_col, endpoint_col], sort=False)
    rows = []
    n_used = 0
    for gkey, sub in g:
        key, endpoint = gkey if use_ep else (gkey, None)
        vals = valid_value[sub.index].dropna()
        if vals.empty:
            continue
        n_used += len(vals)
        spread = float(vals.max() - vals.min())
        rec = {key_col: key}
        if use_ep:
            rec[endpoint_col] = endpoint
        rec.update({
            value_col: float(vals.median()),
            f"{value_col}_mean": float(vals.mean()),
            f"{value_col}_min": float(vals.min()),
            f"{value_col}_max": float(vals.max()),
            f"{value_col}_spread": spread,
            "n_records": int(len(vals)),
            "aggregation": "median" if len(vals) > 1 else "single",
        })
        # T6: provenance and representative come from the USED rows only; vals.index holds
        # their positions (unique after reset_index), in input order
        used_pos = list(vals.index)
        if assay_col and assay_col in sub.columns:
            ids = _id_list(df.loc[used_pos, assay_col].tolist())
            rec["n_assays"] = len(ids)
            rec["assay_ids"] = ID_SEPARATOR.join(ids)
        if doc_col and doc_col in sub.columns:
            ids = _id_list(df.loc[used_pos, doc_col].tolist())
            rec["n_documents"] = len(ids)
            rec["document_ids"] = ID_SEPARATOR.join(ids)
        # carry through the representative (first used) row's values of non-aggregated columns
        # for traceability, as stored (missing values are kept, never filled from other rows)
        rep_pos = used_pos[0]
        rec["representative_row_position"] = int(rep_pos)
        for col in _CARRY_COLUMNS:
            if col in sub.columns:
                rec[col] = df.at[rep_pos, col]
        rec["contributing_molecule_ids"] = ID_SEPARATOR.join(
            _id_list(df.loc[used_pos, _MOLECULE_ID_COL].tolist()) if _MOLECULE_ID_COL in df.columns else [])
        rows.append(rec)

    n_valid = sum(r is None for r in reasons)
    if n_used != n_valid:   # every valid row with a key belongs to exactly one group
        raise RuntimeError(f"aggregate_duplicates: accounting mismatch, used={n_used}, valid={n_valid}")

    if rows:
        agg = pd.DataFrame(rows)
    else:
        agg = _empty_aggregate(df, value_col, key_col, endpoint_col if use_ep else None,
                               assay_col, doc_col)
    if agg.empty or max_spread_log is None:
        flagged = agg.iloc[0:0]
    else:
        flagged = agg[(agg["n_records"] > 1)
                      & (agg[f"{value_col}_spread"] > max_spread_log)].copy()
    if not return_accounting:
        return agg, flagged
    accounting = pd.DataFrame({
        "row_position": pd.Series(range(len(df)), dtype="int64"),
        "row_index": pd.Series(original_index, dtype="object"),
        "key": pd.Series(df[key_col].tolist(), dtype="object"),
        "endpoint": pd.Series(df[endpoint_col].tolist() if use_ep else [None] * len(df), dtype="object"),
        "status": pd.Series(["used" if r is None else "excluded" for r in reasons], dtype="object"),
        "reason": pd.Series(reasons, dtype="object"),
    })
    return agg, flagged, accounting


def scaffold_split_indices(scaffolds: Iterable[str], n_folds: int = 5,
                           seed: int = 0) -> list[list[int]]:
    """
    Bemis-Murcko scaffold-based folds, balanced by greedy largest-first
    assignment so that no scaffold appears in two folds.

    Returns a list of index lists (one per fold). Reports nothing; the caller
    must report fold sizes and the scaffold distribution, as Phase 4 requires.

    The split is deterministic: it depends only on `scaffolds` and `n_folds`
    (ties between equal-sized groups are broken by the scaffold label).
    `seed` is kept for API compatibility only; the current algorithm does not
    use it and it has no effect on the result.

    Every label must be a non-blank string. A missing label (None, NaN, pd.NA,
    NaT), an empty or whitespace-only string, or any other non-string value
    raises ValueError naming the 0-based positions of the offending entries;
    no folds are returned. Such entries are never merged into one group or
    given generated labels: the caller must decide what they mean (T7f).

    `n_folds` must be an integer (a Python ``int`` or a NumPy integer) of at
    least 2; ``bool`` and ``numpy.bool_`` are rejected. A non-integral value or
    a boolean raises TypeError and ``n_folds < 2`` raises ValueError. The
    number of distinct scaffold groups must be at least `n_folds`, otherwise a
    ValueError naming both counts is raised (an empty input has zero groups and
    is rejected the same way). This is a cross-validation contract: on success
    exactly `n_folds` folds are returned and every fold holds at least one
    scaffold group, so no silent empty fold is ever produced. The distribution
    of valid inputs across the folds is unchanged (T7h).
    """
    if isinstance(n_folds, bool) or not isinstance(n_folds, numbers.Integral):
        raise TypeError(
            "scaffold_split_indices: n_folds must be an integer (bool is not "
            f"accepted), got {type(n_folds).__name__} {n_folds!r}")
    n_folds = int(n_folds)
    if n_folds < 2:
        raise ValueError(
            f"scaffold_split_indices: n_folds must be >= 2 for cross-validation, got {n_folds}")
    scaffolds = list(scaffolds)
    bad = [i for i, s in enumerate(scaffolds)
           if not isinstance(s, str) or not s.strip()]
    if bad:
        shown = ", ".join(f"{i} ({scaffolds[i]!r})" for i in bad[:20])
        more = f", ... ({len(bad) - 20} more)" if len(bad) > 20 else ""
        raise ValueError(
            f"scaffold_split_indices: {len(bad)} missing/empty scaffold "
            f"label(s) found (None, NaN/NA/NaT, empty or whitespace-only "
            f"string, or a non-string value) at position(s): {shown}{more}. "
            "They are not merged into one group; resolve them before splitting.")
    groups: dict[str, list[int]] = {}
    for i, s in enumerate(scaffolds):
        groups.setdefault(s, []).append(i)
    if len(groups) < n_folds:
        raise ValueError(
            f"scaffold_split_indices: {len(groups)} distinct scaffold group(s) from "
            f"{len(scaffolds)} label(s) is fewer than n_folds={n_folds}; a scaffold-disjoint "
            f"{n_folds}-fold split needs at least {n_folds} groups. Reduce n_folds or supply more "
            "distinct scaffolds (an empty input has zero groups).")
    # Largest scaffold groups first; ties broken deterministically by key.
    order = sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    folds: list[list[int]] = [[] for _ in range(n_folds)]
    for _, idxs in order:
        target = min(range(n_folds), key=lambda f: len(folds[f]))
        folds[target].extend(idxs)
    return folds
