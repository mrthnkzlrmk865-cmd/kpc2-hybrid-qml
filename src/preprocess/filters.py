"""
Audited filter chain. Every filter reports before/removed/after and a reason.

The roadmap requires that no filter be applied without reporting its effect.
That is enforced structurally here: filters are applied through `FilterLog.apply`,
which cannot run a predicate without recording its outcome. The log renders to
a markdown table for the feasibility report.

This module intentionally depends only on pandas, so it is testable without
RDKit installed. Structure-dependent filters live in `standardize.py`.
"""

from __future__ import annotations

import math
import numbers
from collections import Counter
from dataclasses import dataclass, field
from typing import Callable

import pandas as pd

__all__ = ["FilterLog", "FilterStep", "to_nM", "p_activity",
           "basic_activity_filters", "REQUIRED_INPUT_COLUMNS",
           "D005Decision", "d005_decision"]


@dataclass
class FilterStep:
    name: str
    reason: str
    n_before: int
    n_removed: int
    n_after: int
    detail: str = ""

    @property
    def pct_removed(self) -> float:
        return 100.0 * self.n_removed / self.n_before if self.n_before else 0.0


@dataclass
class FilterLog:
    steps: list[FilterStep] = field(default_factory=list)

    def apply(self, df: pd.DataFrame, name: str, reason: str,
              keep: Callable[[pd.DataFrame], pd.Series],
              detail: str = "") -> pd.DataFrame:
        """Apply a keep-mask, recording its exact effect."""
        n_before = len(df)
        mask = keep(df)
        if not isinstance(mask, pd.Series) or mask.dtype != bool:
            raise TypeError(f"filter {name!r} must return a boolean Series")
        mask = mask.fillna(False)
        out = df[mask].copy()
        self.steps.append(FilterStep(name, reason, n_before,
                                     n_before - len(out), len(out), detail))
        return out

    def note(self, df: pd.DataFrame, name: str, reason: str,
             detail: str = "") -> None:
        """Record a non-removing step (e.g. an aggregation) for the audit trail."""
        self.steps.append(FilterStep(name, reason, len(df), 0, len(df), detail))

    def record_aggregation(self, n_before: int, n_after: int,
                           name: str, reason: str, detail: str = "") -> None:
        self.steps.append(FilterStep(name, reason, n_before,
                                     n_before - n_after, n_after, detail))

    def to_markdown(self) -> str:
        head = ("| # | step | records before | removed | % removed | remaining | reason |\n"
                "|---|------|---------------:|--------:|----------:|----------:|--------|\n")
        rows = []
        for i, s in enumerate(self.steps, 1):
            why = s.reason + (f" ({s.detail})" if s.detail else "")
            rows.append(f"| {i} | {s.name} | {s.n_before} | {s.n_removed} | "
                        f"{s.pct_removed:.1f}% | {s.n_after} | {why} |")
        return head + "\n".join(rows) + "\n"

    def to_dataframe(self) -> pd.DataFrame:
        return pd.DataFrame([{
            "step": s.name, "reason": s.reason, "detail": s.detail,
            "n_before": s.n_before, "n_removed": s.n_removed,
            "pct_removed": round(s.pct_removed, 2), "n_after": s.n_after,
        } for s in self.steps])


# -- unit handling ---------------------------------------------------------

# Multiplicative factors to convert a value in the given unit into nanomolar.
# Micromolar is accepted as "uM" and with either micro character, listed
# explicitly (no general Unicode normalisation): U+00B5 MICRO SIGN and
# U+03BC GREEK SMALL LETTER MU.
_TO_NM = {
    "nM": 1.0,
    "uM": 1e3,
    "µM": 1e3,
    "\u03bcM": 1e3,   # U+03BC GREEK SMALL LETTER MU (same unit, T10c)
    "mM": 1e6,
    "M": 1e9,
    "pM": 1e-3,
    "fM": 1e-6,
}


def to_nM(value: float, unit: str | None) -> float | None:
    """
    Convert a concentration to nM, or return None when the pair cannot be
    converted. Two separate conditions are checked:

    - unit support: the unit, after stripping surrounding whitespace, must be
      a key of the conversion table (nM, uM, U+00B5 or U+03BC micro + M, mM,
      M, pM, fM; case-sensitive). A missing unit (None) or any other unit
      gives None.
    - value validity: the value must convert with float() to a finite number
      greater than zero. A missing, non-numeric, non-finite, zero or negative
      value gives None, even with a supported unit.

    The return value does not say which condition failed;
    basic_activity_filters reports that per rejected row.

    Mass-based units (ug.mL-1 and similar) are deliberately NOT converted:
    doing so requires the compound's molecular weight and introduces an
    assumption that must be recorded separately. Such records are dropped and
    counted rather than silently converted.
    """
    if value is None or unit is None:
        return None
    try:
        v = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(v) or v <= 0:
        return None
    f = _TO_NM.get(str(unit).strip())
    return v * f if f is not None else None


# Why a row failed unit conversion (T10). Exactly one reason per rejected row, the first that
# applies in this order: the unit is missing, the unit is not supported, the value is invalid.
MISSING_UNIT, UNSUPPORTED_UNIT, INVALID_VALUE = "missing_unit", "unsupported_unit", "invalid_value"


def _is_missing_unit(unit) -> bool:
    """None/NaN/NA/NaT, or a string that is empty or whitespace-only. Any other string
    (the text "None" or "nan" included) is a real unit value, not a missing one."""
    if unit is None:
        return True
    if isinstance(unit, str):
        return not unit.strip()
    try:
        return bool(pd.isna(unit))
    except (TypeError, ValueError):
        return False


def _unit_rejection_reason(value, unit) -> str | None:
    """
    Explain a to_nM rejection: None if to_nM converts the pair, otherwise
    MISSING_UNIT, UNSUPPORTED_UNIT (a present unit to_nM does not know) or
    INVALID_VALUE (a supported unit with a value to_nM refuses: not numeric,
    not finite, or not positive). to_nM stays the only acceptance decision.
    """
    if to_nM(value, unit) is not None:
        return None
    if _is_missing_unit(unit):
        return MISSING_UNIT
    if str(unit).strip() not in _TO_NM:
        return UNSUPPORTED_UNIT
    return INVALID_VALUE


def _unit_step_detail(units, reasons) -> str:
    """Deterministic detail for the unit step: unsupported unit names exactly as given (sorted,
    distinct), then row counts per category. The counts add up to the rows the step removes."""
    n = Counter(r for r in reasons if r is not None)
    parts = []
    if n[UNSUPPORTED_UNIT]:
        names = sorted({u if isinstance(u, str) else repr(u)
                        for u, r in zip(units, reasons) if r == UNSUPPORTED_UNIT})
        parts.append(f"unsupported units: {names} ({n[UNSUPPORTED_UNIT]} row(s))")
    if n[MISSING_UNIT]:
        parts.append(f"missing units: {n[MISSING_UNIT]} row(s)")
    if n[INVALID_VALUE]:
        parts.append(f"invalid values with a supported unit: {n[INVALID_VALUE]} row(s)")
    return "; ".join(parts)


def p_activity(value_nM: float) -> float | None:
    """pX = 9 - log10(X in nM). Used for pIC50 and pKi SEPARATELY."""
    if value_nM is None or value_nM <= 0 or not math.isfinite(value_nM):
        return None
    return 9.0 - math.log10(value_nM)


# -- D-005 decision rule ----------------------------------------------------

@dataclass(frozen=True)
class D005Decision:
    band: str      # ">=300", "150-299" or "<150"
    action: str    # the action text of docs/SCIENTIFIC_DECISIONS.md, D-005


_D005_ACTIONS = {
    ">=300": "Proceed with single-target KPC-2 (D-003).",
    "150-299": "Proceed, but reduce model capacity, widen cross-validation repeats, and state the "
               "limitation prominently. Consider D-004.",
    "<150": "Single-target modelling is not defensible. Take D-004 or reframe the project around "
            "the Phase 8 diagnostics, which do not need the dataset.",
}


def d005_decision(n_unique_compounds: int) -> D005Decision:
    """
    Pure lookup of the documented D-005 decision rule
    (docs/SCIENTIFIC_DECISIONS.md): >= 300 / 150-299 / < 150 unique usable
    KPC-2 compounds. It only maps a count the caller supplies to the
    documented band and action text.

    This function is pure and deterministic: the same count always yields the
    same ``D005Decision``, it has no side effects, it reads no file and makes
    no network request (it fetches and counts nothing), and it does **not**
    close D-005 or prove real-data feasibility. D-005 stays OPEN until the
    documented rule is applied to a real, reported count. The thresholds are
    heuristics, not guarantees.

    Input contract:

    - Accepted: a non-negative integer. This means a Python ``int`` or any
      other ``numbers.Integral`` subtype, including the NumPy integer family
      (``np.int64``, ``np.int32``, ``np.uint8``, ``np.uint64`` and the rest).
      Arbitrarily large Python integers are accepted.
    - ``bool`` and ``numpy.bool_`` are rejected with TypeError even though they
      are integer-like, because a truth value is not a compound count.
    - Any non-integral value -- ``float`` (even an integer-valued ``300.0``),
      ``str``, ``None``, NaN, ``pd.NA`` -- raises TypeError.
    - A negative integral value raises ValueError.
    """
    n = n_unique_compounds
    if isinstance(n, bool) or not isinstance(n, numbers.Integral):
        raise TypeError(f"d005_decision: the count must be an integer, got {type(n).__name__} {n!r}")
    if n < 0:
        raise ValueError(f"d005_decision: the count must be >= 0, got {n}")
    band = ">=300" if n >= 300 else ("150-299" if n >= 150 else "<150")
    return D005Decision(band, _D005_ACTIONS[band])


# -- the standard activity filter chain ------------------------------------

# Columns basic_activity_filters() reads unconditionally, in the order the
# chain first uses them. A missing-column error lists the missing ones in
# this same order. Optional columns (data_validity_comment, the confidence
# field) are not listed here: their absence is a logged skip, not an error.
REQUIRED_INPUT_COLUMNS = ("standard_type", "standard_relation", "standard_value",
                          "standard_units", "canonical_smiles")


def basic_activity_filters(df: pd.DataFrame, log: FilterLog, *,
                           endpoint: str,
                           confidence_field: str | None = None,
                           min_confidence: int = 8) -> pd.DataFrame:
    """
    Apply the activity-level filters, recording each one.

    `confidence_field` must be a field name that was OBSERVED in the schema
    probe (reports/activity_schema_*.json). If None, the confidence filter is
    skipped and that omission is recorded in the log rather than hidden.

    The "convertible concentration unit" step removes every row `to_nM`
    rejects and gives each removed row ONE reason, the first that applies:
    missing unit (None/NaN/NA/NaT or a blank string), unsupported unit (any
    other unit `to_nM` does not know, the text "None" included), invalid
    value (a supported unit with a value `to_nM` refuses: not numeric, not
    finite or not positive). A row with both a unit problem and a value
    problem is counted once, under its unit reason. The step's n_removed is
    the number of distinct rejected rows, and the category counts add up to
    it. Its detail is deterministic (independent of row order): the
    unsupported unit names exactly as given, distinct and sorted, then the
    row count of each non-empty category in a fixed order, e.g.
    "unsupported units: ['ug.mL-1'] (2 row(s)); missing units: 1 row(s);
    invalid values with a supported unit: 1 row(s)". The detail is "" when
    nothing is removed.

    Input contract: `df` must contain every column in REQUIRED_INPUT_COLUMNS
    (standard_type, standard_relation, standard_value, standard_units,
    canonical_smiles). This is checked before anything else: if any are
    missing, ValueError is raised naming ALL missing columns, in the order of
    REQUIRED_INPUT_COLUMNS, before any filter runs, before anything is added
    to `log`, and without modifying `df`. Only column presence is checked,
    not values or dtypes; a frame with every required column and zero rows
    goes through the normal chain. data_validity_comment and the confidence
    field remain optional (their absence is recorded as a SKIPPED step).
    """
    missing = [c for c in REQUIRED_INPUT_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(
            f"basic_activity_filters: missing required input column(s) {missing}; "
            f"required columns are {list(REQUIRED_INPUT_COLUMNS)}. Nothing was filtered "
            f"and nothing was logged.")

    d = df.copy()

    d = log.apply(d, "standard_type matches endpoint",
                  f"keep only {endpoint} measurements; endpoints are not pooled",
                  lambda x: x["standard_type"].astype(str).str.upper()
                  == endpoint.upper())

    d = log.apply(d, "exact standard_relation",
                  "censored values ('>', '<') are not usable as regression "
                  "targets",
                  lambda x: x["standard_relation"].astype(str).str.strip() == "=")

    d = log.apply(d, "non-null standard_value",
                  "a missing value cannot be modelled",
                  lambda x: x["standard_value"].notna())

    # Unit conversion, with every rejected row explained. The reasons are taken from the
    # ORIGINAL value/unit pairs, row-aligned and before the result becomes a column: once any
    # value converts, the column is float64 and failed conversions are NaN, not None.
    values, units = list(d.get("standard_value")), list(d.get("standard_units"))
    converted = [to_nM(v, u) for v, u in zip(values, units)]
    reasons = [_unit_rejection_reason(v, u) if c is None else None
               for v, u, c in zip(values, units, converted)]
    if any((c is None) != (r is not None) for c, r in zip(converted, reasons)):
        raise RuntimeError("basic_activity_filters: unit rejection reasons disagree with to_nM")
    d["value_nM"] = converted
    d = log.apply(d, "convertible concentration unit",
                  "mass-based or unknown units need molecular weight to "
                  "convert, which is an added assumption",
                  lambda x: x["value_nM"].notna(),
                  detail=_unit_step_detail(units, reasons))

    if "data_validity_comment" in d.columns:
        d = log.apply(d, "no adverse data_validity_comment",
                      "ChEMBL flags outside-typical-range and potential "
                      "transcription errors here",
                      lambda x: x["data_validity_comment"].isna())
    else:
        log.note(d, "data_validity_comment filter SKIPPED",
                 "field not present in this response; recorded rather than assumed")

    if confidence_field and confidence_field in d.columns:
        d = log.apply(d, f"{confidence_field} >= {min_confidence}",
                      "low-confidence target assignment weakens the "
                      "target-activity link",
                      lambda x: pd.to_numeric(x[confidence_field],
                                              errors="coerce") >= min_confidence)
    else:
        log.note(d, "confidence filter SKIPPED",
                 f"requested field {confidence_field!r} not present; join the "
                 f"assay endpoint to obtain it before claiming high-confidence "
                 f"data")

    d = log.apply(d, "canonical SMILES present",
                  "no structure means no features",
                  lambda x: x["canonical_smiles"].notna()
                  & (x["canonical_smiles"].astype(str).str.len() > 0))

    d[f"p{endpoint}"] = [p_activity(v) for v in d["value_nM"]]
    d = log.apply(d, f"finite p{endpoint}",
                  "guards against non-positive or non-finite values",
                  lambda x: x[f"p{endpoint}"].notna())

    return d
