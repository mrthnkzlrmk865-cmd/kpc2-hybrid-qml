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
from dataclasses import dataclass, field
from typing import Callable

import pandas as pd

__all__ = ["FilterLog", "FilterStep", "to_nM", "p_activity",
           "basic_activity_filters"]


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
_TO_NM = {
    "nM": 1.0,
    "uM": 1e3,
    "µM": 1e3,
    "mM": 1e6,
    "M": 1e9,
    "pM": 1e-3,
    "fM": 1e-6,
}


def to_nM(value: float, unit: str | None) -> float | None:
    """
    Convert a concentration to nM, or return None if the unit is not a
    concentration.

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


def p_activity(value_nM: float) -> float | None:
    """pX = 9 - log10(X in nM). Used for pIC50 and pKi SEPARATELY."""
    if value_nM is None or value_nM <= 0 or not math.isfinite(value_nM):
        return None
    return 9.0 - math.log10(value_nM)


# -- the standard activity filter chain ------------------------------------

def basic_activity_filters(df: pd.DataFrame, log: FilterLog, *,
                           endpoint: str,
                           confidence_field: str | None = None,
                           min_confidence: int = 8) -> pd.DataFrame:
    """
    Apply the activity-level filters, recording each one.

    `confidence_field` must be a field name that was OBSERVED in the schema
    probe (reports/activity_schema_*.json). If None, the confidence filter is
    skipped and that omission is recorded in the log rather than hidden.
    """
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

    # Unit conversion, with unconvertible units counted explicitly.
    d["value_nM"] = [to_nM(v, u) for v, u in
                     zip(d.get("standard_value"), d.get("standard_units"))]
    bad_units = sorted(set(
        str(u) for u, v in zip(d.get("standard_units"), d["value_nM"])
        if v is None))
    d = log.apply(d, "convertible concentration unit",
                  "mass-based or unknown units need molecular weight to "
                  "convert, which is an added assumption",
                  lambda x: x["value_nM"].notna(),
                  detail=f"unconvertible units seen: {bad_units}" if bad_units else "")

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
