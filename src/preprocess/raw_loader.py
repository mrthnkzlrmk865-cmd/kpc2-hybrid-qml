"""
Load one raw JSON record file into a DataFrame, without interpreting it.

`ChemblClient.fetch_to_raw()` writes each retrieval as a JSON array of record
objects, verbatim, with provenance in a separate `.provenance.json` sidecar.
This module is the matching reader. It is deliberately generic: it knows
nothing about activities, assays, molecules or any biological field, and it
does not rename, normalize, filter, flatten or coerce anything. Selecting
and converting fields is the job of later, audited steps (`filters.py`).

The provenance sidecar is NOT read, merged or injected here, and no metadata
column (file name, release, timestamp) is added. Provenance stays a separate
artifact.

This module depends only on the standard library, numpy and pandas.
"""

from __future__ import annotations

import json
import os
import pathlib

import numpy as np
import pandas as pd

__all__ = ["load_raw_records"]

# How many offending positions a non-object error message lists by name.
_MAX_POSITIONS_LISTED = 10


class _DuplicateJSONKeyError(ValueError):
    """Raised only by _reject_duplicate_keys, so load_raw_records can tell a
    duplicate key apart from any other ValueError the JSON decoder raises."""


def _reject_duplicate_keys(pairs: list[tuple[str, object]]) -> dict:
    """json object hook: a repeated key would otherwise keep only its last value,
    silently discarding the earlier ones. Applies at every nesting level."""
    obj: dict = {}
    for key, value in pairs:
        if key in obj:
            raise _DuplicateJSONKeyError(f"duplicate key {key!r} in a JSON object")
        obj[key] = value
    return obj


def load_raw_records(path: str | os.PathLike) -> pd.DataFrame:
    """
    Read one UTF-8 JSON file whose top-level value is an array of objects and
    return one DataFrame row per array element.

    Contract
    --------
    - Rows: one per array element, in array order. The index is a RangeIndex
      starting at 0, so row label i is the element's position in the array.
    - Columns: the union of the objects' top-level keys, exactly as written
      (no renaming, stripping or case changes), in first-seen order: the keys
      of record 0 in their order, then any new keys of record 1, and so on.
    - Values: the decoded JSON values themselves, unchanged, in object-dtype
      columns. Integers stay int, floats stay float, booleans stay bool,
      strings stay str, and nested objects and arrays stay dict and list (not
      flattened). No type inference or coercion is applied.
    - An explicit JSON null is None. A key that a record does not have is
      pd.NA. Both count as missing for isna()/notna(); they are told apart
      with `is None` / `is pd.NA`.
    - An empty array gives a DataFrame with zero rows and zero columns. An
      array of empty objects gives that many rows and zero columns.
    - Nothing else is added: no file name, provenance or release column, and
      `.attrs` is left empty. The provenance sidecar is not read.

    Errors (nothing is ever silently dropped or returned empty instead)
    ------
    - Missing file: FileNotFoundError (a directory: IsADirectoryError).
    - Bytes that are not valid UTF-8: ValueError naming the file.
    - Invalid JSON, including an empty file: ValueError naming the file, with
      the decoder's line and column.
    - A key repeated within one JSON object, at any depth: ValueError (JSON
      decoding would otherwise silently keep only the last value).
    - Any other ValueError from the decoder (e.g. an integer literal longer
      than the interpreter's int max-str-digits limit): ValueError naming the
      file and the underlying reason. It is never reported as a duplicate key.
    - A top-level value that is not an array: ValueError naming its JSON type.
    - Array elements that are not objects: ValueError naming the position of
      the first offending element, the offending positions (up to 10 listed)
      and the total count.

    Python's json decoder accepts the non-standard tokens NaN, Infinity and
    -Infinity, which `json.dumps` writes by default; they load as floats.
    """
    path = pathlib.Path(path)
    raw = path.read_bytes()  # FileNotFoundError / IsADirectoryError propagate as is
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as e:
        raise ValueError(f"load_raw_records: {path} is not valid UTF-8 "
                         f"(byte offset {e.start}): {e.reason}") from e
    try:
        data = json.loads(text, object_pairs_hook=_reject_duplicate_keys)
    except json.JSONDecodeError as e:
        raise ValueError(f"load_raw_records: {path} is not valid JSON "
                         f"(line {e.lineno}, column {e.colno}): {e.msg}") from e
    except _DuplicateJSONKeyError as e:  # raised by the object hook, and only there
        raise ValueError(f"load_raw_records: {path}: {e}") from e
    except ValueError as e:  # any other decoder failure, e.g. an integer over the digit limit
        raise ValueError(f"load_raw_records: {path} could not be decoded as JSON "
                         f"({type(e).__name__}): {e}") from e

    if not isinstance(data, list):
        raise ValueError(f"load_raw_records: {path}: top-level JSON value is "
                         f"{_json_type(data)}; expected an array of objects")

    bad = [i for i, rec in enumerate(data) if not isinstance(rec, dict)]
    if bad:
        listed = bad[:_MAX_POSITIONS_LISTED]
        more = "" if len(bad) <= len(listed) else f" (first {len(listed)} listed)"
        raise ValueError(
            f"load_raw_records: {path}: array element at position {bad[0]} is "
            f"{_json_type(data[bad[0]])}, not an object; {len(bad)} non-object "
            f"element(s) at position(s) {listed}{more}")

    columns: dict[str, None] = {}  # insertion-ordered union of keys
    for rec in data:
        for key in rec:
            columns.setdefault(key, None)

    n = len(data)
    cols = {}
    for key in columns:
        values = np.empty(n, dtype=object)
        for i, rec in enumerate(data):
            values[i] = rec[key] if key in rec else pd.NA
        cols[key] = values
    return pd.DataFrame(cols, index=pd.RangeIndex(n), columns=list(columns), dtype=object)


def _json_type(value: object) -> str:
    """The JSON type name of a decoded value, for error messages."""
    if value is None:
        return "null"
    if isinstance(value, bool):
        return "a boolean"
    if isinstance(value, (int, float)):
        return "a number"
    if isinstance(value, str):
        return "a string"
    if isinstance(value, list):
        return "an array"
    if isinstance(value, dict):
        return "an object"
    return type(value).__name__
