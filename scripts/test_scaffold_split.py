"""
Unit tests for scaffold_split_indices (src/preprocess/standardize.py) using
SYNTHETIC opaque labels (SCAF-...). No molecule, no structure and no RDKit
call is involved: the splitter only groups the labels it is given.

Contract under test (T7f):
- a missing label (None, NaN, pd.NA, NaT), an empty or whitespace-only string,
  or any other non-string value raises ValueError; the message says that a
  missing/empty scaffold was found and names the 0-based positions; no folds
  are returned and nothing is merged or given a generated label;
- valid inputs give exactly the folds of the previous algorithm;
- `seed` has no effect.

Run:  python3 -I -B scripts/test_scaffold_split.py
"""
import pathlib
import random
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.preprocess.standardize import scaffold_split_indices  # noqa: E402

results = []


def check(name, ok, detail=""):
    results.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


def previous_algorithm(scaffolds, n_folds=5):
    """The splitter before T7f, kept here as the reference for valid inputs only."""
    groups = {}
    for i, s in enumerate(scaffolds):
        groups.setdefault(s if isinstance(s, str) else "", []).append(i)
    order = sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    folds = [[] for _ in range(n_folds)]
    for _, idxs in order:
        target = min(range(n_folds), key=lambda f: len(folds[f]))
        folds[target].extend(idxs)
    return folds


def rejection(labels):
    """(raised ValueError?, message, positions named after the word 'position', returned value)."""
    try:
        res = scaffold_split_indices(labels, n_folds=3)
    except ValueError as exc:
        msg = str(exc)
        tail = msg[msg.find("position"):] if "position" in msg else ""
        pos = {int(x) for x in re.findall(r"(?<![\w.\-])(\d+)(?![\w.])", tail)}
        return True, msg, pos, None
    return False, "", set(), res


# -- missing / empty labels are rejected, one kind at a time ---------------------
MISSING = (("None", None), ("np.nan", np.nan), ("pd.NA", pd.NA), ("pd.NaT", pd.NaT),
           ("empty string", ""), ("single space", " "), ("tab and newline", "\t\n"),
           ("non-string int", 7))
for name, v in MISSING:
    raised, msg, pos, res = rejection(["SCAF-1", v, "SCAF-2"])
    # the value's repr follows each position, so a numeric label (7) adds its own digits: require
    # position 1 and neither valid position (0, 2)
    check(f"{name} at position 1 is rejected with a ValueError naming position 1 and no valid position",
          raised and 1 in pos and not pos & {0, 2} and res is None, msg or f"returned {res}")
    check(f"{name}: message says a missing/empty scaffold was found",
          raised and "missing/empty scaffold" in msg, msg)

raised, msg, pos, res = rejection([None, "SCAF-1", "", "SCAF-2", " ", np.nan])
check("several missing/empty labels: every position is named (0, 2, 4, 5), valid ones are not",
      raised and pos == {0, 2, 4, 5}, msg)
check("the count of offending labels is stated", raised and "4 missing/empty scaffold" in msg, msg)

raised, msg, pos, res = rejection([None] * 25)
check("long list: the first 20 positions are shown and the rest are counted",
      raised and pos >= set(range(20)) and "(5 more)" in msg, msg)

raised, msg, pos, res = rejection(["", ""])
check("only empty labels: rejected, nothing is merged into one group", raised and pos == {0, 1}, msg)

check("a generator input is validated the same way",
      rejection(x for x in ["SCAF-1", None])[0])

# -- n_folds contract (T7h): integer >= 2, bool rejected --------------------------
def nfolds(labels, n):
    try:
        return "ok", scaffold_split_indices(list(labels), n_folds=n)
    except (TypeError, ValueError) as exc:
        return type(exc).__name__, str(exc)
    except Exception as exc:  # noqa: BLE001
        return f"wrong {type(exc).__name__}", str(exc)


THREE = ["SCAF-A", "SCAF-B", "SCAF-C"]            # 3 distinct groups, enough for n_folds up to 3
for n, want in ((0, "ValueError"), (-1, "ValueError"), (1, "ValueError"), (2, "ok"), (3, "ok")):
    cls, info = nfolds(THREE, n)
    detail = info if cls != "ok" else f"folds={info}"
    check(f"n_folds={n!r} -> {want}", cls == want, detail)
    if want == "ValueError":
        check(f"n_folds={n!r} message names the value", str(n) in info, info)

for name, n in (("Python True", True), ("Python False", False), ("np.bool_", np.bool_(True)),
                ("float 2.0", 2.0), ("fractional 2.5", 2.5), ("string '2'", "2"), ("None", None)):
    cls, info = nfolds(THREE, n)
    check(f"n_folds {name} -> TypeError", cls == "TypeError", f"{cls}: {info[:70]}")

for name, n in (("np.int64", np.int64(2)), ("np.int32", np.int32(3)), ("np.uint8", np.uint8(2))):
    cls, folds = nfolds(THREE, n)
    check(f"n_folds {name} accepted and returns int(n) folds", cls == "ok" and len(folds) == int(n), f"{cls}")

# -- group count vs n_folds: a scaffold-disjoint split needs at least n_folds groups ---
for labels, n in ((["SCAF-A", "SCAF-A"], 2), (["SCAF-A", "SCAF-B"], 3),
                  (["SCAF-A", "SCAF-A", "SCAF-B"], 5)):
    cls, info = nfolds(labels, n)
    ngroups = len(set(labels))
    check(f"{ngroups} group(s), n_folds={n}: ValueError naming both counts",
          cls == "ValueError" and str(n) in info and str(ngroups) in info, info)
cls, info = nfolds([], 2)
check("empty input: explicit ValueError (zero groups < n_folds)",
      cls == "ValueError" and "0 distinct scaffold group" in info, info)

# -- valid inputs: exactly n_folds folds, each non-empty, identical to the previous algorithm ---
fixed = [
    (["SCAF-1", "SCAF-2", "SCAF-1", "SCAF-3", "SCAF-2", "SCAF-1", "SCAF-4", "SCAF-2", "SCAF-3", "SCAF-1",
      "SCAF-5"], 3, [[0, 2, 5, 9], [1, 4, 7, 10], [3, 8, 6]]),
    (["SCAF-B", "SCAF-A", "SCAF-B", " SCAF-A"], 2, [[0, 2], [3, 1]]),
    (["SCAF-A", "SCAF-B", "SCAF-C", "SCAF-D"], 2, [[0, 2], [1, 3]]),
    (["SCAF-1", "SCAF-1", "SCAF-2"], 2, [[0, 1], [2]]),                 # groups == n_folds
    (["SCAF-A", "SCAF-B", "SCAF-C", "SCAF-D", "SCAF-E"], 5, [[0], [1], [2], [3], [4]]),
]
for k, (labels, n, want) in enumerate(fixed):
    got = scaffold_split_indices(list(labels), n_folds=n)
    ok = got == want and len(got) == n and all(len(f) >= 1 for f in got)
    check(f"valid fixture {k}: exactly {n} non-empty folds, hand-written", ok, f"got={got}")

rng = random.Random(20261207)
differing, raised = [], 0
for trial in range(500):
    n_labels = rng.randint(1, 40)
    alphabet = [f"SCAF-{j}" for j in range(rng.randint(1, 12))] + [" SCAF-0", "scaf-0", "SCAF-µ"]
    labels = [rng.choice(alphabet) for _ in range(n_labels)]
    n_groups = len(set(labels))
    if n_groups < 2:
        continue
    n_folds = rng.randint(2, n_groups)              # only inputs the contract accepts
    got = scaffold_split_indices(list(labels), n_folds=n_folds)
    if got != previous_algorithm(labels, n_folds) or len(got) != n_folds or any(not f for f in got):
        differing.append((labels, n_folds, got))
check("500 random valid label lists: folds equal the previous algorithm and none is empty",
      not differing, f"differing={differing[:2]}")

labels = ["SCAF-Z", "SCAF-Y", "SCAF-Z", "SCAF-Y", "SCAF-X", "SCAF-W", "SCAF-V"]
ref = scaffold_split_indices(labels, n_folds=3)
check("seed has no effect (0, 1, 42, 12345 and default)",
      all(scaffold_split_indices(labels, n_folds=3, seed=s) == ref for s in (0, 1, 42, 12345)), f"{ref}")
check("labels are not modified by the call", labels == ["SCAF-Z", "SCAF-Y", "SCAF-Z", "SCAF-Y", "SCAF-X",
                                                        "SCAF-W", "SCAF-V"])

print(f"{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
