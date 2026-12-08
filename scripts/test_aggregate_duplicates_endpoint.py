"""
Endpoint-aware duplicate aggregation (D-006) for
src/preprocess/standardize.py::aggregate_duplicates, using SYNTHETIC fixtures.

IMPORTANT: the records below are invented test fixtures with opaque made-up
keys (SYN-...). They are NOT ChEMBL data, not structures and not activity
values, and must never be used as such. The only domain strings are the
endpoint labels "IC50" and "Ki", because the function under test groups on
them. Expected values are computed independently with the statistics module.

Run:  python3 -I -B scripts/test_aggregate_duplicates_endpoint.py
"""
import pathlib
import statistics
import sys

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.preprocess.standardize import aggregate_duplicates  # noqa: E402

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


ROWS = [("SYN-A", "IC50", 6.0), ("SYN-A", "IC50", 6.4), ("SYN-A", "Ki", 7.2),
        ("SYN-A", "Ki", 7.6), ("SYN-B", "IC50", 5.8), ("SYN-B", "Ki", 6.9)]


def frame(rows, with_endpoint=True):
    if with_endpoint:
        return pd.DataFrame([dict(key=k, standard_type=e, pX=v) for k, e, v in rows])
    return pd.DataFrame([dict(key=k, pX=v) for k, _, v in rows])


def agg(df, **kw):
    return aggregate_duplicates(df, value_col="pX", key_col="key", assay_col=None, doc_col=None, **kw)


def expected(rows):
    """Independent reference: group by (key, endpoint) in plain Python."""
    groups = {}
    for k, e, v in rows:
        groups.setdefault((k, e), []).append(v)
    return {g: dict(n=len(v), median=statistics.median(v), mean=statistics.fmean(v),
                    lo=min(v), hi=max(v)) for g, v in groups.items()}


out, flagged = agg(frame(ROWS))
by = {(r.key, r.standard_type): r for r in out.itertuples(index=False)}
ref = expected(ROWS)

# -- T3a: same key, different endpoint -> separate groups --------------------
check("T3a same key, different endpoints are separate groups",
      len(out) == 4 and set(by) == {("SYN-A", "IC50"), ("SYN-A", "Ki"), ("SYN-B", "IC50"), ("SYN-B", "Ki")},
      f"groups={sorted(by)}")

# -- T3b: same key, same endpoint -> grouped together ------------------------
check("T3b same key, same endpoint duplicates are grouped",
      by[("SYN-A", "IC50")].n_records == 2 and by[("SYN-A", "Ki")].n_records == 2
      and by[("SYN-A", "IC50")].aggregation == "median" and by[("SYN-B", "IC50")].aggregation == "single",
      f"n SYN-A IC50/Ki={by[('SYN-A', 'IC50')].n_records}/{by[('SYN-A', 'Ki')].n_records}")

# -- T3c: endpoint kept in the output ---------------------------------------
# (column ORDER is an implementation detail; no column-order contract exists, so it is not asserted)
check("T3c standard_type is an output column carrying the group's endpoint",
      "standard_type" in out.columns and all(e in ("IC50", "Ki") for e in out["standard_type"]),
      f"columns={list(out.columns)}")

# -- T3d: statistics computed per endpoint only ------------------------------
stats_ok = all(by[g].n_records == r["n"] and abs(by[g].pX - r["median"]) < 1e-12
               and abs(by[g].pX_mean - r["mean"]) < 1e-12 and by[g].pX_min == r["lo"] and by[g].pX_max == r["hi"]
               and abs(by[g].pX_spread - (r["hi"] - r["lo"])) < 1e-12 for g, r in ref.items())
check("T3d per-endpoint median / mean / min / max / spread / n_records match an independent computation",
      stats_ok, f"SYN-A medians IC50={by[('SYN-A', 'IC50')].pX:.12g} Ki={by[('SYN-A', 'Ki')].pX:.12g}")
# pooled SYN-A would have spread 1.6 and be flagged; per endpoint the spreads are 0.4
check("T3d spread flagging is per endpoint (no pooled-spread flag)", flagged.empty,
      f"flagged rows={len(flagged)}")
wide = [("SYN-C", "IC50", 5.0), ("SYN-C", "IC50", 6.5), ("SYN-C", "Ki", 7.0), ("SYN-C", "Ki", 7.1)]
o2, f2 = agg(frame(wide))
check("T3d a wide spread is flagged only for its own endpoint, with the endpoint kept",
      list(zip(f2["key"], f2["standard_type"])) == [("SYN-C", "IC50")] and len(o2) == 2,
      f"flagged={list(zip(f2['key'], f2['standard_type']))}")

# -- T3e: group homogeneity ---------------------------------------------------
# each output row is one (key, endpoint) pair; no pair repeats; every input row of a
# group has that group's endpoint (checked by recomputing each group from its own rows)
pairs = list(zip(out["key"], out["standard_type"]))
homog = len(pairs) == len(set(pairs)) and all(
    by[(k, e)].n_records == sum(1 for kk, ee, _ in ROWS if kk == k and ee == e) for k, e in pairs)
check("T3e every output group holds exactly one endpoint", homog, f"pairs={pairs}")

# -- T3f: single-endpoint input, backward compatibility ----------------------
for ep in ("IC50", "Ki"):
    rows = [r for r in ROWS if r[1] == ep]
    with_col, fl_with = agg(frame(rows))
    legacy, fl_legacy = agg(frame(rows, with_endpoint=False), endpoint_col=None)
    same = with_col.drop(columns=["standard_type"]).equals(legacy) and fl_legacy.empty and fl_with.empty
    check(f"T3f only-{ep} input: endpoint-aware statistics equal the explicit key-only (endpoint_col=None) "
          f"statistics",
          same and set(with_col["standard_type"]) == {ep} and "standard_type" not in legacy.columns,
          f"groups={len(with_col)}")
opt_out, _ = agg(frame(ROWS), endpoint_col=None)
check("T3f endpoint_col=None keeps the key-only grouping (explicit opt-out)",
      len(opt_out) == 2 and "standard_type" not in opt_out.columns,
      f"groups={len(opt_out)}")

# -- T3g: missing endpoint values --------------------------------------------
for label, missing in (("None", None), ("NaN", float("nan"))):
    df = frame(ROWS + [("SYN-A", missing, 6.1)])
    try:
        agg(df)
        raised, msg = False, ""
    except ValueError as exc:
        raised, msg = True, str(exc)
    check(f"T3g a missing endpoint ({label}) raises ValueError instead of being dropped or merged",
          raised and "1 row(s)" in msg and "standard_type" in msg, msg)

# -- T3h: endpoint values are used exactly as given (no normalisation) --------
odd = [("SYN-D", "IC50", 6.0), ("SYN-D", "ic50", 6.2), ("SYN-D", "", 6.4)]
o3, _ = agg(frame(odd))
check("T3h endpoint labels are not normalised: 'IC50', 'ic50' and '' stay separate",
      sorted(o3["standard_type"]) == ["", "IC50", "ic50"] and list(o3["n_records"]) == [1, 1, 1],
      f"labels={sorted(o3['standard_type'])}")



def raises_value_error(fn):
    try:
        fn()
    except ValueError as exc:
        return True, str(exc)
    return False, "no ValueError"


# -- T3i: default endpoint column missing -> explicit error, no silent pooling --
ok, msg = raises_value_error(lambda: agg(frame(ROWS, with_endpoint=False)))
check("T3i default call without a 'standard_type' column raises ValueError (no silent key-only fallback)",
      ok and "'standard_type' not found" in msg and "endpoint_col=None" in msg, msg)

# -- T3j: explicitly named endpoint column that does not exist -> explicit error --
ok, msg = raises_value_error(lambda: agg(frame(ROWS), endpoint_col="does_not_exist"))
check("T3j endpoint_col='does_not_exist' raises ValueError even though 'standard_type' exists",
      ok and "'does_not_exist' not found" in msg, msg)

# -- T3k: custom endpoint column ----------------------------------------------
custom = pd.DataFrame([dict(key=k, endpoint=e, pX=v) for k, e, v in ROWS])
o_k, f_k = agg(custom, endpoint_col="endpoint")
by_k = {(r.key, r.endpoint): r for r in o_k.itertuples(index=False)}
check("T3k endpoint_col='endpoint' groups by (key, endpoint) with independent statistics and keeps the column",
      set(by_k) == set(ref) and "endpoint" in o_k.columns and "standard_type" not in o_k.columns
      and all(by_k[g].n_records == r["n"] and abs(by_k[g].pX - r["median"]) < 1e-12 for g, r in ref.items())
      and f_k.empty, f"groups={sorted(by_k)}")

# -- T3l: explicit key-only behaviour ------------------------------------------
pooled_ref = {k: [v for kk, _, v in ROWS if kk == k] for k in ("SYN-A", "SYN-B")}
o_l, _ = agg(frame(ROWS, with_endpoint=False), endpoint_col=None)
o_l2, _ = agg(frame(ROWS), endpoint_col=None)
by_l = {r.key: r for r in o_l.itertuples(index=False)}
check("T3l endpoint_col=None selects key-only grouping explicitly (pooled statistics, no endpoint column)",
      set(by_l) == set(pooled_ref) and "standard_type" not in o_l.columns
      and all(by_l[k].n_records == len(v) and abs(by_l[k].pX - statistics.median(v)) < 1e-12
              for k, v in pooled_ref.items())
      and o_l2.equals(o_l),
      f"SYN-A n={by_l['SYN-A'].n_records} median={by_l['SYN-A'].pX:.12g}; same with column present={o_l2.equals(o_l)}")

# -- T3m: further missing-endpoint kinds (None and NaN are covered by T3g) ------
for label, missing, dtype in (("pd.NA (object)", pd.NA, None), ("pd.NA (string dtype)", pd.NA, "string"),
                              ("pd.NaT", pd.NaT, None)):
    df = frame(ROWS + [("SYN-A", missing, 6.1)])
    if dtype:
        df["standard_type"] = df["standard_type"].astype(dtype)
    ok, msg = raises_value_error(lambda df=df: agg(df))
    check(f"T3m a missing endpoint ({label}) raises ValueError", ok and "1 row(s)" in msg, msg)

# -- T3n: metadata isolation between endpoint groups (all values valid; T6 is out of scope) --
meta = pd.DataFrame([
    dict(key="SYN-E", standard_type="IC50", pX=6.0, assay_chembl_id="SYN-AS-I1", document_chembl_id="SYN-DOC-I1",
         molecule_chembl_id="SYN-MOL-I1"),
    dict(key="SYN-E", standard_type="Ki", pX=7.0, assay_chembl_id="SYN-AS-K1", document_chembl_id="SYN-DOC-K1",
         molecule_chembl_id="SYN-MOL-K1"),
    dict(key="SYN-E", standard_type="IC50", pX=6.2, assay_chembl_id="SYN-AS-I2", document_chembl_id="SYN-DOC-I2",
         molecule_chembl_id="SYN-MOL-I2"),
    dict(key="SYN-E", standard_type="Ki", pX=7.1, assay_chembl_id="SYN-AS-K2", document_chembl_id="SYN-DOC-K2",
         molecule_chembl_id="SYN-MOL-K2"),
])
o_n, _ = aggregate_duplicates(meta, value_col="pX", key_col="key")
by_n = {r["standard_type"]: r for r in o_n.to_dict("records")}
want_n = {ep: dict(assay_ids="|".join(sorted(meta.loc[meta.standard_type == ep, "assay_chembl_id"])),
                   document_ids="|".join(sorted(meta.loc[meta.standard_type == ep, "document_chembl_id"])),
                   contributing_molecule_ids="|".join(sorted(meta.loc[meta.standard_type == ep, "molecule_chembl_id"])),
                   n_assays=2, n_documents=2) for ep in ("IC50", "Ki")}
iso = all(by_n[ep][f] == v for ep, fields in want_n.items() for f, v in fields.items())
check("T3n assay_ids / document_ids / contributing_molecule_ids and their counts stay within each endpoint group",
      sorted(by_n) == ["IC50", "Ki"] and iso,
      f"IC50 assays={by_n['IC50']['assay_ids']}; Ki assays={by_n['Ki']['assay_ids']}")

# -- T3o: output schema (presence and values, not order) -----------------------
o_o, f_o = agg(frame(wide))
check("T3o standard_type is present with the input's values in both the aggregated and the flagged output",
      "standard_type" in o_o.columns and "standard_type" in f_o.columns
      and sorted(o_o["standard_type"]) == ["IC50", "Ki"] and list(f_o["standard_type"]) == ["IC50"]
      and o_o["standard_type"].map(type).eq(str).all(),
      f"aggregated={sorted(o_o['standard_type'])}; flagged={list(f_o['standard_type'])}")

# -- T6 (with T3): provenance and representative isolation between endpoint groups, with excluded rows --
# expected strings, counts and positions are written by hand from the T6 contract
iso_rows = [
    # pos  endpoint  pX         assay        document      molecule
    ("Ki",   "SYN-BAD", "SYN-AS-X1", "SYN-DOC-X1", "SYN-MOL-X1"),  # 0 Ki excluded (first row of the key)
    ("IC50", 6.0,       "SYN-AS-I1", "SYN-DOC-I1", "SYN-MOL-I1"),  # 1 IC50 used -> IC50 representative
    ("Ki",   7.0,       "SYN-AS-K1", "SYN-DOC-K1", "SYN-MOL-K1"),  # 2 Ki used -> Ki representative
    ("IC50", None,      "SYN-AS-X2", "SYN-DOC-X2", "SYN-MOL-X2"),  # 3 IC50 excluded
    ("IC50", 6.2,       "SYN-AS-I2", "SYN-DOC-K1", "SYN-MOL-I2"),  # 4 IC50 used; shares a doc id with Ki row 2
    ("Ki",   7.1,       "SYN-AS-K1", "SYN-DOC-K2", "SYN-MOL-K2"),  # 5 Ki used; repeats assay K1
]
iso_want = {
    "IC50": dict(assay_ids="SYN-AS-I1|SYN-AS-I2", n_assays=2, document_ids="SYN-DOC-I1|SYN-DOC-K1", n_documents=2,
                 contributing_molecule_ids="SYN-MOL-I1|SYN-MOL-I2", representative_row_position=1,
                 molecule_chembl_id="SYN-MOL-I1", n_records=2),
    "Ki": dict(assay_ids="SYN-AS-K1", n_assays=1, document_ids="SYN-DOC-K1|SYN-DOC-K2", n_documents=2,
               contributing_molecule_ids="SYN-MOL-K1|SYN-MOL-K2", representative_row_position=2,
               molecule_chembl_id="SYN-MOL-K1", n_records=2),
}
for ep_col in ("standard_type", "SYN_endpoint"):
    iso = pd.DataFrame([dict(key="SYN-E", pX=v, assay_chembl_id=a, document_chembl_id=d, molecule_chembl_id=m,
                             **{ep_col: e}) for e, v, a, d, m in iso_rows])
    kw = {} if ep_col == "standard_type" else {"endpoint_col": ep_col}
    o_iso, _ = aggregate_duplicates(iso, value_col="pX", key_col="key", **kw)
    got = {r[ep_col]: {f: r[f] for f in iso_want["IC50"]} for r in o_iso.to_dict("records")}
    check(f"T6 endpoint isolation ({'default' if not kw else 'custom'} column '{ep_col}'): exact provenance, counts "
          f"and representative per (key, endpoint); excluded and other-endpoint ids absent",
          got == iso_want, f"{got}")

print(f"{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
