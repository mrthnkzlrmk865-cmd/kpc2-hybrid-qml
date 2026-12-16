"""
Regression tests for scripts/06_design_threshold.py — the D-054 CORRECTED
design-derived threshold (supersedes the buggy D-052 derivation). Synthetic /
analytic only; no network, no files.

They prove: (1) the three quantities are computed separately and correctly;
(2) the threshold = training pool + test set and EXCLUDES the required-repeats
count R; (3) the old bug is gone — the threshold no longer depends on the
effect size dz, and `n_repeats` now actually affects the output; (4) the
derivation references no real count (contamination guard).

Run:  python3 -I -B scripts/test_design_threshold.py
"""
import importlib.util
import math
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

_SRC = ROOT / "scripts" / "06_design_threshold.py"
_spec = importlib.util.spec_from_file_location("design_threshold", _SRC)
mod = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mod)

results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


A_EFF = 0.05 / 3  # BH bound for k_min=3

# -- bh_sizing_alpha --------------------------------------------------------
check("bh_sizing_alpha halves for k=2", mod.bh_sizing_alpha(0.05, 2) == 0.025)
check("bh_sizing_alpha k=3", abs(mod.bh_sizing_alpha(0.05, 3) - A_EFF) < 1e-12)
for bad in [(0.0, 3), (1.0, 3), (-0.1, 3)]:
    try:
        mod.bh_sizing_alpha(*bad); check(f"bh_sizing_alpha rejects alpha={bad[0]}", False)
    except ValueError:
        check(f"bh_sizing_alpha rejects alpha={bad[0]}", True)
for bad_k in [0, -1, True, 2.5]:
    try:
        mod.bh_sizing_alpha(0.05, bad_k); check(f"bh_sizing_alpha rejects k={bad_k!r}", False)
    except ValueError:
        check(f"bh_sizing_alpha rejects k={bad_k!r}", True)

# -- (a) required_pairs = REPEATS (this is where 42 belongs) -----------------
R = mod.required_pairs(0.5, A_EFF, 0.80)
check("required_pairs(0.5, 0.05/3, 0.8) == 42 (repeats, not compounds)", R == 42, f"got {R}")
check("required_pairs smaller for larger dz",
      mod.required_pairs(0.8, A_EFF, 0.80) < mod.required_pairs(0.5, A_EFF, 0.80))
check("required_pairs larger for smaller dz",
      mod.required_pairs(0.3, A_EFF, 0.80) > mod.required_pairs(0.5, A_EFF, 0.80))
check("required_pairs returns int", isinstance(R, int))
for bad in [(0.0, 0.05, 0.8), (-1.0, 0.05, 0.8)]:
    try:
        mod.required_pairs(*bad); check(f"required_pairs rejects dz={bad[0]}", False)
    except ValueError:
        check(f"required_pairs rejects dz={bad[0]}", True)

# -- detectable_effect (exposes the D-050 10-repeat flaw, D-055) ------------
dz10 = mod.detectable_effect(10, A_EFF, 0.80)
check("detectable_effect(10) ~ 1.0232 (only large effects)", abs(dz10 - 1.0232) < 1e-3, f"got {dz10:.4f}")
check("detectable_effect(42) ~ 0.499 (<=0.5, consistent with required_pairs)",
      abs(mod.detectable_effect(42, A_EFF, 0.80) - 0.4993) < 1e-3)
check("detectable_effect decreases with more pairs",
      mod.detectable_effect(40, A_EFF, 0.80) > mod.detectable_effect(80, A_EFF, 0.80))
for bad_n in [1, 0, -3, True, 2.5]:
    try:
        mod.detectable_effect(bad_n, A_EFF, 0.80); check(f"detectable_effect rejects n_pairs={bad_n!r}", False)
    except ValueError:
        check(f"detectable_effect rejects n_pairs={bad_n!r}", True)

# -- (b) test_set_size_for_precision (NOT the paired-pair formula) ----------
nt = mod.test_set_size_for_precision(0.10, 0.25, 0.95)
check("test_set_size_for_precision(0.10, 0.25, 0.95) == 97", nt == 97, f"got {nt}")
check("test set larger for tighter CI", mod.test_set_size_for_precision(0.05, 0.25, 0.95) >
      mod.test_set_size_for_precision(0.10, 0.25, 0.95))
check("test set larger for higher confidence", mod.test_set_size_for_precision(0.10, 0.25, 0.99) >
      mod.test_set_size_for_precision(0.10, 0.25, 0.95))
for bad in [(0.0, 0.25, 0.95), (0.10, 0.0, 0.95), (0.10, 0.25, 1.0), (0.10, 0.25, 0.0)]:
    try:
        mod.test_set_size_for_precision(*bad); check(f"test_set_size rejects {bad}", False)
    except ValueError:
        check(f"test_set_size rejects {bad}", True)

# -- (c) min_training_pool ---------------------------------------------------
check("min_training_pool(100, 0.5) == 200", mod.min_training_pool(100, 0.5) == 200)
check("min_training_pool ceilings (100,0.75)==134", mod.min_training_pool(100, 0.75) == 134)
for bad_rho in [1.0, 0.0, -0.5, 1.5]:
    try:
        mod.min_training_pool(100, bad_rho); check(f"min_training_pool rejects rho={bad_rho}", False)
    except ValueError:
        check(f"min_training_pool rejects rho={bad_rho}", True)

# -- derive_threshold: the corrected base case ------------------------------
d = mod.derive_threshold()
check("base curve points == [25,50,100]", d["curve_points_used"] == [25, 50, 100])
check("base required_repeats R == 42", d["required_repeats"] == 42, f"got {d['required_repeats']}")
check("base n_test_min == 97", d["n_test_min"] == 97, f"got {d['n_test_min']}")
check("base n_train_pool_min == 200", d["n_train_pool_min"] == 200)
check("base THRESHOLD == 297", d["threshold_min_usable_compounds"] == 297,
      f"got {d['threshold_min_usable_compounds']}")
check("threshold == pool + test",
      d["threshold_min_usable_compounds"] == d["n_train_pool_min"] + d["n_test_min"])
check("threshold EXCLUDES required repeats R (regression vs D-052 bug)",
      d["threshold_min_usable_compounds"] != d["n_train_pool_min"] + d["n_test_min"] + d["required_repeats"])
check("training pool alone (200) already exceeds 199 -> STOP robust to test-set criterion",
      d["n_train_pool_min"] > 199)
check("rule marked as superseding D-052", d["rule"] == "D-054" and d["supersedes"] == "D-052")

# -- OLD BUG GONE: threshold must NOT depend on dz --------------------------
check("threshold independent of dz (0.3 vs 0.8) — old bug fixed",
      mod.derive_threshold(mdes_dz=0.3)["threshold_min_usable_compounds"] ==
      mod.derive_threshold(mdes_dz=0.8)["threshold_min_usable_compounds"] == 297)
check("required_repeats DOES depend on dz",
      mod.derive_threshold(mdes_dz=0.3)["required_repeats"] !=
      mod.derive_threshold(mdes_dz=0.8)["required_repeats"])

# -- n_repeats is now USED (the other half of the bug) ----------------------
check("n_repeats=10 -> repeats_sufficient False (10 < 42)",
      mod.derive_threshold(n_repeats=10)["repeats_sufficient"] is False)
check("n_repeats=42 -> repeats_sufficient True",
      mod.derive_threshold(n_repeats=42)["repeats_sufficient"] is True)
check("n_repeats changes dz_detectable (was ignored in D-052)",
      mod.derive_threshold(n_repeats=10)["dz_detectable_at_D050_n_repeats"] !=
      mod.derive_threshold(n_repeats=50)["dz_detectable_at_D050_n_repeats"])
check("n_repeats does NOT change the threshold (data cost only)",
      mod.derive_threshold(n_repeats=10)["threshold_min_usable_compounds"] ==
      mod.derive_threshold(n_repeats=50)["threshold_min_usable_compounds"])

# -- monotonicity of threshold ----------------------------------------------
t3 = mod.derive_threshold(k_min=3)["threshold_min_usable_compounds"]
t4 = mod.derive_threshold(k_min=4)["threshold_min_usable_compounds"]
t5 = mod.derive_threshold(k_min=5)["threshold_min_usable_compounds"]
check("threshold increases with k_min", t3 < t4 < t5, f"{t3},{t4},{t5}")
check("threshold decreases with larger rho",
      mod.derive_threshold(rho=0.25)["threshold_min_usable_compounds"] >
      mod.derive_threshold(rho=0.5)["threshold_min_usable_compounds"])
check("threshold decreases with wider CI half-width",
      mod.derive_threshold(ci_halfwidth=0.15)["threshold_min_usable_compounds"] <
      mod.derive_threshold(ci_halfwidth=0.05)["threshold_min_usable_compounds"])

# -- validation --------------------------------------------------------------
for bad_k in [0, 6, True, 2.5]:
    try:
        mod.derive_threshold(k_min=bad_k); check(f"derive_threshold rejects k_min={bad_k!r}", False)
    except ValueError:
        check(f"derive_threshold rejects k_min={bad_k!r}", True)
try:
    mod.derive_threshold(n_repeats=1); check("derive_threshold rejects n_repeats=1", False)
except ValueError:
    check("derive_threshold rejects n_repeats=1", True)
check("derive_threshold deterministic", mod.derive_threshold() == mod.derive_threshold())

# -- sensitivity disclosure --------------------------------------------------
s = mod.sensitivity()
check("sensitivity base threshold 297", s["_base_threshold"] == 297)
check("sensitivity base R 42", s["_base_required_repeats"] == 42)
check("sensitivity threshold_by_rho 0.5 == 297", s["threshold_by_rho"][0.5] == 297)
check("sensitivity threshold_by_k_min 5 larger than 3", s["threshold_by_k_min"][5] > s["threshold_by_k_min"][3])
check("sensitivity R_by_dz 0.3 > 0.8", s["R_by_dz"][0.3] > s["R_by_dz"][0.8])

# -- CONTAMINATION GUARD: source references no real candidate count ---------
src = _SRC.read_text()
check("source does not contain the AmpC count 199", "199" not in src)
for tok in ["AmpC", "ampc", "CHEMBL2026", "CHEMBL"]:
    check(f"source does not reference {tok!r}", tok not in src)

print(f"\n{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
