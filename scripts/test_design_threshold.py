"""
Regression tests for scripts/06_design_threshold.py (the D-052 design-derived
threshold) using SYNTHETIC / analytic checks. No network, no files required.

These prove the derivation is (a) mechanical and reproducible, (b) built ONLY
from D-050 protocol parameters + pre-specified conventional statistics, and
(c) free of any reference to a real candidate count (the contamination guard).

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


# -- bh_sizing_alpha --------------------------------------------------------
check("bh_sizing_alpha halves for k=2", mod.bh_sizing_alpha(0.05, 2) == 0.025)
check("bh_sizing_alpha k=3", abs(mod.bh_sizing_alpha(0.05, 3) - 0.05 / 3) < 1e-12)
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

# -- paired_sample_size -----------------------------------------------------
n = mod.paired_sample_size(0.5, 0.05 / 3, 0.80)
check("paired_sample_size(dz=0.5, a=0.05/3, power=0.8) == 42", n == 42, f"got {n}")
check("paired_sample_size smaller for larger dz",
      mod.paired_sample_size(0.8, 0.05 / 3, 0.80) < mod.paired_sample_size(0.5, 0.05 / 3, 0.80))
check("paired_sample_size larger for larger dz (0.3>0.5 count)",
      mod.paired_sample_size(0.3, 0.05 / 3, 0.80) > mod.paired_sample_size(0.5, 0.05 / 3, 0.80))
check("paired_sample_size larger for smaller alpha_eff",
      mod.paired_sample_size(0.5, 0.01, 0.80) > mod.paired_sample_size(0.5, 0.05, 0.80))
check("paired_sample_size returns int", isinstance(n, int))
for bad in [(0.0, 0.05, 0.8), (-1.0, 0.05, 0.8)]:
    try:
        mod.paired_sample_size(*bad); check(f"paired_sample_size rejects dz={bad[0]}", False)
    except ValueError:
        check(f"paired_sample_size rejects dz={bad[0]}", True)
try:
    mod.paired_sample_size(0.5, 0.05, 1.0); check("paired_sample_size rejects power=1.0", False)
except ValueError:
    check("paired_sample_size rejects power=1.0", True)

# -- min_training_pool ------------------------------------------------------
check("min_training_pool(100, 0.5) == 200", mod.min_training_pool(100, 0.5) == 200)
check("min_training_pool ceilings (100,0.75)==134", mod.min_training_pool(100, 0.75) == 134)
try:
    mod.min_training_pool(100, 1.0); check("min_training_pool rejects rho=1.0 (degenerate)", False)
except ValueError:
    check("min_training_pool rejects rho=1.0 (degenerate)", True)
for bad_rho in [0.0, -0.5, 1.5]:
    try:
        mod.min_training_pool(100, bad_rho); check(f"min_training_pool rejects rho={bad_rho}", False)
    except ValueError:
        check(f"min_training_pool rejects rho={bad_rho}", True)
for bad_n in [0, -5, True]:
    try:
        mod.min_training_pool(bad_n, 0.5); check(f"min_training_pool rejects n={bad_n!r}", False)
    except ValueError:
        check(f"min_training_pool rejects n={bad_n!r}", True)

# -- derive_threshold (the pre-specified base case) -------------------------
d = mod.derive_threshold()
check("base curve points == [25,50,100]", d["curve_points_used"] == [25, 50, 100])
check("base n_max == 100", d["n_max_curve_point"] == 100)
check("base n_test_min == 42", d["n_test_min"] == 42, f"got {d['n_test_min']}")
check("base n_train_pool_min == 200", d["n_train_pool_min"] == 200)
check("base THRESHOLD == 242", d["threshold_min_usable_compounds"] == 242,
      f"got {d['threshold_min_usable_compounds']}")
check("base threshold == pool + test",
      d["threshold_min_usable_compounds"] == d["n_train_pool_min"] + d["n_test_min"])
check("prespecified echoed (dz=0.5, rho=0.5, k=3, power=0.8)",
      d["prespecified"] == {"power": 0.80, "mdes_dz": 0.5,
                            "k_min_curve_points": 3, "max_subsample_fraction_rho": 0.5})

# -- monotonicity -----------------------------------------------------------
t3 = mod.derive_threshold(k_min=3)["threshold_min_usable_compounds"]
t4 = mod.derive_threshold(k_min=4)["threshold_min_usable_compounds"]
t5 = mod.derive_threshold(k_min=5)["threshold_min_usable_compounds"]
check("threshold increases with k_min", t3 < t4 < t5, f"{t3},{t4},{t5}")
check("k_min grid exact (242,445,847)", (t3, t4, t5) == (242, 445, 847), f"{t3},{t4},{t5}")
check("larger dz lowers threshold",
      mod.derive_threshold(mdes_dz=0.8)["threshold_min_usable_compounds"] <
      mod.derive_threshold(mdes_dz=0.5)["threshold_min_usable_compounds"])
check("smaller rho raises threshold",
      mod.derive_threshold(rho=0.25)["threshold_min_usable_compounds"] >
      mod.derive_threshold(rho=0.5)["threshold_min_usable_compounds"])

# -- validation of derive_threshold -----------------------------------------
for bad_k in [0, 6, True, 2.5]:
    try:
        mod.derive_threshold(k_min=bad_k); check(f"derive_threshold rejects k_min={bad_k!r}", False)
    except ValueError:
        check(f"derive_threshold rejects k_min={bad_k!r}", True)
try:
    mod.derive_threshold(n_repeats=1); check("derive_threshold rejects n_repeats=1", False)
except ValueError:
    check("derive_threshold rejects n_repeats=1", True)

# -- determinism ------------------------------------------------------------
check("derive_threshold deterministic",
      mod.derive_threshold() == mod.derive_threshold())

# -- sensitivity disclosure shape + values ----------------------------------
s = mod.sensitivity()
check("sensitivity dz 0.5 == 242", s["dz"][0.5] == 242)
check("sensitivity dz 0.3 == 317", s["dz"][0.3] == 317)
check("sensitivity rho 0.5 == 242", s["rho"][0.5] == 242)
check("sensitivity rho 0.75 == 176", s["rho"][0.75] == 176)
check("sensitivity k_min 5 == 847", s["k_min"][5] == 847)

# -- CONTAMINATION GUARD: source references no real candidate count ---------
src = _SRC.read_text()
check("source does not contain the literal AmpC count 199", "199" not in src)
for tok in ["AmpC", "ampc", "CHEMBL2026", "CHEMBL"]:
    check(f"source does not reference {tok!r} (no real candidate)", tok not in src)

print(f"\n{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
