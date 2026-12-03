"""
Phase 0 — Preflight: report what this environment can and cannot do.

Run this first, in any new environment, before any other script. It checks
dependencies, network reachability and compute, and prints an explicit verdict
per project phase. It changes nothing.

Run:  python3 scripts/00_preflight.py
"""
from __future__ import annotations

import importlib
import json
import os
import pathlib
import platform
import shutil
import socket
import sys
import time
from urllib.parse import urlparse

ROOT = pathlib.Path(__file__).resolve().parents[1]

# (module, why the project needs it, which phase blocks without it)
REQUIRED = [
    ("numpy",     "arrays, the numpy reference simulator",        "all"),
    ("pandas",    "dataset assembly and the filter audit trail",  "1-2"),
    ("requests",  "ChEMBL REST retrieval",                        "1"),
    ("sklearn",   "classical baselines, PCA, metrics",            "5,7"),
    ("scipy",     "statistical tests",                            "9"),
    ("matplotlib", "figures",                                     "8-9"),
    ("rdkit",     "SMILES standardization, ECFP4, descriptors, "
                  "Bemis-Murcko scaffolds",                       "2,3,4"),
    ("torch",     "hybrid model training",                        "5-7"),
    ("pennylane", "quantum layer in the training pipeline",       "6"),
]
OPTIONAL = [
    ("pennylane_lightning", "faster simulation (fallback: default.qubit)"),
    ("xgboost",             "gradient-boosting baseline (or lightgbm)"),
    ("lightgbm",            "gradient-boosting baseline (or xgboost)"),
    ("selfies",             "Phase 12 candidate generation"),
    ("qiskit",              "Phase 11 hardware experiment"),
    ("qiskit_ibm_runtime",  "Phase 11 hardware experiment"),
    ("statsmodels",         "extra statistics"),
    ("tqdm",                "progress bars"),
]
HOSTS = [
    ("https://www.ebi.ac.uk/chembl/api/data/status.json", "ChEMBL API", "phase 1"),
    ("https://pypi.org/simple/", "PyPI", "installing dependencies"),
]


def probe_module(name: str) -> tuple[bool, str]:
    try:
        m = importlib.import_module(name)
        return True, str(getattr(m, "__version__", "unknown"))
    except Exception as exc:
        return False, type(exc).__name__


def probe_url(url: str, timeout: int = 20) -> tuple[bool, str]:
    """HTTPS reachability via requests if available, else a raw socket."""
    try:
        import requests
        try:
            r = requests.get(url, timeout=timeout,
                             headers={"User-Agent": "kpc2-preflight/0.1"})
            return (200 <= r.status_code < 400), f"HTTP {r.status_code}"
        except Exception as exc:
            return False, f"{type(exc).__name__}: {str(exc)[:110]}"
    except ImportError:
        host = urlparse(url).hostname or ""
        try:
            socket.create_connection((host, 443), timeout=timeout).close()
            return True, "tcp 443 open"
        except Exception as exc:
            return False, f"{type(exc).__name__}"


def main() -> int:
    print("=" * 72)
    print("PREFLIGHT — kpc2-hybrid-qml")
    print(f"utc: {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}")
    print("=" * 72)

    print(f"\npython   : {platform.python_version()} ({sys.executable})")
    print(f"platform : {platform.platform()}")
    print(f"cpu count: {os.cpu_count()}")
    try:
        total, used, free = shutil.disk_usage(ROOT)
        print(f"disk     : {free // 2**30} GiB free of {total // 2**30} GiB")
    except Exception:
        pass
    for var in ("HTTPS_PROXY", "REQUESTS_CA_BUNDLE", "SSL_CERT_FILE"):
        if os.environ.get(var):
            print(f"{var:<18}: set")

    print("\n--- required dependencies ---")
    missing_required = []
    for name, why, phase in REQUIRED:
        ok, info = probe_module(name)
        print(f"  [{'OK ' if ok else 'MISS'}] {name:<12} {info:<12} {why}")
        if not ok:
            missing_required.append((name, phase))

    print("\n--- optional dependencies ---")
    missing_optional = []
    for name, why in OPTIONAL:
        ok, info = probe_module(name)
        print(f"  [{'OK ' if ok else '-- '}] {name:<22} {info:<10} {why}")
        if not ok:
            missing_optional.append(name)

    print("\n--- network ---")
    net = {}
    for url, label, why in HOSTS:
        ok, info = probe_url(url)
        net[label] = ok
        print(f"  [{'OK ' if ok else 'FAIL'}] {label:<12} {info:<40} needed for {why}")

    print("\n" + "=" * 72)
    print("VERDICT")
    print("=" * 72)
    blocked_phases: list[str] = []
    if not net.get("ChEMBL API"):
        print("  Phase 1 (data retrieval): BLOCKED — ChEMBL API unreachable.")
        print("    Do NOT substitute invented data. Either allow the host")
        print("    www.ebi.ac.uk, or run scripts 01-03 in an environment with")
        print("    access and commit the raw JSON + provenance files.")
        blocked_phases.append("1")
    else:
        print("  Phase 1 (data retrieval): available.")

    if missing_required:
        phases = sorted({p for _, p in missing_required})
        print(f"  Phases {', '.join(phases)}: BLOCKED — missing "
              f"{', '.join(n for n, _ in missing_required)}.")
        if not net.get("PyPI"):
            print("    PyPI is also unreachable, so these cannot be installed")
            print("    here. Use an environment built from environment.yml.")
    else:
        print("  All required dependencies present.")

    runnable = ["Phase 8 gradient diagnostics (scripts/08_gradient_variance.py)",
                "simulator validation (scripts/test_numpy_sim.py)",
                "filter-chain tests (scripts/test_filters.py)"]
    print("\n  Runnable with no network and no RDKit/Torch/PennyLane:")
    for r in runnable:
        print(f"    - {r}")

    report = {
        "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "python": platform.python_version(),
        "cpu_count": os.cpu_count(),
        "missing_required": [n for n, _ in missing_required],
        "missing_optional": missing_optional,
        "network": net,
        "blocked_phases": blocked_phases,
    }
    out = ROOT / "reports" / "preflight.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2))
    print(f"\nwrote {out.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
