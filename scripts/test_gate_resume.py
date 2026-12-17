#!/usr/bin/env python3
"""
Proves the resumable n=8 hybrid validity-gate fitter in scripts/61_n8_extension.py
(`_resumable_hybrid_fit`) is BIT-IDENTICAL to the frozen one-shot training loop
`src.hybrid.model_nq.train`, whether run straight through or paused and resumed
every epoch. This is the guarantee that spanning the long gate job across
background windows changes NONE of the pre-registered D-074 / D-071 numerics.

Run:  OMP_NUM_THREADS=1 python -I -B scripts/test_gate_resume.py
"""
from __future__ import annotations

import importlib.util
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.hybrid.model_nq import HybridModelNQ, train as hybrid_train  # noqa: E402

SCRATCH = pathlib.Path("/tmp/claude-0/-home-user/cb51387f-8fdd-5c3b-8443-0704e6a5b142"
                       "/scratchpad")


def _load_runner():
    path = ROOT / "scripts" / "61_n8_extension.py"
    spec = importlib.util.spec_from_file_location("_runner61", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["_runner61"] = mod
    spec.loader.exec_module(mod)
    return mod


R = _load_runner()
N = 8
PASS = 0
FAIL = 0


def check(name, cond):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  PASS  {name}")
    else:
        FAIL += 1
        print(f"  FAIL  {name}")


def _synth(n_samples, seed):
    rng = np.random.default_rng(seed)
    X = rng.standard_normal((n_samples, N))
    y = rng.standard_normal(n_samples)
    return X, y


def _oneshot(X, y, *, init_seed, split_seed, max_epochs, patience):
    res = hybrid_train(X, y, n_qubits=N, init_seed=init_seed, split_seed=split_seed,
                       lr=1e-2, max_epochs=max_epochs, patience=patience, val_frac=0.20)
    model = HybridModelNQ(N)
    return {"ravel": model.ravel(res.params), "best_mse": res.best_inner_val_mse,
            "best_epoch": res.best_epoch, "epochs_run": res.epochs_run,
            "stopped_early": res.stopped_early}


def _resumable(X, y, *, init_seed, split_seed, max_epochs, patience, snap, budget, ckpt_every):
    import time
    if pathlib.Path(snap).exists():
        pathlib.Path(snap).unlink()
    # Run in chunks until "done"; budget=0 forces a pause after each epoch.
    while True:
        status, payload = R._resumable_hybrid_fit(
            X, y, n_qubits=N, init_seed=init_seed, split_seed=split_seed, lr=1e-2,
            max_epochs=max_epochs, patience=patience, val_frac=0.20,
            snap_path=snap, budget_s=budget, ckpt_every=ckpt_every, t0=time.perf_counter())
        if status == "done":
            break
    model = payload["model"]
    out = {"ravel": model.ravel(payload["best_params"]),
           "best_mse": payload["best_inner_val_mse"], "best_epoch": payload["best_epoch"],
           "epochs_run": payload["epochs_run"], "stopped_early": payload["stopped_early"]}
    if pathlib.Path(snap).exists():
        pathlib.Path(snap).unlink()
    return out


def _same(a, b, tag):
    check(f"{tag}: best params bit-identical",
          a["ravel"].shape == b["ravel"].shape and np.array_equal(a["ravel"], b["ravel"]))
    check(f"{tag}: best_inner_val_mse identical", a["best_mse"] == b["best_mse"])
    check(f"{tag}: best_epoch identical", a["best_epoch"] == b["best_epoch"])
    check(f"{tag}: epochs_run identical", a["epochs_run"] == b["epochs_run"])
    check(f"{tag}: stopped_early identical", a["stopped_early"] == b["stopped_early"])


def main() -> int:
    snap = str(SCRATCH / "test_gate_resume.snap.npz")
    SCRATCH.mkdir(parents=True, exist_ok=True)

    print("[1] straight resumable (never pauses) == one-shot hybrid_train, patience huge")
    X, y = _synth(60, 7)
    base = _oneshot(X, y, init_seed=123, split_seed=123, max_epochs=40, patience=10**9)
    straight = _resumable(X, y, init_seed=123, split_seed=123, max_epochs=40,
                          patience=10**9, snap=snap, budget=10**9, ckpt_every=7)
    _same(base, straight, "straight")

    print("[2] pause-every-epoch resume == one-shot, patience huge")
    paused = _resumable(X, y, init_seed=123, split_seed=123, max_epochs=40,
                        patience=10**9, snap=snap, budget=0.0, ckpt_every=10**9)
    _same(base, paused, "paused-every-epoch")

    print("[3] with EARLY STOPPING (patience small): pause-every-epoch == one-shot")
    X2, y2 = _synth(50, 99)
    base2 = _oneshot(X2, y2, init_seed=321, split_seed=321, max_epochs=300, patience=5)
    paused2 = _resumable(X2, y2, init_seed=321, split_seed=321, max_epochs=300,
                         patience=5, snap=snap, budget=0.0, ckpt_every=10**9)
    _same(base2, paused2, "early-stop")
    check("[3] actually early-stopped (exercises patience path)", base2["stopped_early"])

    print("[4] resume at a mid-run checkpoint (chunked, budget resets) == one-shot")
    # ckpt_every=3, budget tiny -> pauses at first due snapshot each call
    paused3 = _resumable(X, y, init_seed=123, split_seed=123, max_epochs=40,
                         patience=10**9, snap=snap, budget=0.0, ckpt_every=3)
    _same(base, paused3, "chunked-ckpt3")

    print(f"\n{PASS} passed, {FAIL} failed")
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
