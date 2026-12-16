#!/usr/bin/env python3
"""
SYNTHETIC, OFFLINE, DETERMINISTIC regression test for the Phase 6 hybrid model
(src/hybrid/model.py). Abstract numbers, no biological data; the fixed test set
is never touched.

Checks:
  1. Parameter accounting: 20 circuit + 5 readout = 25 (D-071).
  2. Prediction shape; expectations in [-1, 1]^4.
  3. Exact MSE gradient (chain rule through readout + parameter-shift Jacobian)
     == central finite differences for ALL 25 params.
  4. Adam reduces training MSE on a tiny synthetic problem.
  5. train() is reproducible (same seeds -> identical weights; different init
     seed -> different weights) and only the 20 trainable circuit slots move
     (the 4 inert final-layer omega stay put).

Run: OMP_NUM_THREADS=1 python -I -B scripts/test_hybrid_model.py
Exit 0 on all-pass, 1 on any failure.
"""
from __future__ import annotations

import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.classical.mlp import Adam, mse_loss  # noqa: E402
from src.hybrid.model import (  # noqa: E402
    HybridModel, N_CIRCUIT_TRAINABLE, N_READOUT_PARAMS, N_TOTAL_PARAMS, train,
)

PASS = 0
FAIL = 0


def check(cond: bool, msg: str) -> None:
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"[PASS] {msg}")
    else:
        FAIL += 1
        print(f"[FAIL] {msg}")


def test_param_accounting() -> None:
    m = HybridModel()
    p = m.init_params(0)
    v = m.ravel(p)
    check(N_CIRCUIT_TRAINABLE == 20 and N_READOUT_PARAMS == 5 and N_TOTAL_PARAMS == 25,
          "constants 20 + 5 = 25")
    check(v.size == 25, f"flat param vector size 25 -- got {v.size}")
    check(len(m.trainable) == 20, f"circuit trainable 20 -- got {len(m.trainable)}")
    # round-trip
    p2 = m.unravel(v, p)
    check(np.allclose(m.ravel(p2), v), "ravel/unravel round-trips")


def test_forward_range() -> None:
    m = HybridModel()
    rng = np.random.default_rng(1)
    X = rng.standard_normal((13, 4)) * 3.0
    p = m.init_params(2)
    z = m.expectations(p, X)
    check(z.shape == (13, 4), f"expectations shape (13,4) -- got {z.shape}")
    check(np.all(z >= -1 - 1e-12) and np.all(z <= 1 + 1e-12), "expectations in [-1,1]^4")
    yhat = m.predict(p, X)
    check(yhat.shape == (13,), f"prediction shape (13,) -- got {yhat.shape}")


def test_gradient_finite_difference() -> None:
    m = HybridModel()
    rng = np.random.default_rng(42)
    X = rng.standard_normal((10, 4)); y = rng.standard_normal(10)
    p = m.init_params(7)
    p.w_full += 0.4 * rng.standard_normal(p.w_full.shape)
    p.Wr += 0.3 * rng.standard_normal(p.Wr.shape)
    g = m.grad(p, X, y)
    v0 = m.ravel(p)

    def loss_at(v):
        return mse_loss(m.predict(m.unravel(v, p), X), y)

    eps = 1e-6
    gnum = np.zeros(25)
    for i in range(25):
        vp = v0.copy(); vp[i] += eps
        vm = v0.copy(); vm[i] -= eps
        gnum[i] = (loss_at(vp) - loss_at(vm)) / (2 * eps)
    max_abs = float(np.max(np.abs(g - gnum)))
    check(max_abs < 1e-6, f"MSE grad == finite diff, all 25 params (max abs err {max_abs:.2e})")


def test_adam_fits() -> None:
    m = HybridModel()
    rng = np.random.default_rng(7)
    X = rng.standard_normal((60, 4))
    y = 0.5 * np.tanh(X[:, 0]) - 0.3 * np.tanh(X[:, 1])
    p = m.init_params(3)
    opt = Adam(lr=1e-2)
    loss0 = mse_loss(m.predict(p, X), y)
    for _ in range(300):
        g = m.grad(p, X, y)
        p = m.unravel(opt.step(m.ravel(p), g), p)
    loss1 = mse_loss(m.predict(p, X), y)
    check(loss1 < loss0, f"Adam reduces train MSE ({loss0:.4f} -> {loss1:.4f})")


def test_train_reproducible_and_inert() -> None:
    m = HybridModel()
    rng = np.random.default_rng(5)
    X = rng.standard_normal((50, 4)); y = np.tanh(X[:, 0])
    ra = train(X, y, init_seed=100, split_seed=200, max_epochs=120, patience=40)
    rb = train(X, y, init_seed=100, split_seed=200, max_epochs=120, patience=40)
    rc = train(X, y, init_seed=101, split_seed=200, max_epochs=120, patience=40)
    check(np.allclose(m.ravel(ra.params), m.ravel(rb.params)),
          "same seeds -> identical trained weights")
    check(not np.allclose(m.ravel(ra.params), m.ravel(rc.params)),
          "different init seed -> different trained weights")
    # the 4 inert final-layer omega (l=L-1, q, k=2) must never move from init
    p0 = m.init_params(100)
    inert = [(1, q, 2) for q in range(4)]
    moved = any(abs(ra.params.w_full[idx] - p0.w_full[idx]) > 1e-12 for idx in inert)
    check(not moved, "inert final-layer omega stay at init (never trained)")


def main() -> int:
    print("=" * 74)
    print("SYNTHETIC, DATA-INDEPENDENT ENGINEERING VALIDATION (no biological data)")
    print("Phase 6 hybrid model (src/hybrid/model.py) — D-071")
    print("=" * 74)
    test_param_accounting()
    test_forward_range()
    test_gradient_finite_difference()
    test_adam_fits()
    test_train_reproducible_and_inert()
    print("-" * 74)
    print(f"{PASS}/{PASS + FAIL} checks passed")
    print("SYNTHETIC, DATA-INDEPENDENT ENGINEERING VALIDATION (no biological data)")
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
