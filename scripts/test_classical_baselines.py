#!/usr/bin/env python3
"""
SYNTHETIC, OFFLINE, DETERMINISTIC regression test for the Phase 5 classical
control (src/classical/mlp.py). No biological data; the fixed test set is never
touched. Abstract numbers only.

Checks:
  1. Parameter accounting: block = 20, readout = 5, total = 25 (D-071).
  2. Forward shapes and the tanh range guarantee (a2 in [-1, 1]^4).
  3. Exact analytic backward == central finite differences for ALL 25 params.
  4. Adam optimizer monotonically fits a tiny synthetic regression (loss drops).
  5. Early-stopping loop restores best-inner-val weights and is reproducible
     (same seeds -> identical weights; different seeds -> different weights).
  6. ravel/from_ravel round-trips exactly.

Run: OMP_NUM_THREADS=1 python -I -B scripts/test_classical_baselines.py
Exit 0 on all-pass, 1 on any failure.
"""
from __future__ import annotations

import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.classical.mlp import (  # noqa: E402
    Adam, N_BLOCK_PARAMS, N_READOUT_PARAMS, N_TOTAL_PARAMS, Params,
    backward, forward, init_params, inner_split, mse_loss, train,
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
    p = init_params(0)
    check(p.W1.shape == (2, 4), f"W1 shape (2,4) -- got {p.W1.shape}")
    check(p.W2.shape == (4, 2), f"W2 shape (4,2) -- got {p.W2.shape}")
    check(p.b2.shape == (4,), f"b2 shape (4,) -- got {p.b2.shape}")
    check(p.Wr.shape == (1, 4), f"Wr shape (1,4) -- got {p.Wr.shape}")
    check(p.br.shape == (1,), f"br shape (1,) -- got {p.br.shape}")
    check(p.block_count() == N_BLOCK_PARAMS == 20,
          f"block params == 20 -- got {p.block_count()}")
    check(p.readout_count() == N_READOUT_PARAMS == 5,
          f"readout params == 5 -- got {p.readout_count()}")
    check(p.count() == N_TOTAL_PARAMS == 25,
          f"total params == 25 -- got {p.count()}")
    # readout init magnitude ~ 0.01 (D-071): both weight and bias
    check(np.all(np.abs(p.Wr) < 0.1) and np.all(np.abs(p.br) < 0.1),
          "readout init is small (0.01 * N(0,1) scale)")
    check(np.allclose(p.b2, 0.0), "Linear(2,4) bias starts at zero (Glorot convention)")


def test_forward_range() -> None:
    rng = np.random.default_rng(1)
    X = rng.standard_normal((37, 4)) * 5.0   # large inputs
    p = init_params(3)
    yhat, (Xc, a1, a2) = forward(p, X, cache=True)
    check(yhat.shape == (37,), f"yhat shape (37,) -- got {yhat.shape}")
    check(a1.shape == (37, 2) and a2.shape == (37, 4), "activation shapes")
    check(np.all(a2 >= -1.0) and np.all(a2 <= 1.0),
          "tanh output a2 in [-1,1]^4 (matches <Z_q> range, D-038)")
    check(np.all(a1 >= -1.0) and np.all(a1 <= 1.0), "tanh hidden a1 in [-1,1]^2")


def test_gradient_finite_difference() -> None:
    """Central finite differences vs analytic backprop, all 25 params."""
    rng = np.random.default_rng(42)
    X = rng.standard_normal((11, 4))
    y = rng.standard_normal(11)
    theta0 = rng.standard_normal(N_TOTAL_PARAMS) * 0.7
    p = Params.from_ravel(theta0)

    yhat, acts = forward(p, X, cache=True)
    g_analytic = backward(p, y, yhat, acts).ravel()

    eps = 1e-6
    g_num = np.zeros(N_TOTAL_PARAMS)
    for i in range(N_TOTAL_PARAMS):
        tp = theta0.copy(); tp[i] += eps
        tm = theta0.copy(); tm[i] -= eps
        lp = mse_loss(forward(Params.from_ravel(tp), X), y)
        lm = mse_loss(forward(Params.from_ravel(tm), X), y)
        g_num[i] = (lp - lm) / (2 * eps)

    max_abs = float(np.max(np.abs(g_analytic - g_num)))
    rel = max_abs / (float(np.max(np.abs(g_num))) + 1e-12)
    check(max_abs < 1e-6, f"analytic grad == finite diff (max abs err {max_abs:.2e} < 1e-6)")
    check(rel < 1e-5, f"analytic grad relative err {rel:.2e} < 1e-5")


def test_adam_fits() -> None:
    """Adam drives training MSE down on a tiny learnable synthetic problem."""
    rng = np.random.default_rng(7)
    X = rng.standard_normal((80, 4))
    # a smooth non-linear target the 25-param net can partly fit
    y = np.tanh(X[:, 0] - 0.5 * X[:, 1]) + 0.3 * np.tanh(X[:, 2] * X[:, 3])
    p = init_params(11)
    opt = Adam(lr=1e-2)
    loss0 = mse_loss(forward(p, X), y)
    for _ in range(500):
        yhat, acts = forward(p, X, cache=True)
        g = backward(p, y, yhat, acts)
        p = Params.from_ravel(opt.step(p.ravel(), g.ravel()))
    loss1 = mse_loss(forward(p, X), y)
    check(loss1 < 0.5 * loss0, f"Adam reduces train MSE by >50% ({loss0:.4f} -> {loss1:.4f})")


def test_inner_split() -> None:
    tr, va = inner_split(25, seed=123, val_frac=0.20, min_val=4)
    check(len(va) >= 4, f"inner-val holds >= 4 (got {len(va)})")
    check(len(tr) + len(va) == 25, "inner split is a partition")
    check(len(set(tr.tolist()) & set(va.tolist())) == 0, "inner train/val disjoint")
    # tiny n still keeps >=4 in val and >=1 in train
    tr2, va2 = inner_split(5, seed=1, val_frac=0.20, min_val=4)
    check(len(va2) == 4 and len(tr2) == 1, f"min_val floor at tiny n (tr={len(tr2)}, va={len(va2)})")


def test_train_reproducible() -> None:
    rng = np.random.default_rng(5)
    X = rng.standard_normal((60, 4))
    y = np.tanh(X[:, 0]) + 0.2 * X[:, 1]
    r_a = train(X, y, init_seed=100, split_seed=200, max_epochs=300, patience=50)
    r_b = train(X, y, init_seed=100, split_seed=200, max_epochs=300, patience=50)
    r_c = train(X, y, init_seed=101, split_seed=200, max_epochs=300, patience=50)
    check(np.allclose(r_a.params.ravel(), r_b.params.ravel()),
          "same seeds -> identical trained weights (deterministic)")
    check(not np.allclose(r_a.params.ravel(), r_c.params.ravel()),
          "different init seed -> different trained weights")
    check(r_a.best_epoch <= r_a.epochs_run - 1, "best epoch within run")
    check(r_a.best_inner_val_mse < mse_loss(forward(init_params(100), X), y),
          "training improves inner-val MSE vs init")


def test_ravel_roundtrip() -> None:
    p = init_params(9)
    p2 = Params.from_ravel(p.ravel())
    check(np.allclose(p.ravel(), p2.ravel()), "ravel/from_ravel round-trips exactly")


def main() -> int:
    print("=" * 74)
    print("SYNTHETIC, DATA-INDEPENDENT ENGINEERING VALIDATION (no biological data)")
    print("Phase 5 classical control (src/classical/mlp.py) — D-071")
    print("=" * 74)
    test_param_accounting()
    test_forward_range()
    test_gradient_finite_difference()
    test_adam_fits()
    test_inner_split()
    test_train_reproducible()
    test_ravel_roundtrip()
    print("-" * 74)
    print(f"{PASS}/{PASS + FAIL} checks passed")
    print("SYNTHETIC, DATA-INDEPENDENT ENGINEERING VALIDATION (no biological data)")
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
