#!/usr/bin/env python3
"""
Phase 7 (D-074) — n=8 parity proof for the vectorized fast path.

The Phase-6 proof (scripts/test_hybrid_vectorized_parity.py) covered n=4. The
D-074 extension runs architecture F at n=8, so the SAME fast path must be
re-proven at n=8 BEFORE the extension is trusted. Checks (all synthetic,
data-independent, deterministic; python -I -B):

  1. vectorized forward == frozen ReferenceCircuit (per-sample) at n=8;
  2. exact adjoint Jacobian == parameter-shift Jacobian at n=8;
  3. single-sweep VJP == cotangent . adjoint-Jacobian at n=8;
  4. vectorized forward == PennyLane QNode (parameter-shift) at n=8;
  5. full-MSE gradient over all 49 params == central finite differences.

No biological data is read.
"""
from __future__ import annotations

import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.quantum.reference_circuit import ARCHITECTURES, ReferenceCircuit  # noqa: E402
from src.hybrid.vectorized_circuit import VectorizedCircuit                # noqa: E402

N, L, B = 8, 2, 6
RTOL = 1e-9
PASS = 0
FAIL = 0


def check(cond: bool, msg: str) -> None:
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  PASS  {msg}")
    else:
        FAIL += 1
        print(f"  FAIL  {msg}")


def _spec() -> ReferenceCircuit:
    return ReferenceCircuit(N, L, **ARCHITECTURES["F_corr_range1_2p"])


def test_forward_vs_reference() -> None:
    rng = np.random.default_rng(123)
    X = rng.standard_normal((B, N))
    w = 0.3 * rng.standard_normal((L, N, 3))
    vec = VectorizedCircuit(_spec())
    zb = vec.forward(X, w)
    zref = np.stack([_spec().forward(X[i], w) for i in range(B)], axis=0)
    check(zb.shape == (B, N), f"forward shape (B,8) -- got {zb.shape}")
    check(float(np.max(np.abs(zb - zref))) < RTOL,
          f"forward == ReferenceCircuit (max err {np.max(np.abs(zb - zref)):.2e})")


def test_adjoint_vs_paramshift() -> None:
    rng = np.random.default_rng(99)
    X = rng.standard_normal((B, N))
    w = 0.6 * rng.standard_normal((L, N, 3))
    vec = VectorizedCircuit(_spec())
    Jadj = vec.jacobian_adjoint(X, w)
    Jps = vec.jacobian(X, w)
    check(Jadj.shape == (B, N, 40), f"adjoint jacobian shape (B,8,40) -- got {Jadj.shape}")
    check(float(np.max(np.abs(Jadj - Jps))) < RTOL,
          f"adjoint == parameter-shift jacobian (max err {np.max(np.abs(Jadj - Jps)):.2e})")


def test_vjp_identity() -> None:
    rng = np.random.default_rng(31)
    X = rng.standard_normal((B, N))
    w = 0.6 * rng.standard_normal((L, N, 3))
    cot = rng.standard_normal((B, N))
    vec = VectorizedCircuit(_spec())
    g_vjp = vec.vjp(X, w, cot)
    g_ref = np.einsum("bq,bqp->p", cot, vec.jacobian_adjoint(X, w))
    check(g_vjp.shape == (40,), f"vjp shape (40,) -- got {g_vjp.shape}")
    check(float(np.max(np.abs(g_vjp - g_ref))) < RTOL,
          f"vjp == cotangent . jacobian (max err {np.max(np.abs(g_vjp - g_ref)):.2e})")


def test_against_pennylane() -> None:
    try:
        from src.quantum import pennylane_circuit as plc
        if not plc.HAVE_PENNYLANE:
            raise ImportError(plc.IMPORT_ERROR)
    except Exception as exc:  # pragma: no cover
        check(False, f"PennyLane import failed ({exc}) -- n=8 fast path MUST be parity-checked")
        return
    rng = np.random.default_rng(2024)
    X = rng.standard_normal((B, N)) * 1.2
    w = rng.standard_normal((L, N, 3)) * 0.8
    spec = _spec()
    vec = VectorizedCircuit(spec)
    qnode = plc.build_qnode(spec, device_name="default.qubit", diff_method="parameter-shift")
    zb = vec.forward(X, w)
    zpl = np.stack([np.array(qnode(X[i], w), dtype=np.float64) for i in range(B)], axis=0)
    err = float(np.max(np.abs(zb - zpl)))
    check(err < 1e-10, f"vectorized forward == PennyLane QNode at n=8 (max err {err:.2e})")


def test_full_mse_gradient_vs_fd() -> None:
    """Full 49-param hybrid MSE gradient (circuit via VJP + readout) vs FD."""
    rng = np.random.default_rng(7)
    X = rng.standard_normal((B, N))
    y = rng.standard_normal(B)
    w = 0.3 * rng.standard_normal((L, N, 3))
    Wr = 0.1 * rng.standard_normal((1, N))
    br = 0.1 * rng.standard_normal((1,))
    vec = VectorizedCircuit(_spec())

    def predict(w_, Wr_, br_):
        z = vec.forward(X, w_)
        return (z @ Wr_.T + br_).ravel()

    def loss(w_, Wr_, br_):
        e = predict(w_, Wr_, br_) - y
        return float(np.mean(e * e))

    z = vec.forward(X, w)
    yhat = (z @ Wr.T + br).ravel()
    dyhat = (2.0 / B) * (yhat - y)
    g_Wr = (dyhat[:, None] * z).sum(0)
    g_br = np.array([dyhat.sum()])
    g_theta = vec.vjp(X, w, dyhat[:, None] * Wr.reshape(1, N))

    eps = 1e-6
    maxd = 0.0
    for i, idx in enumerate(_spec().trainable_indices()):
        wp = w.copy(); wp[idx] += eps
        wm = w.copy(); wm[idx] -= eps
        fd = (loss(wp, Wr, br) - loss(wm, Wr, br)) / (2 * eps)
        maxd = max(maxd, abs(fd - g_theta[i]))
    for j in range(N):
        Wp = Wr.copy(); Wp[0, j] += eps
        Wm = Wr.copy(); Wm[0, j] -= eps
        fd = (loss(w, Wp, br) - loss(w, Wm, br)) / (2 * eps)
        maxd = max(maxd, abs(fd - g_Wr[j]))
    bp = br.copy(); bp[0] += eps
    bm = br.copy(); bm[0] -= eps
    fd = (loss(w, Wr, bp) - loss(w, Wr, bm)) / (2 * eps)
    maxd = max(maxd, abs(fd - g_br[0]))
    check(maxd < 1e-7, f"full-MSE gradient (49 params) == finite diff (max err {maxd:.2e})")


def main() -> int:
    print("=" * 74)
    print("SYNTHETIC, DATA-INDEPENDENT ENGINEERING VALIDATION (no biological data)")
    print("Phase 7 (D-074) n=8 vectorized fast-path parity")
    print("=" * 74)
    test_forward_vs_reference()
    test_adjoint_vs_paramshift()
    test_vjp_identity()
    test_against_pennylane()
    test_full_mse_gradient_vs_fd()
    print("-" * 74)
    print(f"{PASS}/{PASS + FAIL} checks passed")
    print("SYNTHETIC, DATA-INDEPENDENT ENGINEERING VALIDATION (no biological data)")
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
