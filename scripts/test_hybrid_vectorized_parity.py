#!/usr/bin/env python3
"""
SYNTHETIC, OFFLINE, DETERMINISTIC parity test for the Phase 6 vectorized fast
path (src/hybrid/vectorized_circuit.py). Abstract numbers, no biological data.

Proves the batch-vectorized forward and parameter-shift Jacobian agree to
machine precision with:
  (1) the frozen per-sample reference `ReferenceCircuit` — for EVERY architecture
      variant A..F (forward), and for architecture F (full Jacobian); and
  (2) PennyLane's QNode for architecture F (forward), closing the chain
      vectorized == reference == PennyLane (the existing D-042 suites already
      pin reference == PennyLane at 208/208).

This is the per-sample-call-free gradient path used for hybrid training; the
check here is what licenses using it instead of a per-sample PennyLane loop.

Run: OMP_NUM_THREADS=1 python -I -B scripts/test_hybrid_vectorized_parity.py
Exit 0 on all-pass, 1 on any failure.
"""
from __future__ import annotations

import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src.quantum.reference_circuit import ARCHITECTURES, ReferenceCircuit  # noqa: E402
from src.hybrid.vectorized_circuit import VectorizedCircuit  # noqa: E402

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


N, L, B = 4, 2, 7
RTOL = 1e-11


def _spec(name: str) -> ReferenceCircuit:
    return ReferenceCircuit(N, L, **ARCHITECTURES[name])


def test_forward_all_architectures() -> None:
    rng = np.random.default_rng(20260116)
    X = rng.standard_normal((B, N)) * 1.3
    w = rng.standard_normal((L, N, 3)) * 0.9
    for name in ARCHITECTURES:
        spec = _spec(name)
        vec = VectorizedCircuit(spec)
        zb = vec.forward(X, w)                                  # (B, N)
        zref = np.stack([spec.forward(X[i], w) for i in range(B)], axis=0)
        err = float(np.max(np.abs(zb - zref)))
        check(zb.shape == (B, N), f"{name}: forward shape (B,N) -- got {zb.shape}")
        check(err < RTOL, f"{name}: vectorized forward == reference (max err {err:.2e})")


def test_jacobian_arch_F() -> None:
    rng = np.random.default_rng(777)
    X = rng.standard_normal((B, N)) * 1.1
    w = rng.standard_normal((L, N, 3)) * 0.7
    spec = _spec("F_corr_range1_2p")
    vec = VectorizedCircuit(spec)
    check(vec.n_trainable == 20, f"architecture F has 20 trainable params -- got {vec.n_trainable}")
    Jb = vec.jacobian(X, w)                                    # (B, N, P)
    check(Jb.shape == (B, N, 20), f"jacobian shape (B,N,20) -- got {Jb.shape}")
    Jref = np.stack([spec.jacobian(X[i], w) for i in range(B)], axis=0)  # (B,N,P)
    err = float(np.max(np.abs(Jb - Jref)))
    check(err < RTOL, f"vectorized parameter-shift jacobian == reference (max err {err:.2e})")
    # EXACT adjoint jacobian == parameter-shift jacobian (the training gradient path)
    Jadj = vec.jacobian_adjoint(X, w)
    check(Jadj.shape == (B, N, 20), f"adjoint jacobian shape (B,N,20) -- got {Jadj.shape}")
    errA = float(np.max(np.abs(Jadj - Jb)))
    check(errA < RTOL, f"adjoint jacobian == parameter-shift jacobian (max err {errA:.2e})")


def test_adjoint_all_architectures() -> None:
    """The exact adjoint matches parameter shift for EVERY architecture variant."""
    rng = np.random.default_rng(99)
    X = rng.standard_normal((B, N)) * 1.0
    w = rng.standard_normal((L, N, 3)) * 0.6
    for name in ARCHITECTURES:
        spec = _spec(name)
        vec = VectorizedCircuit(spec)
        err = float(np.max(np.abs(vec.jacobian_adjoint(X, w) - vec.jacobian(X, w))))
        check(err < RTOL, f"{name}: adjoint == parameter-shift jacobian (max err {err:.2e})")


def test_vjp_identity() -> None:
    """The single-sweep VJP (the training gradient path) equals the contraction
    of an arbitrary cotangent with the full adjoint Jacobian."""
    rng = np.random.default_rng(31)
    X = rng.standard_normal((B, N)) * 1.0
    w = rng.standard_normal((L, N, 3)) * 0.6
    cot = rng.standard_normal((B, N))
    spec = _spec("F_corr_range1_2p")
    vec = VectorizedCircuit(spec)
    g_vjp = vec.vjp(X, w, cot)
    g_ref = np.einsum("bq,bqp->p", cot, vec.jacobian_adjoint(X, w))
    err = float(np.max(np.abs(g_vjp - g_ref)))
    check(g_vjp.shape == (20,), f"vjp shape (20,) -- got {g_vjp.shape}")
    check(err < RTOL, f"vjp == cotangent . jacobian (max err {err:.2e})")


def test_against_pennylane_arch_F() -> None:
    try:
        from src.quantum import pennylane_circuit as plc
        if not plc.HAVE_PENNYLANE:
            raise ImportError(plc.IMPORT_ERROR)
    except Exception as exc:  # pragma: no cover
        check(False, f"PennyLane import failed ({exc}) -- fast path MUST be parity-checked")
        return
    import pennylane as qml  # noqa: F401
    rng = np.random.default_rng(2024)
    X = rng.standard_normal((B, N)) * 1.2
    w = rng.standard_normal((L, N, 3)) * 0.8
    spec = _spec("F_corr_range1_2p")
    vec = VectorizedCircuit(spec)
    qnode = plc.build_qnode(spec, device_name="default.qubit",
                            diff_method="parameter-shift")
    zb = vec.forward(X, w)
    zpl = np.stack([np.array(qnode(X[i], w), dtype=np.float64) for i in range(B)], axis=0)
    err = float(np.max(np.abs(zb - zpl)))
    check(err < 1e-10, f"vectorized forward == PennyLane QNode, arch F (max err {err:.2e})")


def test_determinism_and_single_sample() -> None:
    rng = np.random.default_rng(5)
    X = rng.standard_normal((B, N))
    w = rng.standard_normal((L, N, 3)) * 0.5
    spec = _spec("F_corr_range1_2p")
    vec = VectorizedCircuit(spec)
    z1 = vec.forward(X, w); z2 = vec.forward(X, w)
    check(np.array_equal(z1, z2), "forward is deterministic (bitwise identical)")
    # a 1-D feature vector is accepted and matches the reference
    z_single = vec.forward(X[0], w)
    check(z_single.shape == (1, N), f"1-D input -> (1,N) -- got {z_single.shape}")
    check(np.allclose(z_single[0], spec.forward(X[0], w), atol=RTOL),
          "single-sample forward matches reference")


def main() -> int:
    print("=" * 74)
    print("SYNTHETIC, DATA-INDEPENDENT ENGINEERING VALIDATION (no biological data)")
    print("Phase 6 vectorized fast-path parity (src/hybrid/vectorized_circuit.py)")
    print("=" * 74)
    test_forward_all_architectures()
    test_jacobian_arch_F()
    test_adjoint_all_architectures()
    test_vjp_identity()
    test_against_pennylane_arch_F()
    test_determinism_and_single_sample()
    print("-" * 74)
    print(f"{PASS}/{PASS + FAIL} checks passed")
    print("SYNTHETIC, DATA-INDEPENDENT ENGINEERING VALIDATION (no biological data)")
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
