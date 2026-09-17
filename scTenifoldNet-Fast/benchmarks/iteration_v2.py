"""Frozen 0.2.0 vs 0.3.0 manifold benchmark."""

from __future__ import annotations

import argparse
import statistics
import time

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigs, eigsh

from sctenifoldfast.manifold import (
    _eigs_dense,
    _eigs_structured,
    _is_symmetric_pair,
    _select_vectors,
    correspondence_weight,
    joint_laplacian_matvec,
    manifold_alignment,
)


def eigs_structured_v1(x, y, k):
    mu = correspondence_weight(x, y)
    n = x.shape[0]

    def matvec(z):
        return joint_laplacian_matvec(np.asarray(z, dtype=np.float64), x, y, mu)

    operator = LinearOperator((2 * n, 2 * n), matvec=matvec, dtype=np.float64)
    k = min(int(k), 2 * n - 2)
    ncv = min(2 * n - 1, max(2 * k + 20, 40))
    if _is_symmetric_pair(x, y):
        return eigsh(operator, k=k, which="SA", ncv=ncv, tol=1e-12, maxiter=8000)
    values, vectors = eigs(
        operator, k=k, which="SR", ncv=ncv, tol=1e-12, maxiter=8000
    )
    return np.real(values), np.real(vectors)


def manifold_auto_v1(x, y, d):
    n = x.shape[0]
    k = min(int(d) * 2, 2 * n - 2)
    if n <= 250:
        values, vectors = _eigs_dense(x, y, k)
        backend = "dense"
    else:
        values, vectors = eigs_structured_v1(x, y, k)
        backend = "structured"
    values, aligned = _select_vectors(values, vectors, int(d))
    return aligned, backend


def median_time(fn, runs=7):
    fn()
    timings = []
    for _ in range(runs):
        start = time.perf_counter()
        fn()
        timings.append(time.perf_counter() - start)
    return timings, statistics.median(timings)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--size", type=int, default=200)
    parser.add_argument("--mode", choices=("auto", "structured"), default="auto")
    parser.add_argument("--runs", type=int, default=7)
    args = parser.parse_args()
    rng = np.random.default_rng(7)
    n = args.size
    x = rng.normal(scale=0.2, size=(n, n))
    x = 0.5 * (x + x.T)
    np.fill_diagonal(x, 0.0)
    y = x.copy()
    i = n // 4
    y[i, :] = 0.0
    y[:, i] = 0.0
    names = np.array([f"g{i}" for i in range(n)])

    if args.mode == "structured":
        v1_fn = lambda: eigs_structured_v1(x, y, 4)
        v2_fn = lambda: _eigs_structured(x, y, 4)
        a1, _ = v1_fn()
        a2, _ = v2_fn()
        err = float(np.max(np.abs(np.sort(a1) - np.sort(a2))))
    else:
        a1, b1 = manifold_auto_v1(x, y, 2)
        a2, info = manifold_alignment(
            x, y, d=2, x_genes=names, y_genes=names, backend="auto"
        )
        flipped = a2.copy()
        for dim in range(flipped.shape[1]):
            if np.dot(flipped[:, dim], a1[:, dim]) < 0:
                flipped[:, dim] *= -1.0
        err = float(np.max(np.abs(flipped - a1)))
        b2 = info["backend"]
        v1_fn = lambda: manifold_auto_v1(x, y, 2)
        v2_fn = lambda: manifold_alignment(
            x, y, d=2, x_genes=names, y_genes=names, backend="auto"
        )
        print(f"backends v1={b1} v2={b2}")

    v1_runs, v1_med = median_time(v1_fn, runs=args.runs)
    v2_runs, v2_med = median_time(v2_fn, runs=args.runs)
    print(f"err={err:.3e}")
    print(f"v1={v1_med:.6f} v2={v2_med:.6f} speedup={v1_med / v2_med:.2f}x")
    print("v1_runs", v1_runs)
    print("v2_runs", v2_runs)


if __name__ == "__main__":
    main()
