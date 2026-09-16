"""Rank-1 downdate of a symmetric eigenproblem.

After one eigendecomposition of G = X X^T, each leave-one-out Gram
G_k = G - x_k x_k^T is a rank-1 downdate. In the eigenbasis of G this
is D - z z^T, whose eigenvalues solve the secular equation

    1 - sum_j z_j^2 / (d_j - mu) = 0

(Bunch–Nielsen–Sorensen / Gu–Eisenstat). Only the top ``n_comp`` roots
are required for principal-component regression.
"""

from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.optimize import brentq


def _secular(mu: float, d: np.ndarray, z2: np.ndarray) -> float:
    return float(1.0 - np.sum(z2 / (d - mu)))


def secular_topr(
    d: np.ndarray,
    z: np.ndarray,
    n_comp: int,
    *,
    newton_iter: int = 40,
    tol: float = 1e-14,
) -> tuple[np.ndarray, np.ndarray]:
    """Largest ``n_comp`` eigenpairs of ``diag(d) - z z^T``.

    ``d`` must be sorted descending. Returns ``(eigenvalues, eigenvectors)``
    with eigenvectors stored as columns of an ``(n, n_comp)`` array.
    """
    d = np.asarray(d, dtype=np.float64)
    z = np.asarray(z, dtype=np.float64)
    z2 = z * z
    n = int(d.size)
    if n_comp < 1 or n_comp > n:
        raise ValueError("n_comp must be in 1..n")

    mus = np.empty(n_comp, dtype=np.float64)
    vecs = np.empty((n, n_comp), dtype=np.float64)
    rho2 = float(z2.sum())
    eps = np.finfo(np.float64).eps

    for i in range(n_comp):
        hi = float(d[i])
        lo = float(d[i + 1]) if i + 1 < n else hi - rho2
        if not np.isfinite(lo):
            lo = hi - rho2
        span = hi - lo
        if span <= 32.0 * eps * (1.0 + abs(hi)):
            mu = 0.5 * (lo + hi)
        else:
            pad = max(32.0 * eps * (1.0 + abs(lo) + abs(hi)), 1e-18 * (1.0 + abs(span)))
            a = lo + pad
            b = hi - pad
            if a >= b:
                mu = 0.5 * (lo + hi)
            else:
                mu = _root_in_interval(d, z2, a, b, newton_iter, tol)

        mus[i] = mu
        den = d - mu
        tiny = 32.0 * eps * (1.0 + np.abs(d))
        den = np.where(np.abs(den) < tiny, np.copysign(tiny, den + (den == 0)), den)
        v = z / den
        nv = float(np.linalg.norm(v))
        if nv == 0.0 or not np.isfinite(nv):
            v = np.zeros(n, dtype=np.float64)
            v[i] = 1.0
        else:
            v = v / nv
        vecs[:, i] = v
    return mus, vecs


def _root_in_interval(
    d: np.ndarray,
    z2: np.ndarray,
    a: float,
    b: float,
    newton_iter: int,
    tol: float,
) -> float:
    fa = _secular(a, d, z2)
    fb = _secular(b, d, z2)
    if not np.isfinite(fa) or not np.isfinite(fb) or fa * fb > 0.0:
        return float(brentq(lambda m: _secular(m, d, z2), a, b, xtol=tol))

    mu = 0.5 * (a + b)
    for _ in range(newton_iter):
        den = d - mu
        f = float(1.0 - np.sum(z2 / den))
        if abs(f) <= tol * (1.0 + abs(mu)):
            return mu
        fp = float(-np.sum(z2 / (den * den)))
        step = f / fp if fp != 0.0 and np.isfinite(fp) else 0.0
        candidate = mu - step
        if f > 0.0:
            a = mu
        else:
            b = mu
        if a < candidate < b and np.isfinite(candidate):
            mu = candidate
        else:
            mu = 0.5 * (a + b)
        if (b - a) <= tol * (1.0 + abs(mu)):
            return mu
    try:
        return float(brentq(lambda m: _secular(m, d, z2), a, b, xtol=tol))
    except ValueError:
        return mu


def secular_batch_threadpool_workers(n_genes: int) -> int:
    """Optional gene-axis pool. Default secular path stays serial (0.3.0).

    Splitting one vectorized 1000-gene bisection across cores is slower than
    one SIMD pass. Host cores are spent on independent ``make_networks``
    replicates instead. ``n_jobs>1`` remains available for experiments.
    """
    n = int(n_genes)
    if n <= 0:
        return 0
    return 1


def _gene_spans(n_genes: int, n_jobs: int) -> list[tuple[int, int]]:
    n_jobs = min(max(1, int(n_jobs)), int(n_genes))
    bounds = np.linspace(0, int(n_genes), n_jobs + 1, dtype=np.int64)
    return [
        (int(bounds[i]), int(bounds[i + 1]))
        for i in range(n_jobs)
        if int(bounds[i + 1]) > int(bounds[i])
    ]


def _secular_topr_batch_serial(
    d: np.ndarray,
    Z: np.ndarray,
    n_comp: int,
    *,
    newton_iter: int = 40,
    tol: float = 1e-14,
) -> tuple[np.ndarray, np.ndarray]:
    """0.3.0 vectorized secular solve (one gene axis, no thread pool)."""
    d = np.asarray(d, dtype=np.float64)
    Z = np.asarray(Z, dtype=np.float64)
    n, n_genes = Z.shape
    if n_comp < 1 or n_comp > n:
        raise ValueError("n_comp must be in 1..n")
    z2 = Z * Z
    rho2 = np.sum(z2, axis=0)
    eps = np.finfo(np.float64).eps
    mus = np.empty((n_comp, n_genes), dtype=np.float64)
    vecs = np.empty((n, n_comp, n_genes), dtype=np.float64)

    for i in range(n_comp):
        hi = float(d[i])
        lo = float(d[i + 1]) if i + 1 < n else None
        if lo is None:
            lo_vec = hi - rho2
        else:
            lo_vec = np.full(n_genes, lo, dtype=np.float64)
        hi_vec = np.full(n_genes, hi, dtype=np.float64)
        span = hi_vec - lo_vec
        pad = np.maximum(
            32.0 * eps * (1.0 + np.abs(lo_vec) + np.abs(hi_vec)),
            1e-18 * (1.0 + np.abs(span)),
        )
        a = lo_vec + pad
        b = hi_vec - pad
        degenerate = span <= 32.0 * eps * (1.0 + np.abs(hi_vec))
        mu = 0.5 * (lo_vec + hi_vec)
        active = (~degenerate) & (a < b)
        a = np.where(active, a, mu)
        b = np.where(active, b, mu)

        # f is decreasing on (d[i+1], d[i]); vectorized bisection is robust
        # across genes that share the same poles.
        for _ in range(max(newton_iter, 60)):
            if not np.any(active):
                break
            mid = 0.5 * (a + b)
            den = d[:, None] - mid[None, :]
            f = 1.0 - np.sum(z2 / den, axis=0)
            finite = np.isfinite(f)
            too_small = finite & (f > 0.0)
            a = np.where(active & too_small, mid, a)
            b = np.where(active & finite & ~too_small, mid, b)
            mu = np.where(active, 0.5 * (a + b), mu)
            tight = (b - a) <= tol * (1.0 + np.abs(mu))
            active = active & ~tight

        failed = (~degenerate) & active
        if np.any(failed):
            for k in np.flatnonzero(failed):
                mu[k] = _root_in_interval(
                    d, z2[:, k], float(a[k]), float(b[k]), newton_iter, tol
                )
        mus[i] = mu

        den = d[:, None] - mu[None, :]
        tiny = 32.0 * eps * (1.0 + np.abs(d[:, None]))
        den = np.where(np.abs(den) < tiny, np.copysign(tiny, den + (den == 0)), den)
        v = Z / den
        nv = np.linalg.norm(v, axis=0)
        bad = (nv == 0.0) | ~np.isfinite(nv)
        nv = np.where(bad, 1.0, nv)
        v = v / nv
        if np.any(bad):
            v[:, bad] = 0.0
            v[i, bad] = 1.0
        vecs[:, i, :] = v
    return mus, vecs


def secular_topr_batch(
    d: np.ndarray,
    Z: np.ndarray,
    n_comp: int,
    *,
    newton_iter: int = 40,
    tol: float = 1e-14,
    n_jobs: int | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Vectorized secular solve for every column of ``Z``.

    Each gene is independent. When ``n_jobs`` is omitted the gene axis is
    split across ``os.cpu_count()`` workers (see
    ``secular_batch_threadpool_workers``). Chunk results are concatenated
    in original gene order; per-gene arithmetic is the 0.3.0 kernel.

    Returns
    -------
    mus : (n_comp, n_genes)
    vecs : (n, n_comp, n_genes)
    """
    d = np.asarray(d, dtype=np.float64)
    Z = np.ascontiguousarray(Z, dtype=np.float64)
    n, n_genes = Z.shape
    if n_comp < 1 or n_comp > n:
        raise ValueError("n_comp must be in 1..n")
    if n_jobs is None:
        workers = 1
    else:
        workers = max(1, min(int(n_jobs), int(n_genes))) if n_genes else 1
    if workers <= 1:
        return _secular_topr_batch_serial(
            d, Z, n_comp, newton_iter=newton_iter, tol=tol
        )

    spans = _gene_spans(n_genes, workers)

    def _chunk(span: tuple[int, int]) -> tuple[np.ndarray, np.ndarray]:
        start, stop = span
        return _secular_topr_batch_serial(
            d, Z[:, start:stop], n_comp, newton_iter=newton_iter, tol=tol
        )

    with ThreadPoolExecutor(max_workers=len(spans)) as pool:
        parts = list(pool.map(_chunk, spans))
    mus = np.concatenate([part[0] for part in parts], axis=1)
    vecs = np.concatenate([part[1] for part in parts], axis=2)
    return mus, vecs
