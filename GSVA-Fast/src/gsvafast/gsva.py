"""GSVA PLAGE / z-score / ssGSEA without per-set full SVD or sample loops."""

from __future__ import annotations

import os
from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext

import numpy as np
from numpy.typing import ArrayLike, NDArray

try:
    from threadpoolctl import threadpool_limits
except ImportError:  # pragma: no cover
    threadpool_limits = None

GeneSets = Sequence[ArrayLike]


def gsva_threadpool_workers(n_tasks: int) -> int:
    """Workers for independent gene-set / sample jobs.

    Host logical cores (``os.cpu_count()``), capped at ``n_tasks``. Never a
    hardcoded 8. ``GSVAFAST_NUM_THREADS`` overrides.
    """
    n = int(n_tasks)
    if n <= 0:
        return 0
    raw = os.environ.get("GSVAFAST_NUM_THREADS")
    if raw is not None and raw != "":
        try:
            host = int(raw)
        except (TypeError, ValueError):
            host = os.cpu_count() or 1
    else:
        host = os.cpu_count() or 1
    return max(1, min(int(host), n))


def _as_sets(gene_sets: GeneSets) -> list[NDArray[np.intp]]:
    out: list[NDArray[np.intp]] = []
    for s in gene_sets:
        idx = np.asarray(s, dtype=np.intp).ravel()
        if idx.size == 0:
            raise ValueError("gene set must be non-empty")
        if np.any(idx < 0):
            raise ValueError("gene set indices must be >= 0")
        out.append(np.unique(idx))
    return out


def _pad_sets(
    gene_sets: list[NDArray[np.intp]], n_genes: int
) -> tuple[NDArray[np.intp], NDArray[np.bool_], NDArray[np.intp]]:
    for s in gene_sets:
        if np.any(s >= n_genes):
            raise ValueError("gene set index exceeds nrow(X)")
    n_sets = len(gene_sets)
    g_max = max(int(s.size) for s in gene_sets)
    idx = np.zeros((n_sets, g_max), dtype=np.intp)
    mask = np.zeros((n_sets, g_max), dtype=bool)
    sizes = np.empty(n_sets, dtype=np.intp)
    for i, s in enumerate(gene_sets):
        idx[i, : s.size] = s
        mask[i, : s.size] = True
        sizes[i] = s.size
    return idx, mask, sizes


def scale_genes(X: ArrayLike) -> NDArray[np.float64]:
    """Row-center and scale with R ``scale`` sample sd (``n-1``).

    Matches ``t(scale(t(X)))`` used by GSVA 2.4 PLAGE / z-score.
    """
    A = np.asarray(X, dtype=np.float64)
    if A.ndim != 2:
        raise ValueError("X must be genes × samples")
    n = A.shape[1]
    if n < 2:
        raise ValueError("need at least 2 samples to scale")
    mu = A.mean(axis=1, keepdims=True)
    xc = A - mu
    sd = np.sqrt((xc * xc).sum(axis=1, keepdims=True) / (n - 1))
    sd = np.where(sd == 0.0, 1.0, sd)
    return xc / sd


def _gather_sets(Z: NDArray[np.float64], idx: NDArray[np.intp], mask: NDArray[np.bool_]) -> NDArray[np.float64]:
    gathered = Z[idx]
    return np.where(mask[:, :, None], gathered, 0.0)


def plage(X: ArrayLike, gene_sets: GeneSets) -> NDArray[np.float64]:
    """PLAGE scores: leading right singular vector of each scaled gene-set block.

    GSVA 2.4 ``rightsingularsvdvectorgset`` calls ``svd(Z[set, ])`` (all
    singular vectors) and keeps ``v[, 1]``. Here the same vector is the
    leading eigenvector of the smaller Gram ``Z_s Z_s^T`` (``g × g``), then
    ``v = Z_s^T u / ||v||``. All sets share one batched GEMM.

    SVD sign is arbitrary; this function matches NumPy's ``eigh`` leading
    vector. Compare to R after flipping each row so ``⟨v, v_R⟩ ≥ 0``.
    """
    A = np.asarray(X, dtype=np.float64)
    sets = _as_sets(gene_sets)
    Z = scale_genes(A)
    idx, mask, sizes = _pad_sets(sets, Z.shape[0])
    z_pad = _gather_sets(Z, idx, mask)
    gram = np.einsum("sgi,ski->sgk", z_pad, z_pad, optimize=True)
    n_sets, g_max, _n_samples = z_pad.shape
    u = np.zeros((n_sets, g_max), dtype=np.float64)
    workers = gsva_threadpool_workers(n_sets)

    def _eigh_one(i: int) -> None:
        g = int(sizes[i])
        _, vec = np.linalg.eigh(gram[i, :g, :g])
        u[i, :g] = vec[:, -1]

    if workers <= 1 or n_sets < 200:
        for i in range(n_sets):
            _eigh_one(i)
    else:
        ctx = (
            threadpool_limits(limits=1)
            if threadpool_limits is not None
            else nullcontext()
        )
        with ctx:
            with ThreadPoolExecutor(max_workers=workers) as pool:
                list(pool.map(_eigh_one, range(n_sets)))
    v = np.einsum("sgn,sg->sn", z_pad, u, optimize=True)
    nrm = np.linalg.norm(v, axis=1, keepdims=True)
    nrm = np.where(nrm == 0.0, 1.0, nrm)
    return v / nrm


def zscore(X: ArrayLike, gene_sets: GeneSets) -> NDArray[np.float64]:
    """GSVA z-score: ``colSums(Z[set, ]) / sqrt(|set|)`` on row-scaled X."""
    A = np.asarray(X, dtype=np.float64)
    sets = _as_sets(gene_sets)
    Z = scale_genes(A)
    idx, mask, sizes = _pad_sets(sets, Z.shape[0])
    z_pad = _gather_sets(Z, idx, mask)
    totals = z_pad.sum(axis=1)
    return totals / np.sqrt(sizes.astype(np.float64))[:, None]


def col_ranks_integer(X: ArrayLike) -> NDArray[np.int64]:
    """``t(colRanks(X, ties.method='average'))`` then R ``mode(R) <- 'integer'``."""
    A = np.asarray(X, dtype=np.float64)
    if A.ndim != 2:
        raise ValueError("X must be genes × samples")
    ranks, _ = _col_ranks_and_desc_order(A)
    return ranks


def _col_ranks_and_desc_order(
    A: NDArray[np.float64],
) -> tuple[NDArray[np.int64], NDArray[np.intp]]:
    """Integer average ranks and stable descending order from one sort.

    The v1 path called ``rankdata`` and then sorted the resulting ranks,
    scanning each sample twice.  One stable ascending sort already contains
    both results.  Only tied runs need correction: their average rank is
    truncated when R changes storage mode to integer, while descending order
    retains original gene order within each tie.
    """
    n_genes, n_samples = A.shape
    order_asc = np.argsort(A, axis=0, kind="stable")
    ranks = np.empty((n_genes, n_samples), dtype=np.int64)
    columns = np.arange(n_samples, dtype=np.intp)[None, :]
    ranks[order_asc, columns] = np.arange(1, n_genes + 1, dtype=np.int64)[:, None]
    order_desc = np.ascontiguousarray(order_asc[::-1])

    # Tie correction is irregular and usually empty on continuous data.
    # A thread pool over samples adds join cost without GEMM work, so this
    # stays a serial column walk (same algebra as 0.2.0).
    for j in range(n_samples):
        sorted_values = A[order_asc[:, j], j]
        equal = sorted_values[1:] == sorted_values[:-1]
        if not np.any(equal):
            continue
        edges = np.flatnonzero(np.r_[True, ~equal, True])
        for start, stop in zip(edges[:-1], edges[1:], strict=True):
            if stop - start <= 1:
                continue
            genes = order_asc[start:stop, j]
            ranks[genes, j] = (start + 1 + stop) // 2
            order_desc[n_genes - stop : n_genes - start, j] = genes
    return ranks, order_desc


def ssgsea(
    X: ArrayLike,
    gene_sets: GeneSets,
    *,
    alpha: float = 0.25,
    normalize: bool = True,
) -> NDArray[np.float64]:
    """ssGSEA enrichment matching GSVA 2.4 ``.fastRndWalk``.

    GSVA ranks every sample, then ``lapply`` + ``vapply`` walks each
    gene set. The walk is already closed form

        in  = Σ w_g (n − pos_g + 1) / Σ w_g
        out = (n(n+1)/2 − Σ (n − pos_g + 1)) / (n − k)
        w   = |rank|^α

    This implementation gathers all sets at once after one argsort.
    """
    A = np.asarray(X, dtype=np.float64)
    sets = _as_sets(gene_sets)
    n_genes, n_samples = A.shape
    ranks, order = _col_ranks_and_desc_order(A)
    weights = np.abs(ranks.astype(np.float64, copy=False)) ** alpha
    pos = np.empty_like(order)
    pos[order, np.arange(n_samples)] = np.arange(n_genes)[:, None]
    idx, mask, sizes = _pad_sets(sets, n_genes)
    w = weights[idx]
    p = pos[idx]
    valid = mask[:, :, None]
    w = np.where(valid, w, 0.0)
    term = np.where(valid, (n_genes - p), 0.0)
    step_in = (w * term).sum(axis=1) / np.maximum(w.sum(axis=1), 1e-300)
    k = sizes.astype(np.float64)[:, None]
    step_out = (n_genes * (n_genes + 1) / 2.0 - term.sum(axis=1)) / (n_genes - k)
    scores = step_in - step_out
    if normalize:
        span = float(scores.max() - scores.min())
        if span == 0.0 or not np.isfinite(span):
            raise ValueError("cannot normalize ssGSEA scores")
        scores = scores / span
    return scores
