"""GSVA PLAGE / z-score / ssGSEA without per-set full SVD or sample loops."""

from __future__ import annotations

import os
from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy import sparse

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


def prepare_gene_scaling(X: ArrayLike):
    """Return (gene means, sample variances, scaled genes × samples).

    The same operations as scale_genes, with statistics made available for
    other methods on the exact same expression and cell/gene order.
    """
    A = np.asarray(X, dtype=np.float64)
    if A.ndim != 2:
        raise ValueError("X must be genes × samples")
    n = A.shape[1]
    if n < 2:
        raise ValueError("need at least 2 samples to scale")
    mu = A.mean(axis=1, keepdims=True)
    xc = A - mu
    variance = (xc * xc).sum(axis=1, keepdims=True) / (n - 1)
    sd = np.sqrt(variance)
    sd = np.where(sd == 0.0, 1.0, sd)
    np.divide(xc, sd, out=xc)
    return mu[:, 0], variance[:, 0], xc


def scale_genes(X: ArrayLike) -> NDArray[np.float64]:
    """Row-center and scale with R ``scale`` sample sd (``n-1``).

    Matches ``t(scale(t(X)))`` used by GSVA 2.4 PLAGE / z-score.
    """
    return prepare_gene_scaling(X)[2]


def _gather_sets(Z: NDArray[np.float64], idx: NDArray[np.intp], mask: NDArray[np.bool_]) -> NDArray[np.float64]:
    gathered = Z[idx]
    return np.where(mask[:, :, None], gathered, 0.0)


def _validate_sets(gene_sets: GeneSets, n_genes: int) -> list[NDArray[np.intp]]:
    sets = _as_sets(gene_sets)
    if not sets:
        raise ValueError("gene_sets must be non-empty")
    for indices in sets:
        if np.any(indices >= n_genes):
            raise ValueError("gene set index exceeds nrow(X)")
    return sets


def plage(X: ArrayLike, gene_sets: GeneSets) -> NDArray[np.float64]:
    """PLAGE scores from one scaled gene-set block at a time.

    The leading eigenvector of each gene-set Gram matrix is mapped back
    to its leading right singular vector, as in the previous implementation.
    Blocks use their actual lengths: a large gene set no longer pads every
    other set. Compare to R after aligning the arbitrary sign of each row.
    """
    A = np.asarray(X, dtype=np.float64)
    Z = scale_genes(A)
    return plage_from_scaled(Z, gene_sets)


def plage_from_scaled(Z: ArrayLike, gene_sets: GeneSets) -> NDArray[np.float64]:
    """PLAGE continuation from scale_genes output; no repeated standardization."""
    Z = np.asarray(Z, dtype=np.float64)
    if Z.ndim != 2:
        raise ValueError("Z must be scaled genes × samples")
    sets = _validate_sets(gene_sets, Z.shape[0])
    n_sets = len(sets)
    scores = np.empty((n_sets, Z.shape[1]), dtype=np.float64)
    workers = gsva_threadpool_workers(n_sets)

    def _eigh_one(i: int) -> None:
        block = Z[sets[i]]
        # Retain the same contractions and full eigensolver as 0.2.1.
        # Only one real-sized gene-set block is materialized per worker.
        gram = np.einsum("sgi,ski->sgk", block[None], block[None], optimize=True)[0]
        _, vec = np.linalg.eigh(gram)
        v = np.einsum("sgn,sg->sn", block[None], vec[:, -1][None], optimize=True)[0]
        nrm = np.linalg.norm(v)
        if nrm == 0.0:
            nrm = 1.0
        scores[i] = v / nrm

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
    return scores


def zscore(X: ArrayLike, gene_sets: GeneSets) -> NDArray[np.float64]:
    """GSVA z-score: ``colSums(Z[set, ]) / sqrt(|set|)`` on row-scaled X."""
    A = np.asarray(X, dtype=np.float64)
    Z = scale_genes(A)
    return zscore_from_scaled(Z, gene_sets)


def zscore_from_scaled(Z: ArrayLike, gene_sets: GeneSets) -> NDArray[np.float64]:
    """GSVA z-score continuation from scale_genes output."""
    Z = np.asarray(Z, dtype=np.float64)
    if Z.ndim != 2:
        raise ValueError("Z must be scaled genes × samples")
    sets = _validate_sets(gene_sets, Z.shape[0])
    scores = np.empty((len(sets), Z.shape[1]), dtype=np.float64)
    for i, indices in enumerate(sets):
        scores[i] = Z[indices].sum(axis=0) / np.sqrt(float(indices.size))
    return scores


def _row_block(mat, start, stop):
    """Read cells from an array or backed dataset, preserving sparse storage."""
    if not sparse.issparse(mat) and getattr(mat, "format", None) == "csc":
        # AnnData reads full compressed columns before filtering their rows.
        # Tile that axis too, bounding the temporary read to a cell block.
        n_cells, n_genes = mat.shape
        width = max(1, (stop - start) * n_genes // n_cells)
        return sparse.hstack(
            [mat[start:stop, j:j + width] for j in range(0, n_genes, width)],
            format="csr",
        )
    block = mat[start:stop]
    return block if sparse.issparse(block) else np.asarray(block, dtype=np.float64)


def _float_blocks(mat, block_size):
    n_cells = mat.shape[0]
    for start in range(0, n_cells, block_size):
        block = _row_block(mat, start, min(start + block_size, n_cells))
        if sparse.issparse(block):
            block = block.tocsr().astype(np.float64, copy=False)
            if not block.has_canonical_format:
                block = block.copy()
                block.sum_duplicates()
        yield start, block


def _gene_moments(mat, block_size):
    """Two-pass float64 means and centered sums of squares over cell blocks."""
    n_cells, n_genes = mat.shape
    means = np.zeros(n_genes)
    ss = np.zeros(n_genes)
    for _, block in _float_blocks(mat, block_size):
        # Carry the reduction across chunk boundaries in cell order. This
        # matters both for nearly constant genes and ties in control bins.
        if sparse.issparse(block):
            np.add.at(means, block.indices, block.data)
        else:
            means = np.vstack((means, block)).sum(axis=0)
    means /= n_cells
    if n_cells == 1:
        return means, np.full(n_genes, np.nan)
    for _, block in _float_blocks(mat, block_size):
        if sparse.issparse(block):
            cols = block.indices
            implicit = block.shape[0] - np.bincount(cols, minlength=n_genes)
            ss += implicit * np.square(means)
            ss += np.bincount(cols, np.square(block.data - means[cols]), minlength=n_genes)
        else:
            ss += np.square(block - means).sum(axis=0)
    return means, ss / (n_cells - 1)


def zscore_sparse(expr_cxg, gene_sets: GeneSets, *, gene_means=None,
                  gene_variances=None, block_size=4096) -> NDArray[np.float64]:
    """Score sparse or backed cells x genes in blocks. Return cells x sets."""
    if len(expr_cxg.shape) != 2 or expr_cxg.shape[0] < 2:
        raise ValueError("need at least 2 samples to scale a cells x genes matrix")
    if not isinstance(block_size, (int, np.integer)) or block_size < 1:
        raise ValueError("block_size must be a positive integer")
    n_cells, n_genes = expr_cxg.shape
    sets = _validate_sets(gene_sets, n_genes)
    if sparse.issparse(expr_cxg):
        expr_cxg = expr_cxg.tocsr(copy=False)
    if gene_means is None or gene_variances is None:
        means, variances = _gene_moments(expr_cxg, block_size)
        if gene_means is None:
            gene_means = means
        if gene_variances is None:
            gene_variances = variances
    mu = np.asarray(gene_means, dtype=np.float64)
    sd = np.sqrt(np.asarray(gene_variances, dtype=np.float64))
    if mu.shape != (n_genes,) or sd.shape != (n_genes,):
        raise ValueError("gene moments must match the gene axis")
    sd[sd == 0] = 1.0
    sizes = np.array([len(indices) for indices in sets])
    rows = np.concatenate(sets)
    cols = np.repeat(np.arange(len(sets)), sizes)
    weights = sparse.csr_matrix(
        (1.0 / sd[rows] / np.sqrt(sizes[cols]), (rows, cols)),
        shape=(n_genes, len(sets)),
    )
    offset = mu @ weights
    scores = np.empty((n_cells, len(sets)))
    for start, block in _float_blocks(expr_cxg, block_size):
        stop = start + block.shape[0]
        if sparse.issparse(block):
            # Fully stored columns can be centered before the product without
            # filling any implicit zeros. This avoids cancellation for genes
            # with a large baseline relative to their sample deviation.
            full = np.bincount(block.indices, minlength=n_genes) == stop - start
            correction = offset
            if np.any(full):
                center = np.where(full, mu, 0.0)
                block = block.copy()
                block.data -= center[block.indices]
                correction = (mu - center) @ weights
            scores[start:stop] = (block @ weights).toarray() - correction
        else:
            scores[start:stop] = (block - mu) @ weights
    return scores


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


def _ssgsea_sample_chunk(
    n_genes: int,
    n_samples: int,
    max_set_size: int,
    working_memory_mb: float,
    sample_chunk: int | None,
) -> int:
    """Bound sorting/rank workspace; input and final scores are excluded."""
    if sample_chunk is not None:
        if int(sample_chunk) < 1:
            raise ValueError("sample_chunk must be >= 1")
        return max(1, min(n_samples, int(sample_chunk)))
    budget = float(working_memory_mb)
    if not np.isfinite(budget) or budget <= 0:
        raise ValueError("working_memory_mb must be finite and > 0")
    # Conservative allowance for sort permutations, integer ranks, inverse
    # positions, sorting scratch space, and one real-sized gene-set gather.
    bytes_per_sample = max(1, 64 * (n_genes + max_set_size))
    return max(1, min(n_samples, int(budget * 1024**2) // bytes_per_sample))


def _ssgsea_block(
    A: NDArray[np.float64], sets: list[NDArray[np.intp]], alpha: float
) -> NDArray[np.float64]:
    n_genes, n_samples = A.shape
    ranks, order = _col_ranks_and_desc_order(A)
    pos = np.empty_like(order)
    pos[order, np.arange(n_samples)] = np.arange(n_genes)[:, None]
    del order
    return _ssgsea_rank_block(ranks, pos, sets, alpha)


class SSGSEAPlan:
    """Prepare unique set members and their shared union once.

    Each rank block transforms a participating gene once, even when that
    gene belongs to several sets. Reductions retain ascending gene order.
    """

    def __init__(self, gene_sets, n_genes):
        self.n_genes = int(n_genes)
        self.sets = _validate_sets(gene_sets, self.n_genes)
        self.targets = np.unique(np.concatenate(self.sets))
        self.members = [np.searchsorted(self.targets, indices) for indices in self.sets]
        self.max_set_size = max(indices.size for indices in self.sets)

    def __len__(self):
        return len(self.sets)

    def score(self, average_ranks, descending_positions, *, alpha=.25, normalize=True):
        return ssgsea_from_ranks(average_ranks, descending_positions, self,
                                alpha=alpha, normalize=normalize)


def _ssgsea_rank_block(ranks, pos, sets, alpha):
    n_genes, n_samples = ranks.shape
    plan = sets if isinstance(sets, SSGSEAPlan) else SSGSEAPlan(sets, n_genes)
    scores = np.empty((len(plan), n_samples), dtype=np.float64)
    weights = np.abs(ranks[plan.targets].astype(np.float64)) ** alpha
    terms = n_genes - pos[plan.targets]
    for i, indices in enumerate(plan.members):
        # Preserve the previous arithmetic and ascending gene-index reduction
        # order, without expanding all sets to the longest set's length.
        w = weights[indices]
        term = terms[indices]
        step_in = (w * term).sum(axis=0) / np.maximum(w.sum(axis=0), 1e-300)
        step_out = (n_genes * (n_genes + 1) / 2.0 - term.sum(axis=0)) / (
            n_genes - float(indices.size)
        )
        scores[i] = step_in - step_out
    return scores


def ssgsea_from_ranks(
    average_ranks: ArrayLike,
    descending_positions: ArrayLike,
    gene_sets: GeneSets,
    *,
    alpha: float = 0.25,
    normalize: bool = True,
) -> NDArray[np.float64]:
    """ssGSEA from shared ranks without sorting the expression again.

    Both inputs are genes x samples. ``average_ranks`` are 1-based,
    ascending average ranks of the complete gene background; this function
    truncates them to integers as GSVA does. ``descending_positions`` are
    0-based descending positions with original gene order breaking ties.
    AUCell's randomly broken ties are not interchangeable with these.
    For streaming blocks set ``normalize=False`` and normalize the final
    concatenated score matrix once, using its complete score range.
    """
    average = np.asarray(average_ranks)
    pos = np.asarray(descending_positions)
    if average.ndim != 2 or pos.shape != average.shape:
        raise ValueError("ranks and positions must have matching genes x samples shape")
    n_genes = average.shape[0]
    if (not np.isfinite(average).all() or (average < 1).any()
            or (average > n_genes).any()):
        raise ValueError("average ranks must be finite and between 1 and n_genes")
    if (not np.issubdtype(pos.dtype, np.integer) or (pos < 0).any()
            or (pos >= n_genes).any()):
        raise ValueError("descending positions must be integers from 0 to n_genes - 1")
    plan = gene_sets if isinstance(gene_sets, SSGSEAPlan) else SSGSEAPlan(gene_sets, n_genes)
    if plan.n_genes != n_genes:
        raise ValueError("ranks must match the plan's complete gene background")
    scores = _ssgsea_rank_block(average.astype(np.int64), pos, plan, alpha)
    if normalize:
        span = float(scores.max() - scores.min())
        if span == 0.0 or not np.isfinite(span):
            raise ValueError("cannot normalize ssGSEA scores")
        scores /= span
    return scores


def ssgsea(
    X: ArrayLike,
    gene_sets: GeneSets,
    *,
    alpha: float = 0.25,
    normalize: bool = True,
    sample_chunk: int | None = None,
    working_memory_mb: float = 64.0,
) -> NDArray[np.float64]:
    """ssGSEA enrichment matching GSVA 2.4 ``.fastRndWalk``.

    Each sample has the same integer average ranks and stable descending
    order as 0.2.1. Samples are processed in bounded blocks, and each gene
    set is gathered at its actual size. Range normalization is performed
    once over the complete score matrix, never separately for each block.

    ``working_memory_mb`` budgets temporary sorting and scoring arrays; it
    excludes the input and final output and is not a process RSS limit.
    At least one sample is processed. ``sample_chunk`` overrides this
    budget; use ``sample_chunk=X.shape[1]`` to disable sample tiling.
    """
    A = np.asarray(X, dtype=np.float64)
    if A.ndim != 2:
        raise ValueError("X must be genes × samples")
    n_genes, n_samples = A.shape
    sets = SSGSEAPlan(gene_sets, n_genes)
    chunk = _ssgsea_sample_chunk(
        n_genes, n_samples, sets.max_set_size, working_memory_mb, sample_chunk
    )
    scores = np.empty((len(sets), n_samples), dtype=np.float64)
    for start in range(0, n_samples, chunk):
        stop = min(start + chunk, n_samples)
        scores[:, start:stop] = _ssgsea_block(A[:, start:stop], sets, alpha)
    if normalize:
        span = float(scores.max() - scores.min())
        if span == 0.0 or not np.isfinite(span):
            raise ValueError("cannot normalize ssGSEA scores")
        scores /= span
    return scores
