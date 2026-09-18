"""Batched AUCell recovery scores matching ctxcore / pySCENIC.

pySCENIC ``aucell`` ranks each cell, then for every regulon calls
``enrichment4cells`` → ``auc2d`` → ``weighted_auc1d`` (a Python loop
over cells). The 1-D weighted AUC is

    sum_g  w_g * max(cutoff − rank_{c,g}, 0)  /  ((cutoff + 1) * sum w)

which is one gather + clip + matvec per regulon, or one padded gather
for all regulons.

``cutoff = round(auc_threshold * n_genes) - 1``, same as
``ctxcore.recovery.derive_rank_cutoff``. Rankings are 0-based
(0 = highest expression), ties broken left-to-right after an optional
column shuffle (pySCENIC ``create_rankings``).

The default path streams a compact member table in a Numba kernel.
The NumPy fallback gathers only real members in bounded cell chunks.
Neither path pads every regulon to the largest signature size.
"""

from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext

import numpy as np

try:
    from numba import config as numba_config
    from numba import njit, prange, set_num_threads

    _HAS_NUMBA = True
except ImportError:  # pragma: no cover - exercised when numba missing
    _HAS_NUMBA = False
    set_num_threads = None  # type: ignore[assignment]

try:
    from threadpoolctl import threadpool_limits
except ImportError:  # pragma: no cover
    threadpool_limits = None


def aucell_thread_count() -> int:
    """Host logical cores for Numba / NumPy AUCell workers.

    Never a hardcoded 8. ``AUCELLFAST_NUM_THREADS`` overrides.
    """
    raw = os.environ.get("AUCELLFAST_NUM_THREADS")
    if raw is not None and raw != "":
        try:
            host = int(raw)
        except (TypeError, ValueError):
            host = os.cpu_count() or 1
    else:
        host = os.cpu_count() or 1
    return max(1, int(host))


_WORKSPACE_BYTES = 64 * 1024**2


def _bind_numba_threads(n_jobs: int | None = None) -> int:
    n = aucell_thread_count() if n_jobs is None else max(1, int(n_jobs))
    if _HAS_NUMBA and set_num_threads is not None:
        n = min(n, numba_config.NUMBA_NUM_THREADS)
        set_num_threads(n)
    return n


def derive_rank_cutoff(auc_threshold: float, n_genes: int) -> int:
    """ctxcore ``derive_rank_cutoff`` without a custom rank_threshold."""
    if not (0.0 < float(auc_threshold) <= 1.0):
        raise ValueError("auc_threshold must be in (0, 1]")
    if n_genes < 2:
        raise ValueError("need at least 2 genes")
    cutoff = int(round(float(auc_threshold) * n_genes)) - 1
    if cutoff < 1:
        raise ValueError(
            f"auc_threshold={auc_threshold} gives cutoff {cutoff}; increase it"
        )
    return cutoff


def rank_expression(
    expression: np.ndarray,
    *,
    seed: int | None = None,
    n_jobs: int | None = None,
) -> np.ndarray:
    """0-based descending ranks, ``method='first'`` after a column shuffle.

    ``expression`` is cells × genes. Uses ``RandomState`` so the shuffle
    matches pandas ``DataFrame.sample(..., random_state=seed)``.
    Independent cell rows are ranked on ``os.cpu_count()`` workers.
    """
    expr = np.asarray(expression)
    if expr.ndim != 2:
        raise ValueError("expression must be cells × genes")
    n_cells, n_genes = expr.shape
    perm = None if seed is None else np.random.RandomState(int(seed)).permutation(n_genes)
    workers = aucell_thread_count() if n_jobs is None else max(1, int(n_jobs))
    workers = min(workers, max(1, n_cells // 64))
    # Shared ~64 MiB temporary budget: float64 values, intp order, and
    # shuffled-index workspace. The returned uint32 ranks are unavoidable.
    chunk = max(1, _WORKSPACE_BYTES // max(1, 24 * n_genes * workers))
    chunk = min(chunk, max(1, (n_cells + workers - 1) // workers))
    ranks = np.empty((n_cells, n_genes), dtype=np.uint32)
    ordinal = np.arange(n_genes, dtype=np.uint32)

    def _rank_block(start: int) -> None:
        stop = min(start + chunk, n_cells)
        block = np.array(expr[start:stop], dtype=np.float64, copy=True)
        if perm is not None:
            block = block[:, perm]
        np.negative(block, out=block)
        order = np.argsort(block, axis=1, kind="stable")
        del block
        if perm is not None:
            np.take(perm, order, out=order)
        rows = np.arange(stop - start, dtype=np.intp)[:, None]
        ranks[start:stop][rows, order] = ordinal

    starts = range(0, n_cells, chunk)
    if workers <= 1:
        for start in starts:
            _rank_block(start)
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for _ in pool.map(_rank_block, starts):
                pass
    return ranks


def _pack_regulons(
    gene_indices: list[np.ndarray],
    weights: list[np.ndarray] | None,
    n_genes: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Store only real members, retaining their order and repeated indices."""
    n_reg = len(gene_indices)
    lengths = np.array([np.asarray(g).size for g in gene_indices], dtype=np.intp)
    offsets = np.concatenate(([0], np.cumsum(lengths, dtype=np.intp)))
    idx = np.empty(int(offsets[-1]), dtype=np.intp)
    wgt = np.ones(idx.size, dtype=np.float64)
    for i, genes in enumerate(gene_indices):
        g = np.asarray(genes, dtype=np.intp)
        if np.any((g < 0) | (g >= n_genes)):
            raise ValueError("gene index out of range")
        sl = slice(offsets[i], offsets[i + 1])
        idx[sl] = g
        if weights is not None:
            ww = np.asarray(weights[i], dtype=np.float64)
            if ww.size != g.size:
                raise ValueError("weights and gene_indices length mismatch")
            wgt[sl] = ww
    return idx, wgt, offsets, lengths.astype(np.float64)


def _apply_min_overlap(
    auc: np.ndarray,
    n_present: np.ndarray,
    n_signature_genes: np.ndarray | None,
    min_overlap: float,
) -> np.ndarray:
    if n_signature_genes is None:
        n_signature_genes = n_present
    else:
        n_signature_genes = np.asarray(n_signature_genes, dtype=np.float64)
    frac = np.divide(
        n_present,
        n_signature_genes,
        out=np.ones_like(n_present),
        where=n_signature_genes > 0,
    )
    auc[:, frac < float(min_overlap)] = 0.0
    return auc


if _HAS_NUMBA:

    @njit(parallel=True, cache=True)
    def _auc_fused_kernel(
        ranks: np.ndarray,
        idx: np.ndarray,
        wgt: np.ndarray,
        offsets: np.ndarray,
        cutoff: float,
        denom: np.ndarray,
        out: np.ndarray,
    ) -> None:
        """Exact weighted recovery AUC without a 3-D gather tensor."""
        n_cells = ranks.shape[0]
        n_reg = offsets.size - 1
        for c in prange(n_cells):
            for r in range(n_reg):
                s = 0.0
                for k in range(offsets[r], offsets[r + 1]):
                    d = cutoff - ranks[c, idx[k]]
                    if d > 0.0:
                        s += wgt[k] * d
                den = denom[r]
                out[c, r] = (s / den) if den > 0.0 else 0.0


def _auc_numpy_chunked(
    ranks: np.ndarray,
    idx: np.ndarray,
    wgt: np.ndarray,
    offsets: np.ndarray,
    cutoff: float,
    *,
    cell_chunk: int | None = None,
    n_jobs: int | None = None,
) -> np.ndarray:
    """Compact member gather with a shared budget across concurrent tiles."""
    n_cells = ranks.shape[0]
    n_reg = offsets.size - 1
    auc = np.zeros((n_cells, n_reg), dtype=np.float64)
    nonempty = np.flatnonzero(np.diff(offsets))
    if not nonempty.size or not n_cells:
        return auc
    starts_reg = offsets[nonempty]
    denom = (float(cutoff) + 1.0) * np.add.reduceat(wgt, starts_reg)
    good = denom > 0
    workers = aucell_thread_count() if n_jobs is None else max(1, int(n_jobs))
    workers = min(workers, n_cells)
    if cell_chunk is None:
        # Gather conversion can briefly hold input-dtype and float64 arrays.
        bytes_per_cell = max(1, idx.size * (ranks.dtype.itemsize + 8))
        workers = min(workers, max(1, _WORKSPACE_BYTES // bytes_per_cell))
        cell_chunk = max(1, _WORKSPACE_BYTES // (bytes_per_cell * workers))
    cell_chunk = max(1, int(cell_chunk))
    starts = range(0, n_cells, cell_chunk)
    workers = min(workers, len(starts))

    def _tile(start: int) -> None:
        stop = min(start + cell_chunk, n_cells)
        contrib = ranks[start:stop, idx].astype(np.float64, copy=False)
        np.subtract(float(cutoff), contrib, out=contrib)
        np.maximum(contrib, 0.0, out=contrib)
        np.multiply(contrib, wgt, out=contrib)
        raw = np.add.reduceat(contrib, starts_reg, axis=1)
        auc[start:stop, nonempty[good]] = raw[:, good] / denom[good]

    if workers <= 1:
        for start in starts:
            _tile(start)
    else:
        ctx = threadpool_limits(limits=1) if threadpool_limits is not None else nullcontext()
        with ctx, ThreadPoolExecutor(max_workers=workers) as pool:
            for _ in pool.map(_tile, starts):
                pass
    return auc


def aucell_from_ranks(
    ranks: np.ndarray,
    gene_indices: list[np.ndarray],
    weights: list[np.ndarray] | None = None,
    *,
    auc_threshold: float = 0.05,
    n_signature_genes: np.ndarray | None = None,
    min_overlap: float = 0.80,
    backend: str = "auto",
    cell_chunk: int | None = None,
    n_jobs: int | None = None,
) -> np.ndarray:
    """AUCell matrix ``(n_cells, n_regulons)`` from a rank matrix.

    Regulons with fewer than ``min_overlap`` of their signature genes
    present are set to 0 (ctxcore warning path).

    Parameters
    ----------
    backend
        ``auto`` picks Numba when installed, else chunked NumPy.
        ``numba`` requires Numba. ``numpy`` forces the chunked gather path.
    cell_chunk
        Only for the NumPy backend: cells per tile. ``None`` chooses a
        tile that shares about 64 MiB of gather workspace across workers.
        An explicit value overrides this automatic budget.
    """
    ranks = np.asarray(ranks)
    if ranks.ndim != 2:
        raise ValueError("ranks must be cells × genes")
    n_cells, n_genes = ranks.shape
    cutoff = derive_rank_cutoff(auc_threshold, n_genes)
    idx, wgt, offsets, n_present = _pack_regulons(gene_indices, weights, n_genes)
    n_reg = offsets.size - 1
    if n_reg == 0:
        return np.zeros((n_cells, 0), dtype=np.float64)

    requested = str(backend).lower()
    if requested not in {"auto", "numba", "numpy"}:
        raise ValueError("backend must be auto, numba, or numpy")
    use_numba = requested == "numba" or (requested == "auto" and _HAS_NUMBA)
    if requested == "numba" and not _HAS_NUMBA:
        raise RuntimeError("backend='numba' requested but Numba is unavailable")

    if use_numba:
        _bind_numba_threads(n_jobs)
        denom = np.zeros(n_reg, dtype=np.float64)
        nonempty = np.flatnonzero(np.diff(offsets))
        if nonempty.size:
            denom[nonempty] = (float(cutoff) + 1.0) * np.add.reduceat(wgt, offsets[nonempty])
        auc = np.zeros((n_cells, n_reg), dtype=np.float64)
        _auc_fused_kernel(
            np.ascontiguousarray(ranks),
            np.ascontiguousarray(idx, dtype=np.int64),
            np.ascontiguousarray(wgt, dtype=np.float64),
            np.ascontiguousarray(offsets, dtype=np.int64),
            float(cutoff),
            np.ascontiguousarray(denom, dtype=np.float64),
            auc,
        )
    else:
        auc = _auc_numpy_chunked(
            ranks,
            idx,
            wgt,
            offsets,
            float(cutoff),
            cell_chunk=cell_chunk,
            n_jobs=n_jobs,
        )
    return _apply_min_overlap(auc, n_present, n_signature_genes, min_overlap)


def aucell(
    expression: np.ndarray,
    gene_indices: list[np.ndarray],
    weights: list[np.ndarray] | None = None,
    *,
    auc_threshold: float = 0.05,
    seed: int | None = None,
    n_signature_genes: np.ndarray | None = None,
    min_overlap: float = 0.80,
    backend: str = "auto",
    cell_chunk: int | None = None,
    n_jobs: int | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Rank cells then score regulons. Returns ``(ranks, auc)``."""
    ranks = rank_expression(expression, seed=seed, n_jobs=n_jobs)
    auc = aucell_from_ranks(
        ranks,
        gene_indices,
        weights,
        auc_threshold=auc_threshold,
        n_signature_genes=n_signature_genes,
        min_overlap=min_overlap,
        backend=backend,
        cell_chunk=cell_chunk,
        n_jobs=n_jobs,
    )
    return ranks, auc
