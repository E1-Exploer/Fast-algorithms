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

The current path prepares actual-length members once. Numba walks only
those members, while NumPy reduces a two-dimensional cell-by-member block.
Neither backend pads every signature to the longest signature length.
"""

from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor

import numpy as np

try:
    from numba import njit, prange, set_num_threads

    _HAS_NUMBA = True
except ImportError:  # pragma: no cover - exercised when numba missing
    _HAS_NUMBA = False
    set_num_threads = None  # type: ignore[assignment]



def aucell_thread_count() -> int:
    """Host logical cores for Numba / NumPy AUCell workers.

    Never a hardcoded 8. ``AUCELLFAST_NUM_THREADS`` overrides.
    """
    raw = os.environ.get("AUCELLFAST_NUM_THREADS") or os.environ.get("EPAB_FAST_N_JOBS")
    if raw is not None and raw != "":
        try:
            host = int(raw)
        except (TypeError, ValueError):
            host = os.cpu_count() or 1
    else:
        host = os.cpu_count() or 1
    return max(1, int(host))


_NUMBA_BOUND = False


def _bind_numba_threads() -> int:
    global _NUMBA_BOUND
    n = aucell_thread_count()
    if _HAS_NUMBA and set_num_threads is not None and not _NUMBA_BOUND:
        set_num_threads(n)
        _NUMBA_BOUND = True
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
    expr = np.asarray(expression, dtype=np.float64)
    if expr.ndim != 2:
        raise ValueError("expression must be cells × genes")
    n_cells, n_genes = expr.shape
    if seed is None:
        perm = np.arange(n_genes)
        work = expr
    else:
        perm = np.random.RandomState(int(seed)).permutation(n_genes)
        work = expr[:, perm]
    workers = aucell_thread_count() if n_jobs is None else max(1, int(n_jobs))
    ranks_shuf = np.empty((n_cells, n_genes), dtype=np.uint32)
    rows = np.arange(n_cells, dtype=np.intp)[:, None]
    if workers <= 1 or n_cells < 256:
        order = np.argsort(-work, axis=1, kind="stable")
        ranks_shuf[rows, order] = np.arange(n_genes, dtype=np.uint32)
    else:
        bounds = np.linspace(0, n_cells, workers + 1, dtype=np.int64)

        def _rank_block(start: int, stop: int) -> None:
            order = np.argsort(-work[start:stop], axis=1, kind="stable")
            block_rows = np.arange(stop - start, dtype=np.intp)[:, None]
            block = np.empty((stop - start, n_genes), dtype=np.uint32)
            block[block_rows, order] = np.arange(n_genes, dtype=np.uint32)
            ranks_shuf[start:stop] = block

        with ThreadPoolExecutor(max_workers=workers) as pool:
            futs = []
            for i in range(workers):
                start = int(bounds[i])
                stop = int(bounds[i + 1])
                if stop > start:
                    futs.append(pool.submit(_rank_block, start, stop))
            for fut in futs:
                fut.result()
    if seed is None:
        return ranks_shuf
    ranks = np.empty_like(ranks_shuf)
    ranks[:, perm] = ranks_shuf
    return ranks


def _pad_regulons(
    gene_indices: list[np.ndarray],
    weights: list[np.ndarray] | None,
    n_genes: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    n_reg = len(gene_indices)
    lengths = np.array([np.asarray(g).size for g in gene_indices], dtype=int)
    max_k = int(lengths.max()) if n_reg else 0
    idx = np.full((n_reg, max_k), -1, dtype=np.intp)
    wgt = np.zeros((n_reg, max_k), dtype=np.float64)
    present = np.zeros(n_reg, dtype=np.float64)
    for i, genes in enumerate(gene_indices):
        g = np.asarray(genes, dtype=np.intp)
        if np.any((g < 0) | (g >= n_genes)):
            raise ValueError("gene index out of range")
        k = g.size
        idx[i, :k] = g
        if weights is None:
            wgt[i, :k] = 1.0
        else:
            ww = np.asarray(weights[i], dtype=np.float64)
            if ww.size != k:
                raise ValueError("weights and gene_indices length mismatch")
            wgt[i, :k] = ww
        present[i] = k
    return idx, wgt, present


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
    def _auc_ragged_kernel(ranks, indices, weights, offsets, cutoff, denom, out):
        for cell in prange(ranks.shape[0]):
            for signature in range(offsets.size - 1):
                total = 0.0
                for edge in range(offsets[signature], offsets[signature + 1]):
                    difference = cutoff - ranks[cell, indices[edge]]
                    if difference > 0:
                        total += weights[edge] * difference
                if denom[signature] > 0:
                    out[cell, signature] = total / denom[signature]

class AUCellPlan:
    """Prepare actual-length signature members once for many rank blocks.

    Member order, duplicate members, per-member weights and original-signature
    overlap denominators retain AUCell's existing meaning. No longest-set
    padding is stored or visited by either backend.
    """

    def __init__(self, gene_indices, n_genes, weights=None, *, auc_threshold=.05,
                 n_signature_genes=None, min_overlap=.8):
        self.n_genes = int(n_genes)
        self.cutoff = derive_rank_cutoff(auc_threshold, self.n_genes)
        indices, weight_parts, lengths, sums = [], [], [], []
        for signature, members in enumerate(gene_indices):
            members = np.asarray(members, dtype=np.intp).ravel()
            if np.any((members < 0) | (members >= self.n_genes)):
                raise ValueError("gene index out of range")
            values = (np.ones(members.size) if weights is None else
                      np.asarray(weights[signature], dtype=np.float64).ravel())
            if values.size != members.size:
                raise ValueError("weights and gene_indices length mismatch")
            indices.append(members.copy())
            weight_parts.append(values.copy())
            lengths.append(members.size)
            sums.append(values.sum())
        self.offsets = np.r_[0, np.cumsum(lengths)].astype(np.int64)
        self.indices = np.concatenate(indices) if indices else np.empty(0, dtype=np.intp)
        self.weights = np.concatenate(weight_parts) if weight_parts else np.empty(0)
        self.denominator = (self.cutoff + 1.0) * np.asarray(sums)
        self.present = np.asarray(lengths, dtype=np.float64)
        self.n_signature_genes = (None if n_signature_genes is None else
                                  np.asarray(n_signature_genes, dtype=np.float64).copy())
        self.min_overlap = min_overlap
        self.nonempty = np.flatnonzero(self.present > 0)

    def score(self, ranks, *, backend="auto", cell_chunk=None, n_jobs=None):
        ranks = np.asarray(ranks)
        if ranks.ndim != 2 or ranks.shape[1] != self.n_genes:
            raise ValueError("ranks must be cells × genes matching the plan")
        output = np.zeros((ranks.shape[0], self.present.size))
        if not self.present.size:
            return output
        requested = str(backend).lower()
        if requested not in {"auto", "numba", "numpy"}:
            raise ValueError("backend must be auto, numba, or numpy")
        if requested == "numba" and not _HAS_NUMBA:
            raise RuntimeError("backend='numba' requested but Numba is unavailable")
        if requested == "numba" or (requested == "auto" and _HAS_NUMBA):
            _bind_numba_threads()
            _auc_ragged_kernel(np.ascontiguousarray(ranks, dtype=np.float64),
                               self.indices, self.weights, self.offsets,
                               float(self.cutoff), self.denominator, output)
        elif self.indices.size:
            if cell_chunk is None:
                cell_chunk = max(1, min(ranks.shape[0], 8_000_000 // self.indices.size))
            cell_chunk = max(1, int(cell_chunk))
            starts = list(range(0, ranks.shape[0], cell_chunk))
            workers = aucell_thread_count() if n_jobs is None else max(1, int(n_jobs))
            workers = max(1, min(workers, len(starts)))
            good = self.denominator[self.nonempty] > 0

            def tile(start):
                stop = min(start + cell_chunk, ranks.shape[0])
                contribution = ranks[start:stop, self.indices].astype(np.float64)
                np.subtract(self.cutoff, contribution, out=contribution)
                np.maximum(contribution, 0, out=contribution)
                contribution *= self.weights
                totals = np.add.reduceat(contribution, self.offsets[self.nonempty], axis=1)
                output[start:stop, self.nonempty[good]] = totals[:, good] / self.denominator[self.nonempty[good]]

            if workers == 1:
                for start in starts:
                    tile(start)
            else:
                with ThreadPoolExecutor(max_workers=workers) as pool:
                    list(pool.map(tile, starts))
        return _apply_min_overlap(output, self.present, self.n_signature_genes, self.min_overlap)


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
        ``numba`` requires Numba. ``numpy`` forces the chunked actual-length reduction path.
    cell_chunk
        Only for the NumPy backend: cells per tile. ``None`` chooses a
        tile that keeps the contribution workspace near 64 MiB.
    """
    ranks = np.asarray(ranks)
    if ranks.ndim != 2:
        raise ValueError("ranks must be cells × genes")
    plan = AUCellPlan(gene_indices, ranks.shape[1], weights,
                      auc_threshold=auc_threshold, n_signature_genes=n_signature_genes,
                      min_overlap=min_overlap)
    return plan.score(ranks, backend=backend, cell_chunk=cell_chunk, n_jobs=n_jobs)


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
