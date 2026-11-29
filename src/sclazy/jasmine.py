"""Exact-equivalent JASMINE single-cell gene-set scoring.

Reference: Noureen et al. (2022), eLife, "Signature-scoring methods developed
for bulk samples are not adequate for cancer single-cell RNA sequencing data".

Key scLazy insight:
For nonnegative expression matrices, zero entries are strictly smaller than all
expressed (x > 0) entries. Therefore, given full-background ascending average
ranks ``r_full`` (genes x cells) and per-cell zero count ``z_c = n_genes - n_exp_c``,
the exact ascending average rank among expressed genes is simply:

    r_exp(g, c) = r_full(g, c) - z_c   for all g with x(g, c) > 0.

This allows JASMINE to reuse the exact same shared expression sort as AUCell,
ssGSEA, and VIPER/aREA with zero additional sorting.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from scipy import sparse
from scipy.stats import rankdata


def _build_membership_csr(
    gene_sets: Sequence[Sequence[int]], n_genes: int
) -> tuple[sparse.csr_matrix, np.ndarray]:
    sets = list(gene_sets)
    if not sets:
        raise ValueError("at least one gene set is required")
    rows, cols = [], []
    sizes = np.empty(len(sets), dtype=np.float64)
    for j, gset in enumerate(sets):
        idx = np.unique(np.asarray(gset, dtype=np.intp))
        if idx.size == 0:
            raise ValueError(f"gene set {j} is empty")
        if idx.min() < 0 or idx.max() >= n_genes:
            raise ValueError(f"gene set {j} contains out-of-range indices")
        rows.extend(idx.tolist())
        cols.extend([j] * idx.size)
        sizes[j] = float(idx.size)
    data = np.ones(len(rows), dtype=np.float64)
    mat = sparse.csr_matrix((data, (rows, cols)), shape=(n_genes, len(sets)))
    return mat, sizes


def _minmax_normalize_rows(mat: np.ndarray) -> np.ndarray:
    """Row-wise min-max normalization to [0, 1], matching JASMINE::Normalization."""
    out = np.zeros_like(mat, dtype=np.float64)
    mins = mat.min(axis=1, keepdims=True)
    maxs = mat.max(axis=1, keepdims=True)
    spans = maxs - mins
    nonzero = (spans > 0).ravel()
    if np.any(nonzero):
        out[nonzero] = (mat[nonzero] - mins[nonzero]) / spans[nonzero]
    return out


def jasmine_from_ranks(
    expression: np.ndarray | sparse.spmatrix,
    average_ranks: np.ndarray,
    gene_sets: Sequence[Sequence[int]],
    *,
    method: str = "oddsratio",
    block_size: int = 256,
) -> dict[str, np.ndarray]:
    """Compute exact JASMINE scores reusing full-background average ranks.

    Parameters
    ----------
    expression : genes x cells nonnegative dense or sparse matrix.
    average_ranks : genes x cells ascending average ranks over all genes
        (1 = lowest, n_genes = highest; identical to CellWorkflow SharedRanks.average).
    gene_sets : sequence of 0-based integer gene index sequences.
    method : {'oddsratio', 'likelihood'}.
    block_size : cell chunk size for bounded memory.

    Returns
    -------
    dict with keys 'scores', 'mean_rank', 'enrichment' (all sets x cells).
    """
    if method not in ("oddsratio", "likelihood"):
        raise ValueError("method must be 'oddsratio' or 'likelihood'")
    n_genes, n_cells = expression.shape
    if average_ranks.shape != (n_genes, n_cells):
        raise ValueError("average_ranks shape must match expression (genes x cells)")

    membership, set_sizes = _build_membership_csr(gene_sets, n_genes)
    n_sets = len(set_sizes)
    membership_t = membership.T.tocsr()  # sets x genes

    mean_rank = np.zeros((n_sets, n_cells), dtype=np.float64)
    enrich = np.zeros((n_sets, n_cells), dtype=np.float64)

    is_sp = sparse.issparse(expression)
    expr_csc = expression.tocsc(copy=False) if is_sp else np.asarray(expression, dtype=np.float64)

    for start in range(0, n_cells, block_size):
        stop = min(start + block_size, n_cells)
        part = expr_csc[:, start:stop].toarray() if is_sp else expr_csc[:, start:stop]
        if np.any(part < 0) or not np.isfinite(part).all():
            raise ValueError("JASMINE requires finite nonnegative expression")

        pos_mask = part > 0.0  # genes x block
        n_exp = pos_mask.sum(axis=0).astype(np.float64)  # (block,)
        n_zeros = float(n_genes) - n_exp

        # Exact expressed-only ascending average rank from full-background rank:
        # r_exp(g, c) = (r_full(g, c) - n_zeros[c]) * 1[x_{g,c} > 0]
        r_block = average_ranks[:, start:stop]
        r_exp = np.where(pos_mask, r_block - n_zeros[None, :], 0.0)

        # Batched sparse-dense matrix multiplies across all gene sets at once
        a = membership_t @ pos_mask.astype(np.float64)  # sets x block (expressed in set)
        rank_sum = membership_t @ r_exp  # sets x block

        # MeanRank = (rank_sum / a) / n_exp
        denom_mr = a * n_exp[None, :]
        mr_block = np.zeros_like(a)
        valid_mr = denom_mr > 0.0
        mr_block[valid_mr] = rank_sum[valid_mr] / denom_mr[valid_mr]
        mean_rank[:, start:stop] = mr_block

        # Contingency counts per (set, cell):
        # a = expressed in set, b = unexpressed in set
        # c = expressed outside set, d = unexpressed outside set
        b = set_sizes[:, None] - a
        c = n_exp[None, :] - a
        d = (float(n_genes) - set_sizes[:, None]) - c

        en_block = np.zeros_like(a)
        if method == "oddsratio":
            # Match JASMINE OR_Calc: a*d / (b*c), with 0 when a==0 or denominator==0
            num = a * d
            den = b * c
            ok = (a > 0.0) & (den > 0.0)
            en_block[ok] = num[ok] / den[ok]
        else:
            # Match JASMINE LH_Calc: (a / (a + b)) / (c / (c + d)) = a*(c+d) / (c*(a+b))
            num = a * (c + d)
            den = c * (a + b)
            ok = (a > 0.0) & (den > 0.0)
            en_block[ok] = num[ok] / den[ok]
        enrich[:, start:stop] = en_block

    norm_mr = _minmax_normalize_rows(mean_rank)
    norm_en = _minmax_normalize_rows(enrich)
    scores = 0.5 * (norm_mr + norm_en)
    return {
        "scores": scores,
        "mean_rank": mean_rank,
        "enrichment": enrich,
    }


def jasmine(
    expression: np.ndarray | sparse.spmatrix,
    gene_sets: Sequence[Sequence[int]],
    *,
    method: str = "oddsratio",
    block_size: int = 256,
) -> dict[str, np.ndarray]:
    """Standalone JASMINE scoring (genes x cells) with blocked ranking."""
    n_genes, n_cells = expression.shape
    is_sp = sparse.issparse(expression)
    expr_csc = expression.tocsc(copy=False) if is_sp else np.asarray(expression, dtype=np.float64)

    membership, set_sizes = _build_membership_csr(gene_sets, n_genes)
    n_sets = len(set_sizes)
    membership_t = membership.T.tocsr()

    mean_rank = np.zeros((n_sets, n_cells), dtype=np.float64)
    enrich = np.zeros((n_sets, n_cells), dtype=np.float64)

    for start in range(0, n_cells, block_size):
        stop = min(start + block_size, n_cells)
        part = expr_csc[:, start:stop].toarray() if is_sp else expr_csc[:, start:stop]
        ranks = rankdata(part, axis=0, method="average")
        sub = jasmine_from_ranks(
            part, ranks, gene_sets, method=method, block_size=stop - start
        )
        mean_rank[:, start:stop] = sub["mean_rank"]
        enrich[:, start:stop] = sub["enrichment"]

    norm_mr = _minmax_normalize_rows(mean_rank)
    norm_en = _minmax_normalize_rows(enrich)
    scores = 0.5 * (norm_mr + norm_en)
    return {
        "scores": scores,
        "mean_rank": mean_rank,
        "enrichment": enrich,
    }


def jasmine_reference(
    expression: np.ndarray,
    gene_sets: Sequence[Sequence[int]],
    *,
    method: str = "oddsratio",
) -> dict[str, np.ndarray]:
    """Direct per-cell, per-set reference matching Noureen et al. JASMINE.R."""
    x = np.asarray(expression, dtype=np.float64)
    n_genes, n_cells = x.shape
    sets = [np.unique(np.asarray(gs, dtype=np.intp)) for gs in gene_sets]
    n_sets = len(sets)
    mean_rank = np.zeros((n_sets, n_cells), dtype=np.float64)
    enrich = np.zeros((n_sets, n_cells), dtype=np.float64)

    for c in range(n_cells):
        col = x[:, c]
        exp_idx = np.flatnonzero(col > 0.0)
        n_exp = exp_idx.size
        if n_exp == 0:
            continue
        exp_ranks = rankdata(col[exp_idx], method="average")
        rank_map = np.zeros(n_genes, dtype=np.float64)
        rank_map[exp_idx] = exp_ranks
        exp_mask = col > 0.0

        for s, idx in enumerate(sets):
            in_exp = exp_mask[idx]
            a = int(in_exp.sum())
            b = idx.size - a
            c_cnt = n_exp - a
            d = (n_genes - idx.size) - c_cnt
            if a > 0:
                mean_rank[s, c] = float(rank_map[idx[in_exp]].mean()) / float(n_exp)
                if method == "oddsratio":
                    if b * c_cnt > 0:
                        enrich[s, c] = (a * d) / (b * c_cnt)
                else:
                    if c_cnt * (a + b) > 0:
                        enrich[s, c] = (a * (c_cnt + d)) / (c_cnt * (a + b))

    norm_mr = _minmax_normalize_rows(mean_rank)
    norm_en = _minmax_normalize_rows(enrich)
    return {
        "scores": 0.5 * (norm_mr + norm_en),
        "mean_rank": mean_rank,
        "enrichment": enrich,
    }
