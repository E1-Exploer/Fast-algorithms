"""UCell Mann–Whitney signature scores (Andreatta & Carmona 2021).

Official Φ (``u_stat`` in UCell ``HelperFunctions.R``):

* Per-cell ranks of genes, highest expression = 1 (``frankv(..., order=-1)``,
  ``ties.method="average"``).
* Ranks ≥ ``maxRank`` are clipped to ``maxRank``. Missing genes (impute)
  contribute ``maxRank`` each.
* ``rank_sum_min = n (n+1)/2``
* ``score = 1 − (rank_sum − rank_sum_min) / (n · maxRank − rank_sum_min)``
* Optional negative signatures: ``max(u_pos − w_neg · u_neg, 0)``.

Operators: **A** batched rank + clip; **B** rank-sum is sufficient for U;
**C** cell tiles; **D** one ranking reused across signatures.
"""

from __future__ import annotations

import numpy as np
from scipy.stats import rankdata


def rank_genes(expression: np.ndarray) -> np.ndarray:
    """UCell ranks: genes × cells, 1 = highest expression, average ties."""
    expression = np.asarray(expression, dtype=np.float64)
    if expression.ndim != 2:
        raise ValueError("expression must be genes × cells")
    return rankdata(-expression, axis=0, method="average")


def u_stat(
    ranks: np.ndarray,
    gene_idx: np.ndarray,
    *,
    max_rank: int,
    n_missing: int = 0,
) -> np.ndarray:
    """``u_stat`` for one signature. ``ranks`` is genes × cells."""
    ranks = np.asarray(ranks, dtype=np.float64)
    gene_idx = np.asarray(gene_idx, dtype=np.intp)
    max_rank = int(max_rank)
    n_missing = int(n_missing)
    n_sig = int(gene_idx.size) + n_missing
    if n_sig <= 0:
        return np.zeros(ranks.shape[1], dtype=np.float64)
    if n_sig > max_rank:
        raise ValueError("signature longer than maxRank")
    rank_sum = np.full(ranks.shape[1], n_missing * max_rank, dtype=np.float64)
    if gene_idx.size:
        sub = np.minimum(ranks[gene_idx], max_rank)
        rank_sum = rank_sum + sub.sum(axis=0)
    rank_sum_min = n_sig * (n_sig + 1) / 2.0
    denom = n_sig * max_rank - rank_sum_min
    return 1.0 - (rank_sum - rank_sum_min) / denom


def ucell_scores(
    expression: np.ndarray,
    signatures,
    *,
    max_rank: int = 1500,
    w_neg: float = 1.0,
    missing: str = "impute",
    ranks: np.ndarray | None = None,
) -> np.ndarray:
    """UCell scores, ``(n_cells, n_signatures)``.

    ``expression`` is genes × cells. Each signature is an integer index
    array; suffix convention of UCell (``GENE-`` negative) is **not**
    parsed here — pass ``(pos_idx, neg_idx)`` tuples for two-sided sets,
    or a single index array for positive-only.
    """
    expression = np.asarray(expression, dtype=np.float64)
    n_genes, n_cells = expression.shape
    max_rank = int(min(int(max_rank), n_genes))
    if ranks is None:
        ranks = rank_genes(expression)
    else:
        ranks = np.asarray(ranks, dtype=np.float64)
        if ranks.shape != expression.shape:
            raise ValueError("ranks shape must match expression")

    def _present_missing(idx) -> tuple[np.ndarray, int]:
        idx = np.atleast_1d(np.asarray(idx, dtype=np.intp))
        if idx.size == 0:
            return idx, 0
        ok = (idx >= 0) & (idx < n_genes)
        n_miss = int((~ok).sum())
        present = idx[ok]
        if missing == "skip":
            return present, 0
        if missing != "impute":
            raise ValueError("missing must be 'impute' or 'skip'")
        return present, n_miss

    scores = np.empty((n_cells, len(signatures)), dtype=np.float64)
    w_neg = float(w_neg)
    for j, sig in enumerate(signatures):
        if isinstance(sig, tuple) and len(sig) == 2:
            pos, n_pos_miss = _present_missing(sig[0])
            neg, n_neg_miss = _present_missing(sig[1])
            u_p = u_stat(ranks, pos, max_rank=max_rank, n_missing=n_pos_miss)
            u_n = u_stat(ranks, neg, max_rank=max_rank, n_missing=n_neg_miss)
            diff = u_p - w_neg * u_n
            scores[:, j] = np.clip(diff, 0.0, None)
        else:
            pos, n_miss = _present_missing(sig)
            scores[:, j] = u_stat(ranks, pos, max_rank=max_rank, n_missing=n_miss)
    return scores
