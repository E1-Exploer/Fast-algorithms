"""Equivalent diagonal VAM distances, with shared per-gene statistics.

Reference: Frost (2020), VAM; CRAN VAM 1.1.0, R/VAM.R.
This module does not compute or alter the per-set random null distribution.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from scipy import sparse


def _expression_and_stats(expression, block_size, gene_means=None, gene_variances=None):
    if sparse.issparse(expression):
        x = sparse.csr_matrix(expression, dtype=np.float64)
        if not x.has_canonical_format:
            x = x.copy()
            x.sum_duplicates()
        values = x.data
    else:
        x = np.asarray(expression, dtype=np.float64)
        values = x
    if x.ndim != 2 or x.shape[0] < 2 or x.shape[1] == 0:
        raise ValueError("expression must have at least two cells and one gene")
    if not np.all(np.isfinite(values)) or np.any(values < 0):
        raise ValueError("VAM expects finite, nonnegative normalized expression")

    if gene_means is not None or gene_variances is not None:
        if gene_means is None or gene_variances is None:
            raise ValueError("gene_means and gene_variances must be supplied together")
        means = np.asarray(gene_means, dtype=np.float64)
        variances = np.asarray(gene_variances, dtype=np.float64)
        if (means.shape != (x.shape[1],) or variances.shape != means.shape
                or not np.isfinite(means).all() or not np.isfinite(variances).all()
                or np.any(means < 0) or np.any(variances < 0)):
            raise ValueError("precomputed statistics must be finite nonnegative vectors matching genes")
        return x, means, variances

    if sparse.issparse(x):
        means = np.asarray(x.sum(axis=0)).ravel() / x.shape[0]
        # Evaluate deviations directly, avoiding E[x^2] - E[x]^2 cancellation.
        stored = np.bincount(x.indices, minlength=x.shape[1])
        sumsq = (x.shape[0] - stored) * means * means
        for start in range(0, x.shape[0], block_size):
            left, right = x.indptr[start], x.indptr[min(start + block_size, x.shape[0])]
            indices = x.indices[left:right]
            deviations = x.data[left:right] - means[indices]
            np.square(deviations, out=deviations)
            sumsq += np.bincount(indices, weights=deviations, minlength=x.shape[1])
        variances = sumsq / (x.shape[0] - 1)
        constant = (x.min(axis=0).toarray().ravel() ==
                    x.max(axis=0).toarray().ravel())
        variances[constant] = 0
    else:
        means = x.mean(axis=0)
        sumsq = np.zeros(x.shape[1], dtype=np.float64)
        for start in range(0, x.shape[0], block_size):
            deviations = x[start:start + block_size] - means
            np.square(deviations, out=deviations)
            sumsq += deviations.sum(axis=0)
        variances = sumsq / (x.shape[0] - 1)
        variances[np.ptp(x, axis=0) == 0] = 0
    return x, means, variances


def _positive_vector(values, length, name):
    vector = np.asarray(values, dtype=np.float64)
    if vector.shape != (length,) or not np.all(np.isfinite(vector)) or np.any(vector <= 0):
        raise ValueError(f"{name} must contain {length} finite positive values")
    return vector


def vam_distance(
    expression,
    gene_sets: Sequence[Sequence[int]],
    *,
    tech_var_prop=None,
    gene_weights=None,
    set_weights=None,
    center: bool = False,
    block_size: int = 256,
    gene_means=None,
    gene_variances=None,
) -> np.ndarray:
    """Return cells × gene sets VAM squared distances.

    expression: finite nonnegative cells × genes dense or SciPy sparse matrix.
    gene_sets: sequences of zero-based gene indices; overlaps are supported.
    tech_var_prop: optional per-gene positive technical-variance proportions.
    gene_weights: optional shared positive per-gene weights.
    set_weights: alternatively, a sequence of positive weight vectors, one for
        each gene set in its original index order.
    center: subtract the per-gene mean before computing squared distances.
    block_size: maximum cells in a temporary expression block.
    gene_means/gene_variances: optional statistics from this exact expression
        matrix and cell/gene order. Variances use n-1 and must be zero for
        constant genes. Passing both avoids computing these statistics again.

    Sample variances use n-1, just like R's var(). Zero-mean and constant genes
    are removed, matching VAM's distance domain. A set with no remaining genes
    raises ValueError rather than assigning a biological activity score.
    Gamma calibration, CDF scores and p-values are deliberately not returned.
    """
    if not isinstance(block_size, (int, np.integer)) or isinstance(block_size, bool) or block_size < 1:
        raise ValueError("block_size must be a positive integer")
    x, means, variances = _expression_and_stats(
        expression, block_size, gene_means, gene_variances)
    n_cells, n_genes = x.shape
    sets = list(gene_sets)
    if not sets:
        raise ValueError("at least one gene set is required")
    if gene_weights is not None and set_weights is not None:
        raise ValueError("use gene_weights or set_weights, not both")
    technical = variances.copy()
    if tech_var_prop is not None:
        technical *= _positive_vector(tech_var_prop, n_genes, "tech_var_prop")
    weights = np.ones(n_genes) if gene_weights is None else _positive_vector(
        gene_weights, n_genes, "gene_weights")
    if set_weights is not None and len(set_weights) != len(sets):
        raise ValueError("set_weights must have one vector per gene set")
    valid = (means > 0) & (variances > 0)

    rows, cols, coefficients = [], [], []
    for set_index, genes in enumerate(sets):
        indices = np.asarray(genes)
        if indices.ndim != 1 or indices.size == 0 or indices.dtype.kind not in "iu":
            raise ValueError("gene sets must contain nonempty integer index vectors")
        if np.any(indices < 0) or np.any(indices >= n_genes):
            raise ValueError("gene index outside the expression matrix")
        current_weights = weights[indices] if set_weights is None else _positive_vector(
            set_weights[set_index], indices.size, f"set_weights[{set_index}]")
        keep = valid[indices]
        indices = indices[keep]
        if indices.size == 0:
            raise ValueError(f"gene set {set_index} has no nonconstant positive-mean genes")
        rows.extend(indices.tolist())
        cols.extend([set_index] * indices.size)
        coefficients.extend((current_weights[keep] / technical[indices]).tolist())

    memberships = sparse.csr_matrix((coefficients, (rows, cols)),
                                   shape=(n_genes, len(sets)))
    # Only expressed genes actually participating in a set enter multiplication.
    needed = np.unique(np.asarray(rows, dtype=np.intp))
    memberships = memberships[needed]
    scores = np.empty((n_cells, len(sets)), dtype=np.float64)
    for start in range(0, n_cells, block_size):
        stop = min(start + block_size, n_cells)
        block = x[start:stop, needed]
        if center:
            # Direct centering is stable even for a large nearly constant offset;
            # X^2 - 2*mean*X + mean^2 would suffer catastrophic cancellation.
            block = block.toarray() if sparse.issparse(block) else block.copy()
            block -= means[needed]
            np.square(block, out=block)
        elif sparse.issparse(block):
            block = block.copy()
            np.square(block.data, out=block.data)
        else:
            block = np.square(block)
        product = block @ memberships
        scores[start:stop] = product.toarray() if sparse.issparse(product) else product
    return scores
