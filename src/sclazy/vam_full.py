"""Complete VAM (Variance-Adjusted Mahalanobis) scoring with Gamma calibration.

Extends VAM-Fast's exact diagonal squared distance kernel with CRAN VAM 1.1.0's
per-set null permutation Gamma calibration (method-of-moments fit + Gamma CDF
scores and one-sided p-values), while reusing shared per-gene means/variances
and evaluating permuted distances via blocked sparse matrix multiplications.

Reference: Frost (2020), Nucleic Acids Research 48(16):e94; CRAN VAM 1.1.0.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from scipy import sparse
from scipy.stats import gamma as gamma_dist

from vamfast.core import _expression_and_stats, _positive_vector, vam_distance


def _fit_gamma_cdf(obs: np.ndarray, null_dist: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Method-of-moments Gamma fit matching CRAN VAM::vam.

    Matches R's ``MASS::fitdistr`` / MoM initialization for positive null distances:
    shape = mean^2 / var, scale = var / mean (with sample variance ddof=1).
    """
    pos = null_dist[null_dist > 0.0]
    if pos.size < 2:
        cdf = np.zeros_like(obs, dtype=np.float64)
        return cdf, 1.0 - cdf, np.nan, np.nan
    mu = float(pos.mean())
    var = float(pos.var(ddof=1))
    if not np.isfinite(var) or var <= 0.0 or mu <= 0.0:
        cdf = np.zeros_like(obs, dtype=np.float64)
        return cdf, 1.0 - cdf, np.nan, np.nan
    shape = (mu * mu) / var
    scale = var / mu
    cdf = np.zeros_like(obs, dtype=np.float64)
    nz = obs > 0.0
    if np.any(nz):
        cdf[nz] = gamma_dist.cdf(obs[nz], a=shape, scale=scale)
    return cdf, 1.0 - cdf, shape, scale


def vam_full(
    expression,
    gene_sets: Sequence[Sequence[int]],
    *,
    tech_var_prop=None,
    gene_weights=None,
    set_weights=None,
    center: bool = False,
    gamma: bool = True,
    n_null_perms: int = 1,
    seed: int = 21,
    block_size: int = 256,
    gene_means=None,
    gene_variances=None,
    null_permutations: Sequence[np.ndarray] | None = None,
) -> dict[str, np.ndarray]:
    """Complete VAM scoring: squared distances + Gamma-calibrated CDF scores & p-values.

    Parameters
    ----------
    expression : cells x genes finite nonnegative dense or sparse matrix.
    gene_sets : sequence of 0-based integer gene index sequences.
    gamma : if True, fit per-set Gamma null distribution via gene-wise cell
        permutations (exact CRAN VAM formulation) and return CDF scores.
    n_null_perms : number of permutation replicates per gene set (CRAN default: 1,
        giving ``n_cells`` null distances per set).
    seed : RNG seed when ``null_permutations`` is not supplied.
    null_permutations : optional sequence of explicit permutation index arrays
        (one per gene set, shape ``(n_cells, len(valid_genes_in_set))``) for
        exact bitwise/numerical cross-validation against reference implementations.
    """
    x, means, variances = _expression_and_stats(
        expression, block_size, gene_means, gene_variances
    )
    distances = vam_distance(
        x,
        gene_sets,
        tech_var_prop=tech_var_prop,
        gene_weights=gene_weights,
        set_weights=set_weights,
        center=center,
        block_size=block_size,
        gene_means=means,
        gene_variances=variances,
    )
    if not gamma:
        return {"distance": distances}

    n_cells, n_genes = x.shape
    sets = list(gene_sets)
    n_sets = len(sets)
    technical = variances.copy()
    if tech_var_prop is not None:
        technical *= _positive_vector(tech_var_prop, n_genes, "tech_var_prop")
    weights = (
        np.ones(n_genes, dtype=np.float64)
        if gene_weights is None
        else _positive_vector(gene_weights, n_genes, "gene_weights")
    )
    valid = (means > 0) & (variances > 0)

    is_sp = sparse.issparse(x)
    x_csc = x.tocsc(copy=False) if is_sp else x

    cdf_scores = np.empty((n_cells, n_sets), dtype=np.float64)
    p_values = np.empty((n_cells, n_sets), dtype=np.float64)
    shapes = np.empty(n_sets, dtype=np.float64)
    scales = np.empty(n_sets, dtype=np.float64)

    rng = np.random.RandomState(int(seed))

    # Pre-cache squared/centered columns only for genes appearing in at least one set
    used_genes = set()
    parsed_sets = []
    for s_idx, genes in enumerate(sets):
        idx = np.asarray(genes, dtype=np.intp)
        curr_w = (
            weights[idx]
            if set_weights is None
            else _positive_vector(set_weights[s_idx], idx.size, f"set_weights[{s_idx}]")
        )
        keep = valid[idx]
        idx = idx[keep]
        coeff = curr_w[keep] / technical[idx]
        parsed_sets.append((idx, coeff))
        used_genes.update(idx.tolist())

    # Cache per-gene weighted-unit squared expression vectors once across all sets
    col_sq_cache: dict[int, np.ndarray] = {}
    for g in sorted(used_genes):
        col = x_csc[:, g].toarray().ravel() if is_sp else x[:, g]
        if center:
            col = col - means[g]
        col_sq_cache[g] = np.square(col)

    for s_idx, (idx, coeff) in enumerate(parsed_sets):
        if null_permutations is not None:
            perm_mat = np.asarray(null_permutations[s_idx], dtype=np.intp)
            null_d = np.zeros(perm_mat.shape[0], dtype=np.float64)
            for k, (g, c_val) in enumerate(zip(idx, coeff)):
                null_d += c_val * col_sq_cache[int(g)][perm_mat[:, k]]
        else:
            null_d = np.zeros(n_cells * int(n_null_perms), dtype=np.float64)
            for rep in range(int(n_null_perms)):
                acc = np.zeros(n_cells, dtype=np.float64)
                for g, c_val in zip(idx, coeff):
                    perm = rng.permutation(n_cells)
                    acc += c_val * col_sq_cache[int(g)][perm]
                null_d[rep * n_cells : (rep + 1) * n_cells] = acc

        cdf_s, p_s, sh, sc = _fit_gamma_cdf(distances[:, s_idx], null_d)
        cdf_scores[:, s_idx] = cdf_s
        p_values[:, s_idx] = p_s
        shapes[s_idx] = sh
        scales[s_idx] = sc

    return {
        "distance": distances,
        "cdf": cdf_scores,
        "p_value": p_values,
        "gamma_shape": shapes,
        "gamma_scale": scales,
    }
