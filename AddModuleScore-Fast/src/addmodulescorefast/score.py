"""Seurat ``AddModuleScore`` (Tirosh 2016 / Satija lab).

Official Φ (Seurat v5 ``utilities.R``):

1. Gene means over cells; order genes by mean; jitter ``rnorm/1e30``.
2. ``ggplot2::cut_number(..., n = nbin, labels = FALSE, right = FALSE)``.
3. For each feature, ``sample`` ``ctrl`` genes from the **same bin**
   (the feature itself is in the pool). Concatenate, then ``unique``.
4. Score = ``colMeans(features) − colMeans(control)``.

Operators: **A** mean as a reduction along genes; **B** unique control
index set (the multiset of draws is not the score); **D** shared bins
across gene sets; **C** no extra copies of the expression matrix.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse


def cut_number(x: np.ndarray, nbin: int) -> np.ndarray:
    """ggplot2 ``cut_number`` / R ``cut(..., right=FALSE, include.lowest=TRUE)``.

    Quantiles are R type 7 (NumPy ``linear``). Duplicate breaks raise, matching
    ggplot2 when there are not enough distinct values for ``nbin`` bins.
    """
    x = np.asarray(x, dtype=np.float64)
    nbin = int(nbin)
    if nbin < 1:
        raise ValueError("nbin must be >= 1")
    brk = np.quantile(x, np.linspace(0.0, 1.0, nbin + 1), method="linear")
    if np.any(np.diff(brk) == 0.0):
        raise ValueError("Insufficient data values to produce n bins")
    bins = np.digitize(x, brk[1:], right=False)
    return np.clip(bins, 0, nbin - 1).astype(np.intp)


def sample_control_genes(
    feature_index: np.ndarray,
    bins: np.ndarray,
    *,
    ctrl: int,
    rng: np.random.Generator,
    bin_pools=None,
) -> np.ndarray:
    """Seurat per-feature same-bin ``sample``, then ``unique``."""
    ctrl = int(ctrl)
    if ctrl < 1:
        raise ValueError("ctrl must be >= 1")
    feature_index = np.asarray(feature_index, dtype=np.intp)
    drawn: list[np.ndarray] = []
    for g in feature_index:
        pool = (np.flatnonzero(bins == bins[int(g)]) if bin_pools is None
                else bin_pools[int(bins[int(g)])])
        if pool.size < ctrl:
            raise ValueError(
                f"bin of gene {int(g)} has {pool.size} genes; ctrl={ctrl}"
            )
        drawn.append(rng.choice(pool, size=ctrl, replace=False))
    if not drawn:
        return np.array([], dtype=np.intp)
    return np.unique(np.concatenate(drawn))


def module_score_from_indices(
    expression: np.ndarray,
    feature_index: np.ndarray,
    control_index: np.ndarray,
) -> np.ndarray:
    """``colMeans(features) − colMeans(ctrl)`` on a cells × genes matrix."""
    expression = np.asarray(expression, dtype=np.float64)
    feature_index = np.asarray(feature_index, dtype=np.intp)
    control_index = np.asarray(control_index, dtype=np.intp)
    if feature_index.size < 1:
        raise ValueError("empty feature set")
    feat = expression[:, feature_index].mean(axis=1)
    if control_index.size < 1:
        return feat
    return feat - expression[:, control_index].mean(axis=1)


class ModuleScorePlan:
    """Fixed feature/control memberships; reuse without resampling controls.

    Feature duplicates and explicitly supplied control duplicates keep their
    multiplicities. Sampled controls have already been made unique. Positive
    feature/control sums are evaluated separately before subtracting means.
    """

    def __init__(self, n_genes, features, controls, bins):
        self.n_genes = int(n_genes)
        self.features = tuple(np.asarray(x, dtype=np.intp).copy() for x in features)
        self.controls = tuple(np.asarray(x, dtype=np.intp).copy() for x in controls)
        self.bins = np.asarray(bins).copy()
        nsets = len(features)
        rows, cols, denominators = [], [], []
        for column, indices in enumerate((*self.features, *self.controls)):
            if column < nsets and not indices.size:
                raise ValueError("empty feature set")
            if np.any((indices < -self.n_genes) | (indices >= self.n_genes)):
                raise IndexError("gene index out of range")
            rows.extend((indices % self.n_genes).tolist())
            cols.extend([column] * indices.size)
            denominators.append(max(1, indices.size))
        self.memberships = sparse.csr_matrix(
            (np.ones(len(rows)), (rows, cols)), shape=(self.n_genes, 2 * nsets))
        self.denominators = np.asarray(denominators, dtype=np.float64)

    def score(self, expression):
        if not sparse.issparse(expression):
            expression = np.asarray(expression, dtype=np.float64)
        if expression.ndim != 2 or expression.shape[1] != self.n_genes:
            raise ValueError("expression must be cells × genes matching the plan")
        sums = expression @ self.memberships
        if sparse.issparse(sums):
            sums = sums.toarray()
        means = sums / self.denominators
        nsets = len(self.features)
        return means[:, :nsets] - means[:, nsets:]


def prepare_module_score(
    expression: np.ndarray,
    features,
    *,
    nbin: int = 24,
    ctrl: int = 100,
    seed: int = 1,
    control_indices=None,
    gene_means=None,
) -> ModuleScorePlan:
    """Prepare shared bins, one pool per bin and fixed scoring memberships.

    ``features`` is a sequence of integer gene-index arrays. Returns
    a reusable ModuleScorePlan, with the selected controls available for audit.

    Pass ``control_indices`` (one array per set) to skip sampling and
    evaluate the exact mean-difference Φ on a given control set. NumPy
    ``Generator(PCG64)`` does **not** match R ``sample()``; use the
    R path or shared indices when bit-identity with Seurat is required.
    ``gene_means`` may reuse means computed on the same cells, genes and
    expression values. It does not change sampling or the control pools.
    """
    if not hasattr(expression, "shape"):
        expression = np.asarray(expression, dtype=np.float64)
    if len(expression.shape) != 2:
        raise ValueError("expression must be cells × genes")
    sets = [np.atleast_1d(np.asarray(s, dtype=np.intp)) for s in features]
    if not sets:
        raise ValueError("need at least one feature set")

    n_genes = expression.shape[1]
    if gene_means is not None:
        gene_means = np.asarray(gene_means, dtype=np.float64)
        if gene_means.shape != (n_genes,) or not np.isfinite(gene_means).all():
            raise ValueError("gene_means must be finite and match the gene axis")
    if control_indices is not None:
        controls = [np.asarray(control_indices[j], dtype=np.intp) for j in range(len(sets))]
        return ModuleScorePlan(n_genes, sets, controls, np.zeros(n_genes, dtype=np.intp))

    if gene_means is None:
        if sparse.issparse(expression):
            sums = expression.astype(np.float64, copy=False).sum(axis=0)
            gene_means = np.asarray(sums).ravel() / expression.shape[0]
        else:
            gene_means = np.asarray(expression, dtype=np.float64).mean(axis=0)
    rng = np.random.default_rng(int(seed))
    jitter = rng.normal(loc=0.0, scale=1.0, size=n_genes) / 1e30
    order = np.argsort(gene_means, kind="mergesort")
    ordered_vals = gene_means[order] + jitter[order]
    ordered_bins = cut_number(ordered_vals, nbin)
    bins = np.empty(n_genes, dtype=np.intp)
    bins[order] = ordered_bins

    pools = {int(label): np.flatnonzero(bins == label) for label in np.unique(bins)}
    controls = [sample_control_genes(feat, bins, ctrl=ctrl, rng=rng, bin_pools=pools)
                for feat in sets]
    return ModuleScorePlan(n_genes, sets, controls, bins)


def add_module_score(expression, features, *, nbin=24, ctrl=100, seed=1,
                     control_indices=None, gene_means=None) -> np.ndarray:
    """Seurat mean differences with unchanged NumPy sampling semantics.

    Preparation and all score evaluation are included in this convenience
    call. Use prepare_module_score to reuse fixed controls across cell blocks.
    """
    plan = prepare_module_score(expression, features, nbin=nbin, ctrl=ctrl,
                                seed=seed, control_indices=control_indices,
                                gene_means=gene_means)
    return plan.score(expression)
