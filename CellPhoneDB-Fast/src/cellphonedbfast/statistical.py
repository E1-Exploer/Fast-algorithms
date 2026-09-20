"""CellPhoneDB statistical communication scores (official mean + permutation p).

Official Φ (ventolab CellphoneDB ``method_statistical_analysis.py``):

* Cluster means of genes; complexes are the **min** of subunit means
  (and of expression fractions).
* Pair score ``(x > 0) * (y > 0) * (x + y) / 2`` for every ordered
  cluster pair (ligand cluster, receptor cluster).
* Percent mask: both partners have fraction of cells with count > 0
  strictly above ``threshold``.
* One shuffle of cell-type labels per permutation; p-value is the
  fraction of shuffled scores **strictly greater** than the observed
  score. If the observed mean is 0 or the percent mask is 0, p = 1.

Operators: **A** batched ligand–receptor outer means; **B** integer
permutation counts (the shuffled-mean cube is not stored); **C**
permutation tiles; **D** one label shuffle shared by all LR pairs.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def _as_member_list(members) -> list[np.ndarray]:
    out: list[np.ndarray] = []
    for item in members:
        arr = np.atleast_1d(np.asarray(item, dtype=np.intp))
        if arr.size < 1:
            raise ValueError("each partner must have at least one gene index")
        out.append(arr)
    if not out:
        raise ValueError("need at least one ligand–receptor pair")
    return out


def _reduce_min(gene_stats: np.ndarray, members: list[np.ndarray]) -> np.ndarray:
    """Min over subunit rows; single-subunit rows copy through."""
    n_lr = len(members)
    n_c = gene_stats.shape[1]
    out = np.empty((n_lr, n_c), dtype=np.float64)
    for i, idx in enumerate(members):
        if idx.size == 1:
            out[i] = gene_stats[idx[0]]
        else:
            out[i] = gene_stats[idx].min(axis=0)
    return out


def _cluster_onehot(labels: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    labels = np.asarray(labels)
    if labels.ndim != 1:
        raise ValueError("labels must be 1-d")
    names, inverse = np.unique(labels, return_inverse=True)
    n_cells = labels.shape[0]
    n_c = int(names.shape[0])
    sizes = np.bincount(inverse, minlength=n_c).astype(np.float64)
    if np.any(sizes <= 0):
        raise ValueError("empty cluster")
    return names, inverse, sizes, np.arange(n_cells)


def _means_from_codes(
    expression: np.ndarray,
    inverse: np.ndarray,
    sizes: np.ndarray,
    cell_index: np.ndarray,
) -> np.ndarray:
    n_genes, n_cells = expression.shape
    n_c = sizes.shape[0]
    onehot = np.zeros((n_cells, n_c), dtype=np.float64)
    onehot[cell_index, inverse] = 1.0
    return expression @ onehot / sizes


def _pair_scores(ligand_means: np.ndarray, receptor_means: np.ndarray) -> np.ndarray:
    x = ligand_means[:, :, None]
    y = receptor_means[:, None, :]
    return (0.5 * (x + y)) * (x > 0.0) * (y > 0.0)


@dataclass(frozen=True)
class StatisticalResult:
    """Cluster-pair cubes: ``(n_lr, n_clusters, n_clusters)``."""

    means: np.ndarray
    pvalues: np.ndarray
    percents: np.ndarray
    cluster_names: np.ndarray
    n_perms: int
    threshold: float


def cluster_means(expression: np.ndarray, labels: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Gene × cluster means. ``expression`` is genes × cells."""
    expression = np.asarray(expression, dtype=np.float64)
    if expression.ndim != 2:
        raise ValueError("expression must be genes × cells")
    names, inverse, sizes, cell_index = _cluster_onehot(np.asarray(labels))
    if expression.shape[1] != inverse.shape[0]:
        raise ValueError("expression cells != labels length")
    means = _means_from_codes(expression, inverse, sizes, cell_index)
    return names, means, sizes


def communication_means(
    expression: np.ndarray,
    labels: np.ndarray,
    ligand_members,
    receptor_members,
) -> tuple[np.ndarray, np.ndarray]:
    """Observed CellPhoneDB pair scores without permutation."""
    ligand_members = _as_member_list(ligand_members)
    receptor_members = _as_member_list(receptor_members)
    if len(ligand_members) != len(receptor_members):
        raise ValueError("ligand_members and receptor_members length mismatch")
    names, means, _sizes = cluster_means(expression, labels)
    lig = _reduce_min(means, ligand_members)
    rec = _reduce_min(means, receptor_members)
    return names, _pair_scores(lig, rec)


def statistical_analysis(
    expression: np.ndarray,
    labels: np.ndarray,
    ligand_members,
    receptor_members,
    *,
    n_perms: int = 1000,
    threshold: float = 0.1,
    seed: int | None = None,
) -> StatisticalResult:
    """Official CellPhoneDB statistical analysis on a gene × cell matrix.

    ``ligand_members`` / ``receptor_members`` are length-``n_lr`` sequences of
    gene-row indices. A complex is several indices; the cluster statistic is
    the min over subunits.
    """
    expression = np.asarray(expression, dtype=np.float64)
    if expression.ndim != 2:
        raise ValueError("expression must be genes × cells")
    ligand_members = _as_member_list(ligand_members)
    receptor_members = _as_member_list(receptor_members)
    if len(ligand_members) != len(receptor_members):
        raise ValueError("ligand_members and receptor_members length mismatch")
    n_perms = int(n_perms)
    if n_perms < 1:
        raise ValueError("n_perms must be >= 1")
    threshold = float(threshold)

    names, inverse, sizes, cell_index = _cluster_onehot(np.asarray(labels))
    if expression.shape[1] != inverse.shape[0]:
        raise ValueError("expression cells != labels length")

    n_cells = expression.shape[1]
    n_c = names.shape[0]
    onehot = np.zeros((n_cells, n_c), dtype=np.float64)
    onehot[cell_index, inverse] = 1.0
    real_means = expression @ onehot / sizes
    expressed = (expression > 0.0).astype(np.float64)
    real_frac = expressed @ onehot / sizes

    lig = _reduce_min(real_means, ligand_members)
    rec = _reduce_min(real_means, receptor_members)
    observed = _pair_scores(lig, rec)

    lig_f = _reduce_min(real_frac, ligand_members)
    rec_f = _reduce_min(real_frac, receptor_members)
    percent_ok = (lig_f[:, :, None] > threshold) & (rec_f[:, None, :] > threshold)
    percents = percent_ok.astype(np.int8)

    rng = np.random.RandomState(seed)
    greater = np.zeros(observed.shape, dtype=np.int32)
    for _ in range(n_perms):
        shuffled = inverse.copy()
        rng.shuffle(shuffled)
        perm_means = _means_from_codes(expression, shuffled, sizes, cell_index)
        perm_lig = _reduce_min(perm_means, ligand_members)
        perm_rec = _reduce_min(perm_means, receptor_members)
        perm_score = _pair_scores(perm_lig, perm_rec)
        greater += (perm_score > observed).astype(np.int32)

    pvalues = greater.astype(np.float64) / float(n_perms)
    pvalues[(observed == 0.0) | (percents == 0)] = 1.0
    return StatisticalResult(
        means=observed,
        pvalues=pvalues,
        percents=percents,
        cluster_names=names,
        n_perms=n_perms,
        threshold=threshold,
    )
