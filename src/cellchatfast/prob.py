"""Batched Hill communication scores matching CellChat 2.2.0.9001.

``computeCommunProb`` precomputes bootstrap cluster means, then for
every L–R pair and every bootstrap calls ``computeExpr_LR``, a Hill
function, and three outer products in R. For the common path (single
genes, no agonist/antagonist/population-size, spatial factor 1) that
is

    P = (L Rᵀ)^n / (Kh^n + (L Rᵀ)^n)
    p  = mean_b [ P_boot_b > P_obs ]

which is one broadcasted Hill on ``(n_lr, n_cluster, n_cluster)`` and
``(n_boot, n_lr, n_cluster, n_cluster)``.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def hill(product: np.ndarray, *, kh: float = 0.5, n: float = 1.0) -> np.ndarray:
    """Hill saturation used as ``P1`` in CellChat."""
    powered = np.power(product, n)
    return powered / (kh**n + powered)


def communication_prob(
    ligand: np.ndarray,
    receptor: np.ndarray,
    *,
    kh: float = 0.5,
    n: float = 1.0,
    spatial: np.ndarray | None = None,
) -> np.ndarray:
    """Observed ``Pnull`` for each L–R pair: shape ``(n_lr, n_c, n_c)``."""
    lig = np.asarray(ligand, dtype=np.float64)
    rec = np.asarray(receptor, dtype=np.float64)
    if lig.ndim == 1:
        lig = lig[None, :]
        rec = rec[None, :]
    product = lig[:, :, None] * rec[:, None, :]
    prob = hill(product, kh=kh, n=n)
    if spatial is not None:
        prob = prob * np.asarray(spatial, dtype=np.float64)
    return prob


def _outer_rows(vectors: np.ndarray) -> np.ndarray:
    """``crossprod(matrix(v, nrow=1))`` for each row: ``(n, c, c)``."""
    arr = np.asarray(vectors, dtype=np.float64)
    if arr.ndim == 1:
        arr = arr[None, :]
    return arr[:, :, None] * arr[:, None, :]


def compose_prob(
    ligand: np.ndarray,
    receptor: np.ndarray,
    *,
    kh: float = 0.5,
    n: float = 1.0,
    spatial: np.ndarray | None = None,
    agonist: np.ndarray | None = None,
    antagonist: np.ndarray | None = None,
    population: np.ndarray | None = None,
) -> np.ndarray:
    """``P1 * P2 * P3 * P4 * P.spatial`` for observed or one bootstrap."""
    p1 = communication_prob(ligand, receptor, kh=kh, n=n, spatial=None)
    p = p1
    if agonist is not None:
        p = p * _outer_rows(agonist)
    if antagonist is not None:
        p = p * _outer_rows(antagonist)
    if population is not None:
        pop = np.asarray(population, dtype=np.float64)
        if pop.ndim == 1:
            p = p * np.outer(pop, pop)
        else:
            p = p * (pop[:, :, None] * pop[:, None, :])
    if spatial is not None:
        p = p * np.asarray(spatial, dtype=np.float64)
    return p


def bootstrap_pvalues(
    ligand_obs: np.ndarray,
    receptor_obs: np.ndarray,
    ligand_boot: np.ndarray,
    receptor_boot: np.ndarray,
    *,
    kh: float = 0.5,
    n: float = 1.0,
    spatial: np.ndarray | None = None,
    agonist_obs: np.ndarray | None = None,
    antagonist_obs: np.ndarray | None = None,
    agonist_boot: np.ndarray | None = None,
    antagonist_boot: np.ndarray | None = None,
    population_obs: np.ndarray | None = None,
    population_boot: np.ndarray | None = None,
    boot_batch_size: int | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Vectorized CellChat p-values including P2/P3/P4/spatial.

    Boot tensors are ``(n_boot, n_lr, n_c)``. Returns ``(prob, pval)``.
    Bootstrap slices are reduced in batches so the full
    ``(n_boot, n_lr, n_c, n_c)`` probability cube is never materialized.
    """
    observed = compose_prob(
        ligand_obs,
        receptor_obs,
        kh=kh,
        n=n,
        spatial=spatial,
        agonist=agonist_obs,
        antagonist=antagonist_obs,
        population=population_obs,
    )
    boot_l = np.asarray(ligand_boot, dtype=np.float64)
    boot_r = np.asarray(receptor_boot, dtype=np.float64)
    if boot_l.shape != boot_r.shape or boot_l.ndim != 3:
        raise ValueError("bootstrap ligand/receptor must have equal (boot, LR, cluster) shapes")
    n_boot, n_lr, n_c = boot_l.shape
    if boot_batch_size is None:
        # An ~8 MiB working tile fits cache well and bounds peak memory.
        per_boot = max(1, n_lr * n_c * n_c)
        boot_batch_size = max(1, min(n_boot, 1_000_000 // per_boot))
    if int(boot_batch_size) < 1:
        raise ValueError("boot_batch_size must be >= 1")
    ago = None if agonist_boot is None else np.asarray(agonist_boot, dtype=np.float64)
    ant = None if antagonist_boot is None else np.asarray(antagonist_boot, dtype=np.float64)
    pop = None if population_boot is None else np.asarray(population_boot, dtype=np.float64)
    spatial_array = None if spatial is None else np.asarray(spatial, dtype=np.float64)
    n_reject = np.zeros(observed.shape, dtype=np.int64)
    for start in range(0, n_boot, int(boot_batch_size)):
        stop = min(start + int(boot_batch_size), n_boot)
        product = (
            boot_l[start:stop, ..., :, None]
            * boot_r[start:stop, ..., None, :]
        )
        boot_p = hill(product, kh=kh, n=n)
        if ago is not None:
            block = ago[start:stop]
            boot_p *= block[..., :, None] * block[..., None, :]
        if ant is not None:
            block = ant[start:stop]
            boot_p *= block[..., :, None] * block[..., None, :]
        if pop is not None:
            block = pop[start:stop]
            boot_p *= block[..., :, None] * block[..., None, :]
        if spatial_array is not None:
            boot_p *= spatial_array
        n_reject += np.sum(boot_p - observed > 0.0, axis=0)
    pval = n_reject / float(n_boot)
    pval = np.where(observed == 0.0, 1.0, pval)
    return observed, pval


def tri_mean(x: np.ndarray, axis: int = 0) -> np.ndarray:
    """CellChat ``triMean``: mean of quantiles 0.25, 0.5, 0.5, 0.75."""
    q = np.quantile(np.asarray(x, dtype=np.float64), [0.25, 0.5, 0.5, 0.75], axis=axis)
    return np.mean(q, axis=0)


def cluster_means(
    expression: np.ndarray,
    labels: np.ndarray,
    *,
    n_boot: int = 100,
    seed: int = 1,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Observed triMeans and bootstrap label-shuffled triMeans.

    ``expression`` is genes × cells. Returns
    ``(obs_g_by_c, boot_b_g_c, cluster_names)``.
    """
    data = np.asarray(expression, dtype=np.float64)
    groups = np.asarray(labels)
    names, inverse = np.unique(groups, return_inverse=True)
    n_c = names.size
    n_g, n_cells = data.shape
    obs = np.empty((n_g, n_c), dtype=np.float64)
    for c in range(n_c):
        obs[:, c] = tri_mean(data[:, inverse == c], axis=1)
    rng = np.random.default_rng(seed)
    boot = np.empty((int(n_boot), n_g, n_c), dtype=np.float64)
    for b in range(int(n_boot)):
        shuffled = rng.permutation(inverse)
        for c in range(n_c):
            boot[b, :, c] = tri_mean(data[:, shuffled == c], axis=1)
    return obs, boot, names


@dataclass(frozen=True)
class CommunProb:
    prob: np.ndarray
    pval: np.ndarray
    cluster_names: np.ndarray


def commun_prob_simple(
    expression: np.ndarray,
    labels: np.ndarray,
    ligand_genes: np.ndarray,
    receptor_genes: np.ndarray,
    gene_names: np.ndarray,
    *,
    n_boot: int = 100,
    seed: int = 1,
    kh: float = 0.5,
    n: float = 1.0,
) -> CommunProb:
    """Simple-path ``computeCommunProb`` (single genes, no spatial/cofactors)."""
    names = [str(g) for g in np.asarray(gene_names)]
    index = {g: i for i, g in enumerate(names)}
    lig_idx = np.array([index[str(g)] for g in ligand_genes], dtype=int)
    rec_idx = np.array([index[str(g)] for g in receptor_genes], dtype=int)
    obs, boot, clusters = cluster_means(expression, labels, n_boot=n_boot, seed=seed)
    prob, pval = bootstrap_pvalues(
        obs[lig_idx],
        obs[rec_idx],
        boot[:, lig_idx, :],
        boot[:, rec_idx, :],
        kh=kh,
        n=n,
    )
    return CommunProb(prob=prob, pval=pval, cluster_names=clusters)


def commun_prob(
    expression: np.ndarray,
    labels: np.ndarray,
    ligand_genes: np.ndarray,
    receptor_genes: np.ndarray,
    gene_names: np.ndarray,
    *,
    complex_subunits: dict[str, list[str]] | None = None,
    co_a: np.ndarray | None = None,
    co_i: np.ndarray | None = None,
    agonists: np.ndarray | None = None,
    antagonists: np.ndarray | None = None,
    cofactor_genes: dict[str, list[str]] | None = None,
    spatial: np.ndarray | None = None,
    n_boot: int = 100,
    seed: int = 1,
    kh: float = 0.5,
    n: float = 1.0,
) -> CommunProb:
    """Extended ``computeCommunProb`` path: complexes, cofactors, spatial."""
    from .expr import expr_coreceptor, expr_lr, expr_modulators

    names = np.asarray(gene_names)
    subunits = complex_subunits or {}
    cofactors = cofactor_genes or {}
    obs, boot, clusters = cluster_means(expression, labels, n_boot=n_boot, seed=seed)

    def _slice(data):
        lig = expr_lr(data, names, ligand_genes, subunits)
        rec = expr_lr(data, names, receptor_genes, subunits)
        if co_a is not None:
            rec = rec * expr_coreceptor(data, names, co_a, cofactors)
        if co_i is not None:
            rec = rec / expr_coreceptor(data, names, co_i, cofactors)
        ago = (
            expr_modulators(data, names, agonists, cofactors, kind="agonist", kh=kh, n=n)
            if agonists is not None
            else None
        )
        ant = (
            expr_modulators(data, names, antagonists, cofactors, kind="antagonist", kh=kh, n=n)
            if antagonists is not None
            else None
        )
        return lig, rec, ago, ant

    lig, rec, ago, ant = _slice(obs)
    lig_b, rec_b, ago_b, ant_b = [], [], [], []
    for b in range(boot.shape[0]):
        lb, rb, ab, nb = _slice(boot[b])
        lig_b.append(lb)
        rec_b.append(rb)
        if ab is not None:
            ago_b.append(ab)
        if nb is not None:
            ant_b.append(nb)
    prob, pval = bootstrap_pvalues(
        lig,
        rec,
        np.stack(lig_b),
        np.stack(rec_b),
        kh=kh,
        n=n,
        spatial=spatial,
        agonist_obs=ago,
        antagonist_obs=ant,
        agonist_boot=np.stack(ago_b) if ago_b else None,
        antagonist_boot=np.stack(ant_b) if ant_b else None,
    )
    return CommunProb(prob=prob, pval=pval, cluster_names=clusters)
