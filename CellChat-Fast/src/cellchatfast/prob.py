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

import os
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

import numpy as np

from .r_rng import RGenerator

# CellChat triMean: mean(quantile(x, c(0.25, 0.5, 0.5, 0.75))).
_TRI_PROBS = (0.25, 0.5, 0.5, 0.75)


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
    q = np.quantile(np.asarray(x, dtype=np.float64), _TRI_PROBS, axis=axis)
    return np.mean(q, axis=0)


def _tri_mean_axis(arr: np.ndarray, axis: int) -> np.ndarray:
    """Same estimator as ``tri_mean``, kept as a tight inner helper."""
    q = np.quantile(arr, _TRI_PROBS, axis=axis)
    return np.mean(q, axis=0)


def _cluster_trimeans(data: np.ndarray, labels: np.ndarray, n_c: int) -> np.ndarray:
    """Fused cluster triMeans without per-cluster boolean-mask copies.

    ``data`` is genes × cells. ``labels`` is ``(n_boot, n_cells)`` integer
    codes ``0 .. n_c-1``. Every row must share the same label multiset
    (true for observed labels and for global ``sample.int`` shuffles).

    Returns ``(n_boot, n_g, n_c)``. Cells are gathered once per batch by
    argsort, then one quantile runs over a contiguous ``(gene, boot,
    cluster, cell)`` block when sizes are equal, or over each cluster's
    slice when sizes differ.
    """
    lab = np.asarray(labels, dtype=np.intp)
    if lab.ndim != 2:
        raise ValueError("labels must be (n_boot, n_cells)")
    n_boot, n_cells = lab.shape
    n_g = data.shape[0]
    if n_boot == 0:
        return np.empty((0, n_g, n_c), dtype=np.float64)
    counts = np.bincount(lab[0], minlength=int(n_c))
    order = np.argsort(lab, axis=1)
    grouped = data[:, order]
    min_n = int(counts.min()) if counts.size else 0
    max_n = int(counts.max()) if counts.size else 0
    if min_n == max_n and max_n > 0 and int(counts.size) == int(n_c):
        block = grouped.reshape(n_g, n_boot, int(n_c), max_n)
        return np.moveaxis(_tri_mean_axis(block, axis=3), 1, 0)
    out = np.empty((n_boot, n_g, int(n_c)), dtype=np.float64)
    start = 0
    for c in range(int(n_c)):
        n = int(counts[c]) if c < counts.size else 0
        if n == 0:
            out[:, :, c] = np.nan
            continue
        sl = grouped[:, :, start : start + n]
        out[:, :, c] = np.moveaxis(_tri_mean_axis(sl, axis=2), 1, 0)
        start += n
    return out


def _boot_batch_size(n_g: int, n_cells: int, n_boot: int) -> int:
    """Keep the gather tile around 64 MiB so Large does not materialize 100 boots."""
    bytes_per_boot = max(1, int(n_g) * int(n_cells) * 8)
    return max(1, min(int(n_boot), (64 * 1024 * 1024) // bytes_per_boot))


def _cluster_trimeans_chunked(
    data: np.ndarray, labels: np.ndarray, n_c: int
) -> np.ndarray:
    n_boot = int(labels.shape[0])
    batch = _boot_batch_size(data.shape[0], data.shape[1], n_boot)
    if n_boot <= batch:
        return _cluster_trimeans(data, labels, n_c)
    parts = [
        _cluster_trimeans(data, labels[start : start + batch], n_c)
        for start in range(0, n_boot, batch)
    ]
    return np.concatenate(parts, axis=0)


def cluster_means_threadpool_workers(n_boot: int) -> int:
    """Bootstrap-axis ``ThreadPoolExecutor`` size ``cluster_means`` will use.

    Host logical cores (``os.cpu_count()``), capped at ``n_boot``. Zero when
    there is no bootstrap work. This is the Fast max-core policy.
    """
    n_boot_i = int(n_boot)
    if n_boot_i <= 0:
        return 0
    n_jobs = os.cpu_count() or 1
    n_jobs = max(1, int(n_jobs))
    return min(n_jobs, n_boot_i)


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

    Cell resampling matches CellChat 2.2 ``computeCommunProb``:

        set.seed(seed.use)
        permutation <- replicate(nboot, sample.int(nC, size = nC))
        groupboot <- group[permutation[, nE]]

    Global permutation of cell indices (``replace=FALSE``), not
    within-group resampling. ``seed`` is the same integer as
    ``seed.use`` (CellChat default 1L; this test pack uses 21).

    All ``sample.int`` draws stay serial (R 4.x MT sequence). Only the
    subsequent triMean work is vectorized and, when useful, threaded
    along the bootstrap axis with ``os.cpu_count()`` workers.
    """
    data = np.ascontiguousarray(np.asarray(expression, dtype=np.float64))
    groups = np.asarray(labels)
    names, inverse = np.unique(groups, return_inverse=True)
    inverse = np.asarray(inverse, dtype=np.intp)
    n_c = int(names.size)
    n_g, n_cells = data.shape
    obs = _cluster_trimeans(data, inverse[None, :], n_c)[0]
    n_boot_i = int(n_boot)
    if n_boot_i < 0:
        raise ValueError("n_boot must be >= 0")
    rng = RGenerator(int(seed))
    perms = np.empty((n_boot_i, n_cells), dtype=np.int64)
    for b in range(n_boot_i):
        perms[b] = rng.sample_int(n_cells, n_cells)
    if n_boot_i == 0:
        return obs, np.empty((0, n_g, n_c), dtype=np.float64), names
    n_workers = cluster_means_threadpool_workers(n_boot_i)
    if n_workers <= 1:
        boot = _cluster_trimeans_chunked(data, inverse[perms], n_c)
        return obs, boot, names

    bounds = np.linspace(0, n_boot_i, n_workers + 1, dtype=np.int64)
    spans = [
        (int(bounds[i]), int(bounds[i + 1]))
        for i in range(n_workers)
        if int(bounds[i + 1]) > int(bounds[i])
    ]

    def _boot_span(span: tuple[int, int]) -> np.ndarray:
        start, stop = span
        return _cluster_trimeans_chunked(data, inverse[perms[start:stop]], n_c)

    with ThreadPoolExecutor(max_workers=len(spans)) as pool:
        parts = list(pool.map(_boot_span, spans))
    boot = np.concatenate(parts, axis=0)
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
