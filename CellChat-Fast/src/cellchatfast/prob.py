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
# Quantile interpolation needs several arrays in addition to its four outputs.
_QUANTILE_WORK_ARRAYS = 32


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
    """Quantiles on an owned gather buffer; never called on user data."""
    q = np.quantile(arr, _TRI_PROBS, axis=axis, overwrite_input=True)
    return np.mean(q, axis=0)


def _cluster_trimeans(
    data: np.ndarray,
    labels: np.ndarray,
    n_c: int,
    *,
    out: np.ndarray | None = None,
    working_bytes: int = 128 * 1024 * 1024,
) -> np.ndarray:
    """Fused cluster triMeans without per-cluster boolean-mask copies.

    ``data`` is genes × cells. ``labels`` is ``(n_boot, n_cells)`` integer
    codes ``0 .. n_c-1``. Every row must share the same label multiset
    (true for observed labels and for global ``sample.int`` shuffles).

    Returns ``(n_boot, n_g, n_c)``. Gene blocks share one label sort.
    The gather is an owned copy, so quantiles may partition it in place.
    ``out`` lets independent workers write disjoint result slices.
    """
    lab = np.asarray(labels, dtype=np.intp)
    if lab.ndim != 2:
        raise ValueError("labels must be (n_boot, n_cells)")
    n_boot, n_cells = lab.shape
    n_g = data.shape[0]
    if out is None:
        out = np.empty((n_boot, n_g, int(n_c)), dtype=np.float64)
    if n_boot == 0 or n_g == 0:
        return out
    if n_cells == 0:
        out.fill(np.nan)
        return out
    counts = np.bincount(lab[0], minlength=int(n_c))
    order = np.argsort(lab, axis=1)
    min_n = int(counts.min()) if counts.size else 0
    max_n = int(counts.max()) if counts.size else 0
    # Include room for the gather and quantile outputs. The public budget
    # excludes the caller's input, returned arrays and permutation labels.
    bytes_per_gene = max(1, n_boot * (n_cells + _QUANTILE_WORK_ARRAYS * int(n_c)) * 8)
    gene_batch = max(1, min(n_g, (int(working_bytes) - order.nbytes) // bytes_per_gene))
    equal_size = min_n == max_n and max_n > 0 and int(counts.size) == int(n_c)
    for gene_start in range(0, n_g, gene_batch):
        gene_stop = min(gene_start + gene_batch, n_g)
        grouped = data[gene_start:gene_stop, order]
        if equal_size:
            block = grouped.reshape(gene_stop - gene_start, n_boot, int(n_c), max_n)
            out[:, gene_start:gene_stop] = np.moveaxis(_tri_mean_axis(block, axis=3), 1, 0)
        else:
            start = 0
            for c in range(int(n_c)):
                size = int(counts[c]) if c < counts.size else 0
                if size == 0:
                    out[:, gene_start:gene_stop, c] = np.nan
                    continue
                sl = grouped[:, :, start : start + size]
                out[:, gene_start:gene_stop, c] = np.moveaxis(_tri_mean_axis(sl, axis=2), 1, 0)
                start += size
        # Do not retain the previous buffer while allocating the next one.
        if equal_size:
            del block
        else:
            del sl
        del grouped
    return out


def _boot_batch_size(
    n_g: int, n_cells: int, n_boot: int, *,
    working_bytes: int = 128 * 1024 * 1024, n_c: int = 0,
) -> int:
    """Choose a bootstrap tile within this worker's workspace budget."""
    bytes_per_boot = max(1, (int(n_g) * (int(n_cells) + _QUANTILE_WORK_ARRAYS * int(n_c))
                             + int(n_cells)) * 8)
    return max(1, min(int(n_boot), int(working_bytes) // bytes_per_boot))


def _cluster_trimeans_chunked(
    data: np.ndarray,
    labels: np.ndarray,
    n_c: int,
    *,
    out: np.ndarray | None = None,
    working_bytes: int = 128 * 1024 * 1024,
) -> np.ndarray:
    n_boot = int(labels.shape[0])
    batch = _boot_batch_size(data.shape[0], data.shape[1], n_boot,
                             working_bytes=working_bytes, n_c=n_c)
    if out is None:
        out = np.empty((n_boot, data.shape[0], n_c), dtype=np.float64)
    for start in range(0, n_boot, batch):
        stop = min(start + batch, n_boot)
        _cluster_trimeans(data, labels[start:stop], n_c,
                          out=out[start:stop], working_bytes=working_bytes)
    return out


def cluster_means_threadpool_workers(n_boot: int) -> int:
    """Bootstrap-axis ``ThreadPoolExecutor`` size ``cluster_means`` will use.

    Host logical cores (``os.cpu_count()``), capped at ``n_boot``. Zero when
    there is no bootstrap work. This is the Fast max-core policy.
    """
    n_boot_i = int(n_boot)
    if n_boot_i <= 0:
        return 0
    raw = os.environ.get("CELLCHATFAST_BOOT_WORKERS") or os.environ.get("EPAB_FAST_N_JOBS")
    if raw is not None and raw != "":
        try:
            n_jobs = int(raw)
        except (TypeError, ValueError):
            n_jobs = os.cpu_count() or 1
    else:
        n_jobs = os.cpu_count() or 1
    n_jobs = max(1, int(n_jobs))
    return min(n_jobs, n_boot_i)


def cluster_means(
    expression: np.ndarray,
    labels: np.ndarray,
    *,
    n_boot: int = 100,
    seed: int = 1,
    working_memory_mb: float = 128.0,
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

    ``working_memory_mb`` is the shared gather/quantile workspace budget,
    divided among workers. It excludes inputs, returned arrays and labels;
    a single gene/label vector is the minimum working block.
    """
    data = np.ascontiguousarray(np.asarray(expression, dtype=np.float64))
    groups = np.asarray(labels)
    names, inverse = np.unique(groups, return_inverse=True)
    inverse = np.asarray(inverse, dtype=np.intp)
    n_c = int(names.size)
    n_g, n_cells = data.shape
    if not np.isfinite(working_memory_mb) or working_memory_mb <= 0:
        raise ValueError("working_memory_mb must be positive and finite")
    working_bytes = max(1, int(float(working_memory_mb) * 1024 * 1024))
    obs = _cluster_trimeans(data, inverse[None, :], n_c, working_bytes=working_bytes)[0]
    n_boot_i = int(n_boot)
    if n_boot_i < 0:
        raise ValueError("n_boot must be >= 0")
    rng = RGenerator(int(seed))
    boot_labels = np.empty((n_boot_i, n_cells), dtype=np.intp)
    for b in range(n_boot_i):
        boot_labels[b] = inverse[rng.sample_int(n_cells, n_cells)]
    if n_boot_i == 0:
        return obs, np.empty((0, n_g, n_c), dtype=np.float64), names
    # Avoid multiplying even the minimum one-gene/label workspace by an
    # unrestricted worker count on large-cell, small-gene inputs.
    min_worker_bytes = max(1, (3 * n_cells + _QUANTILE_WORK_ARRAYS * n_c) * 8)
    n_workers = min(cluster_means_threadpool_workers(n_boot_i),
                    max(1, working_bytes // min_worker_bytes))
    boot = np.empty((n_boot_i, n_g, n_c), dtype=np.float64)
    if n_workers <= 1:
        _cluster_trimeans_chunked(data, boot_labels, n_c, out=boot, working_bytes=working_bytes)
        return obs, boot, names

    bounds = np.linspace(0, n_boot_i, n_workers + 1, dtype=np.int64)
    spans = [
        (int(bounds[i]), int(bounds[i + 1]))
        for i in range(n_workers)
        if int(bounds[i + 1]) > int(bounds[i])
    ]

    def _boot_span(span: tuple[int, int]) -> None:
        start, stop = span
        _cluster_trimeans_chunked(data, boot_labels[start:stop], n_c,
                                  out=boot[start:stop], working_bytes=working_bytes // n_workers)

    with ThreadPoolExecutor(max_workers=len(spans)) as pool:
        # Consume all tasks to propagate worker errors; results live in boot.
        for _ in pool.map(_boot_span, spans):
            pass
    return obs, boot, names


@dataclass(frozen=True)
class CommunProb:
    prob: np.ndarray
    pval: np.ndarray
    cluster_names: np.ndarray


def _select_expression_rows(expression: np.ndarray, rows: np.ndarray) -> np.ndarray:
    """Select before float64 conversion; keep a fully used input as a view."""
    data = np.asarray(expression)
    if len(rows) == data.shape[0] and np.array_equal(rows, np.arange(data.shape[0])):
        return data
    return data[rows]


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
    working_memory_mb: float = 128.0,
) -> CommunProb:
    """Simple-path ``computeCommunProb`` (single genes, no spatial/cofactors)."""
    names = [str(g) for g in np.asarray(gene_names)]
    index = {g: i for i, g in enumerate(names)}
    lig_idx = np.array([index[str(g)] for g in ligand_genes], dtype=int)
    rec_idx = np.array([index[str(g)] for g in receptor_genes], dtype=int)
    rows = np.unique(np.concatenate((lig_idx, rec_idx)))
    lig_idx = np.searchsorted(rows, lig_idx)
    rec_idx = np.searchsorted(rows, rec_idx)
    data = _select_expression_rows(expression, rows)
    obs, boot, clusters = cluster_means(data, labels, n_boot=n_boot, seed=seed,
                                       working_memory_mb=working_memory_mb)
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
    working_memory_mb: float = 128.0,
) -> CommunProb:
    """Extended ``computeCommunProb`` path: complexes, cofactors, spatial."""
    from .expr import _ExpressionPlan

    plan = _ExpressionPlan(
        gene_names, ligand_genes, receptor_genes,
        complex_subunits=complex_subunits, co_a=co_a, co_i=co_i,
        agonists=agonists, antagonists=antagonists,
        cofactor_genes=cofactor_genes, kh=kh, n=n,
    )
    data = _select_expression_rows(expression, plan.gene_rows)
    obs, boot, clusters = cluster_means(data, labels, n_boot=n_boot, seed=seed,
                                       working_memory_mb=working_memory_mb)
    lig, rec, ago, ant = plan.evaluate(obs)
    if boot.shape[0] == 0:
        raise ValueError("n_boot must be >= 1")
    lig_b = np.empty((boot.shape[0], *lig.shape), dtype=np.float64)
    rec_b = np.empty((boot.shape[0], *rec.shape), dtype=np.float64)
    ago_b = np.empty((boot.shape[0], *ago.shape), dtype=np.float64) if ago is not None else None
    ant_b = np.empty((boot.shape[0], *ant.shape), dtype=np.float64) if ant is not None else None
    for b in range(boot.shape[0]):
        lb, rb, ab, nb = plan.evaluate(boot[b])
        lig_b[b] = lb
        rec_b[b] = rb
        if ago_b is not None:
            ago_b[b] = ab
        if ant_b is not None:
            ant_b[b] = nb
    del boot
    prob, pval = bootstrap_pvalues(
        lig,
        rec,
        lig_b,
        rec_b,
        kh=kh,
        n=n,
        spatial=spatial,
        agonist_obs=ago,
        antagonist_obs=ant,
        agonist_boot=ago_b,
        antagonist_boot=ant_b,
    )
    return CommunProb(prob=prob, pval=pval, cluster_names=clusters)
