"""Use one explicitly configured GRN for comparison and virtual knockout.

This shares actual CPM/PCR/CP work between scTenifoldNet and scTenifoldKnk.
Their original defaults differ, so ``pcnet_q`` and ``td_n_decimal`` have no
defaults here. A caller must choose the common construction before it can
be reused. Neither package's independent defaults are changed.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from sctenifoldfast import (
    TenifoldResult,
    compare_tensor_networks,
    cpm_normalization,
    make_networks,
    sc_tenifold_net,
    tensor_decomposition_fast,
)
from sctenifoldknkfast import (
    KnkResult,
    knockout_tensor_network,
    sc_tenifold_knk_many,
)


@dataclass(frozen=True)
class NetworkWorkflowResult:
    comparison: TenifoldResult
    knockouts: list[KnkResult]


def _inputs(counts_x, counts_y, gene_names, gene_kos):
    x = np.asarray(counts_x)
    y = np.asarray(counts_y)
    names = np.asarray(gene_names)
    if x.ndim != 2 or y.ndim != 2 or x.shape[0] != y.shape[0]:
        raise ValueError("counts_x and counts_y must be genes × cells with shared rows")
    if names.shape != (x.shape[0],):
        raise ValueError("gene_names must match the shared count-matrix rows")
    name_set = {str(g) for g in names}
    if len(name_set) != len(names):
        # Net's name intersection otherwise selects the last repeated row,
        # whereas Knk preserves the supplied rows: these are not one GRN.
        raise ValueError("gene_names must be unique to share Net and Knk construction")
    kos = [str(gene) for gene in gene_kos]
    if not kos or any(gene not in name_set for gene in kos):
        raise ValueError("gene_kos must be non-empty and present in gene_names")
    return x, y, names, kos


def run_network_workflow(
    counts_x: np.ndarray,
    counts_y: np.ndarray,
    gene_names: np.ndarray,
    gene_kos: list[str],
    *,
    pcnet_q: float,
    td_n_decimal: int,
    nc_n_net: int = 10,
    nc_n_cells: int = 500,
    nc_n_comp: int = 3,
    nc_symmetric: bool = False,
    nc_scale_scores: bool = True,
    nc_prior_network=None,
    td_k: int = 3,
    td_max_iter: int = 1000,
    td_max_error: float = 1e-5,
    nc_lambda: float = 0.0,
    net_ma_n_dim: int = 30,
    knk_ma_n_dim: int = 2,
    pcnet_backend: str = "auto",
    manifold_backend: str = "auto",
    seed: int = 1,
    cell_indices_x: list[np.ndarray] | None = None,
    cell_indices_y: list[np.ndarray] | None = None,
    n_jobs: int | None = None,
    working_memory_mb: float = 4096.0,
) -> NetworkWorkflowResult:
    """Compare X/Y and knock out genes in X after constructing X just once.

    Inputs are already-filtered genes × cells on the same ordered, unique gene
    universe. CPM is computed separately for each cell group. ``pcnet_q``
    is the retained-edge quantile (Net calls this ``1 - nc_q``; Knk calls
    it ``nc_q``). Both analyses use the same CP rounding and seed.

    The directed X tensor is copied into Net's symmetric comparison and
    into Knk's direction/transpose branch. A fixed seed or fixed samples
    are necessary for comparison against separate executions. There is
    no sharing between X and Y, whose cell samples are different.
    """
    x, y, names, kos = _inputs(counts_x, counts_y, gene_names, gene_kos)
    # Match Net's public retained-edge-fraction conversion even for a q
    # whose binary floating-point complement does not round-trip exactly.
    effective_q = 1.0 - (1.0 - float(pcnet_q))

    def construct(counts, samples):
        normalized = cpm_normalization(counts)
        networks = make_networks(
            normalized, names, n_net=nc_n_net, n_cells=nc_n_cells,
            n_comp=nc_n_comp, scale_scores=nc_scale_scores,
            symmetric=nc_symmetric, q=effective_q,
            prior_network=nc_prior_network, backend=pcnet_backend,
            seed=seed, cell_indices=samples, n_jobs=n_jobs,
            as_sparse=True, working_memory_mb=working_memory_mb,
        )
        del normalized
        return tensor_decomposition_fast(
            networks, rank=td_k, max_iter=td_max_iter,
            tol=td_max_error, n_decimal=td_n_decimal, seed=seed,
        )

    raw_x = construct(x, cell_indices_x)
    raw_y = construct(y, cell_indices_y)
    comparison = compare_tensor_networks(
        raw_x, raw_y, gene_names=names, ma_n_dim=net_ma_n_dim,
        manifold_backend=manifold_backend,
    )
    del raw_y
    knockouts = knockout_tensor_network(
        raw_x, kos, gene_names=names, nc_lambda=nc_lambda,
        ma_n_dim=knk_ma_n_dim, manifold_backend=manifold_backend,
        n_jobs=n_jobs,
    )
    return NetworkWorkflowResult(comparison=comparison, knockouts=knockouts)


def run_network_separate(
    counts_x: np.ndarray,
    counts_y: np.ndarray,
    gene_names: np.ndarray,
    gene_kos: list[str],
    *,
    pcnet_q: float,
    td_n_decimal: int,
    nc_n_net: int = 10,
    nc_n_cells: int = 500,
    nc_n_comp: int = 3,
    nc_symmetric: bool = False,
    nc_scale_scores: bool = True,
    nc_prior_network=None,
    td_k: int = 3,
    td_max_iter: int = 1000,
    td_max_error: float = 1e-5,
    nc_lambda: float = 0.0,
    net_ma_n_dim: int = 30,
    knk_ma_n_dim: int = 2,
    pcnet_backend: str = "auto",
    manifold_backend: str = "auto",
    seed: int = 1,
    cell_indices_x: list[np.ndarray] | None = None,
    cell_indices_y: list[np.ndarray] | None = None,
    n_jobs: int | None = None,
    working_memory_mb: float = 4096.0,
) -> NetworkWorkflowResult:
    """Independent Net + existing batched Knk, with identical common settings.

    The baseline already shares WT construction across all knockouts via
    ``sc_tenifold_knk_many``. Its only redundant construction is X being
    rebuilt once for Net and once for Knk. This is not a baseline that
    artificially rebuilds X for every knockout.
    """
    x, y, names, kos = _inputs(counts_x, counts_y, gene_names, gene_kos)
    common = dict(
        gene_names=names, nc_n_net=nc_n_net, nc_n_cells=nc_n_cells,
        nc_n_comp=nc_n_comp, nc_symmetric=nc_symmetric,
        nc_scale_scores=nc_scale_scores, nc_prior_network=nc_prior_network,
        td_k=td_k, td_n_decimal=td_n_decimal, td_max_iter=td_max_iter,
        td_max_error=td_max_error, pcnet_backend=pcnet_backend,
        manifold_backend=manifold_backend, seed=seed, n_jobs=n_jobs,
    )
    comparison = sc_tenifold_net(
        x, y, **common, nc_q=1.0 - float(pcnet_q), td_seed=seed,
        ma_n_dim=net_ma_n_dim, cell_indices_x=cell_indices_x,
        cell_indices_y=cell_indices_y, working_memory_mb=working_memory_mb,
    )
    knockouts = sc_tenifold_knk_many(
        x, kos, **common, nc_q=1.0 - (1.0 - float(pcnet_q)),
        nc_lambda=nc_lambda, ma_n_dim=knk_ma_n_dim,
        cell_indices=cell_indices_x,
    )
    return NetworkWorkflowResult(comparison=comparison, knockouts=knockouts)
