"""scTenifoldNet 1.4 pipeline using Fast kernels.

Official wrapper steps (qc optional, then CPM, ``makeNetworks``,
``tensorDecomposition``, symmetrize, ``manifoldAlignment``,
``dRegulation``). ``nc_q`` is the scTenifoldNet argument: the pcNet
quantile is ``1 - nc_q`` (default 0.05 → keep the top 5% of edges).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .dregulation import DRegulationResult, d_regulation
from .cpals import tensor_decomposition_fast
from .manifold import manifold_alignment
from .networks import cpm_normalization, make_networks
from .utils import _symmetrize_owned, _take_rows


@dataclass(frozen=True)
class TenifoldResult:
    tensor_x: np.ndarray
    tensor_y: np.ndarray
    manifold: np.ndarray
    regulation: DRegulationResult
    gene_names: np.ndarray
    manifold_info: dict
    networks_x: list | None
    networks_y: list | None


def compare_tensor_networks(
    tensor_x: np.ndarray,
    tensor_y: np.ndarray,
    *,
    gene_names: np.ndarray | None = None,
    ma_n_dim: int = 30,
    manifold_backend: str = "auto",
) -> TenifoldResult:
    """Continue scTenifoldNet from two CP-denoised, directed networks.

    Inputs must describe the same genes in the same order. They are copied
    before Net's symmetrization so another consumer (for example Knk) can
    still use their original directions. This does not infer or change any
    upstream normalization, PCR, sampling, or CP settings.
    """
    x = np.array(tensor_x, dtype=np.float64, copy=True)
    y = np.array(tensor_y, dtype=np.float64, copy=True)
    if x.ndim != 2 or x.shape[0] != x.shape[1] or y.shape != x.shape:
        raise ValueError("tensor networks must be square and have equal shapes")
    names = (
        np.array([f"g{i}" for i in range(x.shape[0])], dtype=object)
        if gene_names is None else np.asarray(gene_names)
    )
    if names.shape != (x.shape[0],):
        raise ValueError("gene_names length must match the tensor networks")
    return _compare_owned_tensors(
        x, y, names, ma_n_dim=ma_n_dim, manifold_backend=manifold_backend,
    )


def _compare_owned_tensors(
    tensor_x, tensor_y, names, *, ma_n_dim, manifold_backend,
    networks_x=None, networks_y=None,
) -> TenifoldResult:
    _symmetrize_owned(tensor_x)
    _symmetrize_owned(tensor_y)
    coords, info = manifold_alignment(
        tensor_x, tensor_y, d=int(ma_n_dim), x_genes=names, y_genes=names,
        backend=manifold_backend,
    )
    regulation = d_regulation(coords, row_names=info["row_names"])
    return TenifoldResult(
        tensor_x=tensor_x, tensor_y=tensor_y, manifold=coords,
        regulation=regulation, gene_names=names, manifold_info=info,
        networks_x=networks_x, networks_y=networks_y,
    )


def sc_tenifold_net(
    x: np.ndarray,
    y: np.ndarray,
    *,
    gene_names: np.ndarray | None = None,
    y_gene_names: np.ndarray | None = None,
    qc: bool = False,
    nc_n_net: int = 10,
    nc_n_cells: int = 500,
    nc_n_comp: int = 3,
    nc_symmetric: bool = False,
    nc_scale_scores: bool = True,
    nc_q: float = 0.05,
    nc_prior_network=None,
    td_k: int = 3,
    td_n_decimal: int = 1,
    td_max_iter: int = 1000,
    td_max_error: float = 1e-5,
    td_init_x: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None,
    td_init_y: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None,
    td_seed: int | None = 1,
    ma_n_dim: int = 30,
    pcnet_backend: str = "auto",
    manifold_backend: str = "auto",
    seed: int | None = 1,
    cell_indices_x: list[np.ndarray] | None = None,
    cell_indices_y: list[np.ndarray] | None = None,
    keep_networks: bool = False,
    n_jobs: int | None = None,
    working_memory_mb: float = 4096.0,
) -> TenifoldResult:
    """Compare two conditions. Returns tensor GRNs, alignment, and dRegulation.

    Both count matrices are genes × cells. Shared genes follow ``X`` order
    then the same names in ``Y``, matching 1.4 ``intersect``.

    With ``keep_networks=False``, intermediate networks stay sparse and each
    condition is released immediately after CP decomposition. Setting it to
    True retains the original dense-network lists in the returned result.
    ``working_memory_mb`` caps estimated concurrent pcNet temporary memory,
    not total process memory or the size of a single network.
    """
    x_arr = np.asarray(x, dtype=np.float64)
    y_arr = np.asarray(y, dtype=np.float64)
    if gene_names is None:
        x_names = np.array([f"g{i}" for i in range(x_arr.shape[0])], dtype=object)
    else:
        x_names = np.asarray(gene_names)
    if y_gene_names is None:
        y_names = x_names if y_arr.shape[0] == x_arr.shape[0] else np.array(
            [f"g{i}" for i in range(y_arr.shape[0])], dtype=object
        )
    else:
        y_names = np.asarray(y_gene_names)
    if qc:
        raise ValueError("qc=True is not implemented here; filter both matrices first")

    x_cpm = cpm_normalization(x_arr)
    y_cpm = cpm_normalization(y_arr)
    x_lookup = {str(name): i for i, name in enumerate(x_names)}
    y_name_set = {str(g) for g in y_names}
    shared = [str(name) for name in x_names if str(name) in y_name_set]
    if not shared:
        raise ValueError("X and Y have no shared gene names")
    y_lookup = {str(name): i for i, name in enumerate(y_names)}
    x_idx = np.array([x_lookup[g] for g in shared], dtype=int)
    y_idx = np.array([y_lookup[g] for g in shared], dtype=int)
    x_sub = _take_rows(x_cpm, x_idx)
    y_sub = _take_rows(y_cpm, y_idx)
    del x_cpm, y_cpm
    names = np.asarray(shared, dtype=object)
    q_pcnet = 1.0 - float(nc_q)

    nets_x = make_networks(
        x_sub,
        names,
        n_net=int(nc_n_net),
        n_cells=int(nc_n_cells),
        n_comp=int(nc_n_comp),
        scale_scores=nc_scale_scores,
        symmetric=nc_symmetric,
        q=q_pcnet,
        prior_network=nc_prior_network,
        backend=pcnet_backend,
        seed=seed,
        cell_indices=cell_indices_x,
        n_jobs=n_jobs,
        as_sparse=not keep_networks,
        working_memory_mb=working_memory_mb,
    )
    tensor_x = tensor_decomposition_fast(
        nets_x,
        rank=int(td_k),
        max_iter=int(td_max_iter),
        tol=float(td_max_error),
        n_decimal=int(td_n_decimal),
        init=td_init_x,
        seed=td_seed,
    )
    if not keep_networks:
        nets_x = None
    del x_sub
    nets_y = make_networks(
        y_sub,
        names,
        n_net=int(nc_n_net),
        n_cells=int(nc_n_cells),
        n_comp=int(nc_n_comp),
        scale_scores=nc_scale_scores,
        symmetric=nc_symmetric,
        q=q_pcnet,
        prior_network=nc_prior_network,
        backend=pcnet_backend,
        seed=seed,
        cell_indices=cell_indices_y,
        n_jobs=n_jobs,
        as_sparse=not keep_networks,
        working_memory_mb=working_memory_mb,
    )
    tensor_y = tensor_decomposition_fast(
        nets_y,
        rank=int(td_k),
        max_iter=int(td_max_iter),
        tol=float(td_max_error),
        n_decimal=int(td_n_decimal),
        init=td_init_y,
        seed=td_seed,
    )
    if not keep_networks:
        nets_y = None
    del y_sub
    return _compare_owned_tensors(
        tensor_x, tensor_y, names, ma_n_dim=ma_n_dim,
        manifold_backend=manifold_backend,
        networks_x=nets_x if keep_networks else None,
        networks_y=nets_y if keep_networks else None,
    )
