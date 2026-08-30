"""scTenifoldKnk 1.1 pipeline using scTenifoldNet-Fast kernels."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from sctenifoldfast import d_regulation, tensor_decomposition_fast
from sctenifoldfast.dregulation import DRegulationResult

from .direction import apply_knockout, strict_direction
from .manifold_knk import manifold_alignment_knk
from .preprocess import cpm_normalization, make_networks, sc_qc


@dataclass(frozen=True)
class KnkResult:
    wild_type: np.ndarray
    knockout: np.ndarray
    manifold: np.ndarray
    regulation: DRegulationResult
    gene_names: np.ndarray
    manifold_info: dict
    networks: list | None


def _prepare_wild_type(
    networks: list,
    *,
    nc_lambda: float,
    td_k: int,
    td_n_decimal: int,
    td_max_iter: int,
    td_max_error: float,
    seed: int | None,
) -> np.ndarray:
    wild = tensor_decomposition_fast(
        networks,
        rank=int(td_k),
        max_iter=int(td_max_iter),
        tol=float(td_max_error),
        n_decimal=int(td_n_decimal),
        seed=seed,
    )
    if float(nc_lambda) != 0.0:
        wild = strict_direction(wild, nc_lambda)
    np.fill_diagonal(wild, 0.0)
    # One contiguous transpose copy becomes the shared WT matrix.
    return np.ascontiguousarray(wild.T)


def _knockout_and_score(
    wild: np.ndarray,
    gene_ko: str,
    names: np.ndarray,
    *,
    ma_n_dim: int,
    manifold_backend: str,
) -> tuple[np.ndarray, np.ndarray, dict, DRegulationResult]:
    knocked = apply_knockout(wild, str(gene_ko), names)
    coords, info = manifold_alignment_knk(
        wild,
        knocked,
        d=int(ma_n_dim),
        x_genes=names,
        y_genes=names,
        backend=manifold_backend,
    )
    regulation = d_regulation(coords, row_names=info["row_names"])
    return knocked, coords, info, regulation


def sc_tenifold_knk(
    counts: np.ndarray,
    gene_ko: str,
    *,
    gene_names: np.ndarray | None = None,
    qc: bool = False,
    qc_min_lib_size: float = 1000.0,
    qc_remove_outlier_cells: bool = True,
    qc_min_pct: float = 0.05,
    qc_max_mt_ratio: float = 0.1,
    nc_lambda: float = 0.0,
    nc_n_net: int = 10,
    nc_n_cells: int = 500,
    nc_n_comp: int = 3,
    nc_symmetric: bool = False,
    nc_scale_scores: bool = True,
    nc_q: float = 0.9,
    nc_prior_network=None,
    td_k: int = 3,
    td_n_decimal: int = 3,
    td_max_iter: int = 1000,
    td_max_error: float = 1e-5,
    ma_n_dim: int = 2,
    pcnet_backend: str = "auto",
    manifold_backend: str = "auto",
    seed: int | None = 1,
    cell_indices: list[np.ndarray] | None = None,
    networks: list | None = None,
    keep_networks: bool = False,
) -> KnkResult:
    """Virtual knockout after a Fast scTenifoldNet construction.

    Steps follow scTenifoldKnk 1.1: optional QC, CPM, ``makeNetworks``,
    CP denoising, ``strictDirection``, ``diag←0``, **transpose**, row
    knockout, manifold alignment, ``dRegulation``.

    PCR / CP are ``sctenifoldfast`` kernels. Manifold alignment uses the
    Knk cached structured matvec by default (``manifold_backend='auto'``).
    Pass ``networks=`` to skip resampling when comparing to R on a fixed
    tensor input.
    """
    array = np.asarray(counts, dtype=np.float64)
    if gene_names is None:
        names = np.array([f"g{i}" for i in range(array.shape[0])], dtype=object)
    else:
        names = np.asarray(gene_names)
    if str(gene_ko) not in {str(name) for name in names}:
        raise ValueError(f"{gene_ko} is not present in the count matrix used as input")
    if qc:
        array, names = sc_qc(
            array,
            names,
            min_lib_size=qc_min_lib_size,
            remove_outlier_cells=qc_remove_outlier_cells,
            min_pct=qc_min_pct,
            max_mt_ratio=qc_max_mt_ratio,
        )
        if str(gene_ko) not in {str(name) for name in names}:
            raise ValueError(
                f"{gene_ko} is not present in the count matrix after quality control"
            )
    normalized = cpm_normalization(array)
    if networks is None:
        networks = make_networks(
            normalized,
            names,
            n_net=int(nc_n_net),
            n_cells=int(nc_n_cells),
            n_comp=int(nc_n_comp),
            scale_scores=nc_scale_scores,
            symmetric=nc_symmetric,
            q=float(nc_q),
            prior_network=nc_prior_network,
            backend=pcnet_backend,
            seed=seed,
            cell_indices=cell_indices,
        )
    wild = _prepare_wild_type(
        networks,
        nc_lambda=nc_lambda,
        td_k=td_k,
        td_n_decimal=td_n_decimal,
        td_max_iter=td_max_iter,
        td_max_error=td_max_error,
        seed=seed,
    )
    knocked, coords, info, regulation = _knockout_and_score(
        wild,
        str(gene_ko),
        names,
        ma_n_dim=ma_n_dim,
        manifold_backend=manifold_backend,
    )
    return KnkResult(
        wild_type=wild,
        knockout=knocked,
        manifold=coords,
        regulation=regulation,
        gene_names=names,
        manifold_info=info,
        networks=networks if keep_networks else None,
    )


def sc_tenifold_knk_many(
    counts: np.ndarray,
    gene_kos: list[str] | tuple[str, ...] | np.ndarray,
    *,
    gene_names: np.ndarray | None = None,
    qc: bool = False,
    qc_min_lib_size: float = 1000.0,
    qc_remove_outlier_cells: bool = True,
    qc_min_pct: float = 0.05,
    qc_max_mt_ratio: float = 0.1,
    nc_lambda: float = 0.0,
    nc_n_net: int = 10,
    nc_n_cells: int = 500,
    nc_n_comp: int = 3,
    nc_symmetric: bool = False,
    nc_scale_scores: bool = True,
    nc_q: float = 0.9,
    nc_prior_network=None,
    td_k: int = 3,
    td_n_decimal: int = 3,
    td_max_iter: int = 1000,
    td_max_error: float = 1e-5,
    ma_n_dim: int = 2,
    pcnet_backend: str = "auto",
    manifold_backend: str = "auto",
    seed: int | None = 1,
    cell_indices: list[np.ndarray] | None = None,
    networks: list | None = None,
    keep_networks: bool = False,
) -> list[KnkResult]:
    """Run many virtual knockouts while rebuilding the WT tensor only once.

    Each result matches ``sc_tenifold_knk`` for the same gene when the same
    seed / ``networks`` / ``cell_indices`` are supplied. The expensive
    CPM → ``makeNetworks`` → CP path is shared across the gene list.
    """
    kos = [str(gene) for gene in np.asarray(gene_kos).tolist()]
    if not kos:
        raise ValueError("gene_kos must be non-empty")
    array = np.asarray(counts, dtype=np.float64)
    if gene_names is None:
        names = np.array([f"g{i}" for i in range(array.shape[0])], dtype=object)
    else:
        names = np.asarray(gene_names)
    name_set = {str(name) for name in names}
    for gene in kos:
        if gene not in name_set:
            raise ValueError(f"{gene} is not present in the count matrix used as input")
    if qc:
        array, names = sc_qc(
            array,
            names,
            min_lib_size=qc_min_lib_size,
            remove_outlier_cells=qc_remove_outlier_cells,
            min_pct=qc_min_pct,
            max_mt_ratio=qc_max_mt_ratio,
        )
        name_set = {str(name) for name in names}
        for gene in kos:
            if gene not in name_set:
                raise ValueError(
                    f"{gene} is not present in the count matrix after quality control"
                )
    normalized = cpm_normalization(array)
    if networks is None:
        networks = make_networks(
            normalized,
            names,
            n_net=int(nc_n_net),
            n_cells=int(nc_n_cells),
            n_comp=int(nc_n_comp),
            scale_scores=nc_scale_scores,
            symmetric=nc_symmetric,
            q=float(nc_q),
            prior_network=nc_prior_network,
            backend=pcnet_backend,
            seed=seed,
            cell_indices=cell_indices,
        )
    wild = _prepare_wild_type(
        networks,
        nc_lambda=nc_lambda,
        td_k=td_k,
        td_n_decimal=td_n_decimal,
        td_max_iter=td_max_iter,
        td_max_error=td_max_error,
        seed=seed,
    )
    results: list[KnkResult] = []
    shared_networks = networks if keep_networks else None
    for gene in kos:
        knocked, coords, info, regulation = _knockout_and_score(
            wild,
            gene,
            names,
            ma_n_dim=ma_n_dim,
            manifold_backend=manifold_backend,
        )
        results.append(
            KnkResult(
                wild_type=wild,
                knockout=knocked,
                manifold=coords,
                regulation=regulation,
                gene_names=names,
                manifold_info=info,
                networks=shared_networks,
            )
        )
    return results
