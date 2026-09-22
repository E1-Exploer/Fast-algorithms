"""scTenifoldKnk 1.1 pipeline using scTenifoldNet-Fast kernels."""

from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from dataclasses import dataclass

import numpy as np

from sctenifoldfast import d_regulation, tensor_decomposition_fast
from sctenifoldfast.dregulation import DRegulationResult

from .direction import apply_knockout, strict_direction
from .manifold_knk import (
    _align_knockout,
    _prepare_knockout_reference,
    manifold_alignment_knk,
)
from .preprocess import cpm_normalization, make_networks, sc_qc

try:
    from threadpoolctl import threadpool_limits
except ImportError:  # pragma: no cover
    threadpool_limits = None


@dataclass(frozen=True)
class KnkResult:
    wild_type: np.ndarray | None
    knockout: np.ndarray | None
    manifold: np.ndarray | None
    regulation: DRegulationResult
    gene_names: np.ndarray
    manifold_info: dict
    networks: list | None


def knockout_tensor_network(
    tensor: np.ndarray,
    gene_kos: list[str] | tuple[str, ...] | np.ndarray,
    *,
    gene_names: np.ndarray | None = None,
    nc_lambda: float = 0.0,
    ma_n_dim: int = 2,
    manifold_backend: str = "auto",
    n_jobs: int | None = None,
    scores_only: bool = False,
) -> list[KnkResult]:
    """Continue many Knk experiments from one directed CP-denoised network.

    ``tensor`` is the untransposed, unsymmetrized CP output, before Knk's
    direction filter. This function copies it, applies ``strictDirection``,
    clears the diagonal, transposes, then shares the WT reference across
    knockouts. It never constructs a new GRN or changes the input tensor.
    Upstream preprocessing and CP parameters belong to the caller.
    With ``scores_only=True``, return regulation and alignment metadata but
    do not retain WT, KO or coordinates. The structured unique-gene path
    describes KO by its row index and never allocates a KO matrix.
    """
    raw = np.asarray(tensor, dtype=np.float64)
    if raw.ndim != 2 or raw.shape[0] != raw.shape[1]:
        raise ValueError("tensor must be square")
    names = (
        np.array([f"g{i}" for i in range(raw.shape[0])], dtype=object)
        if gene_names is None else np.asarray(gene_names)
    )
    if names.shape != (raw.shape[0],):
        raise ValueError("gene_names length must match the tensor")
    kos = [str(gene) for gene in np.asarray(gene_kos).tolist()]
    if not kos:
        raise ValueError("gene_kos must be non-empty")
    name_set = {str(name) for name in names}
    for gene in kos:
        if gene not in name_set:
            raise ValueError(f"{gene} is not present in the tensor")
    wild = strict_direction(raw, nc_lambda)
    np.fill_diagonal(wild, 0.0)
    wild = np.ascontiguousarray(wild.T)
    return _score_wild_type_many(
        wild, kos, names, ma_n_dim=ma_n_dim,
        manifold_backend=manifold_backend, n_jobs=n_jobs,
        scores_only=scores_only,
    )


def _prepare_wild_type(
    networks: list,
    *,
    nc_lambda: float,
    td_k: int,
    td_n_decimal: int,
    td_max_iter: int,
    td_max_error: float,
    seed: int | None,
    td_init: tuple | None = None,
) -> np.ndarray:
    wild = tensor_decomposition_fast(
        networks,
        rank=int(td_k),
        max_iter=int(td_max_iter),
        tol=float(td_max_error),
        n_decimal=int(td_n_decimal),
        init=td_init,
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
    manifold_reference=None,
    keep_knockout: bool = True,
) -> tuple[np.ndarray | None, np.ndarray, dict, DRegulationResult]:
    # The cached operator only reads WT plus the KO row. A matrix is
    # required for generic/dense fallbacks, or when requested for output.
    knocked = (apply_knockout(wild, str(gene_ko), names)
               if keep_knockout or manifold_reference is None else None)
    if manifold_reference is None:
        coords, info = manifold_alignment_knk(
            wild,
            knocked,
            d=int(ma_n_dim),
            x_genes=names,
            y_genes=names,
            backend=manifold_backend,
        )
    else:
        coords, info = _align_knockout(
            wild, knocked, gene_ko, manifold_reference, d=int(ma_n_dim)
        )
    regulation = d_regulation(coords, row_names=info["row_names"])
    return knocked if keep_knockout else None, coords, info, regulation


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
    n_jobs: int | None = None,
    td_init: tuple | None = None,
    scores_only: bool = False,
) -> KnkResult:
    """Virtual knockout after a Fast scTenifoldNet construction.

    Steps follow scTenifoldKnk 1.1: optional QC, CPM, ``makeNetworks``,
    CP denoising, ``strictDirection``, ``diag←0``, **transpose**, row
    knockout, manifold alignment, ``dRegulation``.

    PCR / CP are ``sctenifoldfast`` kernels. Manifold alignment uses the
    Knk cached structured matvec by default (``manifold_backend='auto'``).
    Pass ``networks=`` to skip CPM and resampling when comparing to R on a fixed
    tensor input. ``scores_only=True`` omits WT/KO matrices, coordinates
    and sampled networks from the result, retaining regulation and metadata.
    """
    array = np.asarray(counts)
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
    if networks is None:
        normalized = cpm_normalization(array)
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
            n_jobs=n_jobs,
        )
        del normalized
    del array
    wild = _prepare_wild_type(
        networks,
        nc_lambda=nc_lambda,
        td_k=td_k,
        td_n_decimal=td_n_decimal,
        td_max_iter=td_max_iter,
        td_max_error=td_max_error,
        seed=seed,
        td_init=td_init,
    )
    returned_networks = networks if keep_networks and not scores_only else None
    del networks
    manifold_reference = _prepare_knockout_reference(wild, names, manifold_backend)
    knocked, coords, info, regulation = _knockout_and_score(
        wild,
        str(gene_ko),
        names,
        ma_n_dim=ma_n_dim,
        manifold_backend=manifold_backend,
        manifold_reference=manifold_reference,
        keep_knockout=not scores_only,
    )
    return KnkResult(
        wild_type=None if scores_only else wild,
        knockout=knocked,
        manifold=None if scores_only else coords,
        regulation=regulation,
        gene_names=names,
        manifold_info=info,
        networks=returned_networks,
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
    n_jobs: int | None = None,
    td_init: tuple | None = None,
    scores_only: bool = False,
) -> list[KnkResult]:
    """Run many virtual knockouts while rebuilding the WT tensor only once.

    Each result matches ``sc_tenifold_knk`` for the same gene when the same
    seed / ``networks`` / ``cell_indices`` are supplied. The expensive
    CPM → ``makeNetworks`` → CP path is shared across the gene list, as are
    WT column sums and symmetry checks for the structured row-KO operator.
    Knockout scoring uses ``os.cpu_count()`` workers (never a hardcoded 8).
    ``scores_only=True`` omits network/coordinate outputs; the structured
    unique-gene path also avoids constructing any per-KO dense network.
    """
    kos = [str(gene) for gene in np.asarray(gene_kos).tolist()]
    if not kos:
        raise ValueError("gene_kos must be non-empty")
    array = np.asarray(counts)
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
    if networks is None:
        normalized = cpm_normalization(array)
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
            n_jobs=n_jobs,
        )
        del normalized
    del array
    wild = _prepare_wild_type(
        networks,
        nc_lambda=nc_lambda,
        td_k=td_k,
        td_n_decimal=td_n_decimal,
        td_max_iter=td_max_iter,
        td_max_error=td_max_error,
        seed=seed,
        td_init=td_init,
    )
    shared_networks = networks if keep_networks and not scores_only else None
    del networks
    return _score_wild_type_many(
        wild, kos, names, ma_n_dim=ma_n_dim,
        manifold_backend=manifold_backend, n_jobs=n_jobs,
        shared_networks=shared_networks,
        scores_only=scores_only,
    )


def _score_wild_type_many(
    wild, kos, names, *, ma_n_dim, manifold_backend, n_jobs,
    shared_networks=None,
    scores_only=False,
) -> list[KnkResult]:
    manifold_reference = _prepare_knockout_reference(wild, names, manifold_backend)
    n_ko = len(kos)
    ko_workers = (
        knockout_threadpool_workers(n_ko)
        if n_jobs is None
        else max(1, min(int(n_jobs), n_ko))
    )

    def _one_ko(gene: str) -> KnkResult:
        knocked, coords, info, regulation = _knockout_and_score(
            wild,
            gene,
            names,
            ma_n_dim=ma_n_dim,
            manifold_backend=manifold_backend,
            manifold_reference=manifold_reference,
            keep_knockout=not scores_only,
        )
        return KnkResult(
            wild_type=None if scores_only else wild,
            knockout=knocked,
            manifold=None if scores_only else coords,
            regulation=regulation,
            gene_names=names,
            manifold_info=info,
            networks=shared_networks,
        )

    if ko_workers <= 1 or n_ko <= 1:
        return [_one_ko(gene) for gene in kos]
    np.linalg.eigh(np.eye(2, dtype=np.float64))
    ctx = (
        threadpool_limits(limits=1)
        if threadpool_limits is not None
        else nullcontext()
    )
    with ctx:
        with ThreadPoolExecutor(max_workers=ko_workers) as pool:
            return list(pool.map(_one_ko, kos))


def knockout_threadpool_workers(n_ko: int) -> int:
    """Workers for independent virtual knockouts after a shared WT tensor.

    Host logical cores (``os.cpu_count()``), capped at ``n_ko``. Never a
    hardcoded 8. ``SCTENIFOLDKNK_KO_JOBS`` overrides the host count.
    """
    n = int(n_ko)
    if n <= 0:
        return 0
    raw = os.environ.get("SCTENIFOLDKNK_KO_JOBS")
    if raw is not None and raw != "":
        try:
            host = int(raw)
        except (TypeError, ValueError):
            host = os.cpu_count() or 1
    else:
        host = os.cpu_count() or 1
    return max(1, min(int(host), n))
