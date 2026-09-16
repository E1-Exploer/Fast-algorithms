"""Subsampled pcNet construction matching scTenifoldNet 1.4 ``makeNetworks``.

Official ``makeNetworks`` is a sequential ``lapply`` over ``nNet``. Each
draw is independent once the cell indices are known, so Fast pre-draws
every subsample (same RNG order as a serial loop) and can run the pcNet
kernels concurrently. The default keeps nets sequential and spends host
cores inside secular PCR (``os.cpu_count()`` gene chunks) so BLAS ``eigh``
is not oversubscribed.
"""

from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext

import numpy as np
from scipy import sparse

from .pcnet import pcnet

try:
    from threadpoolctl import threadpool_limits
except ImportError:  # pragma: no cover
    threadpool_limits = None


def cpm_normalization(counts: np.ndarray) -> np.ndarray:
    """Match ``scTenifoldNet::cpmNormalization``: column-sum CPM × 1e6."""
    array = np.asarray(counts, dtype=np.float64)
    if array.ndim != 2:
        raise ValueError("counts must be genes × cells")
    lib = array.sum(axis=0)
    if np.any(lib <= 0):
        raise ValueError("at least one cell has a non-positive library size")
    return array / lib * 1e6


def make_networks_threadpool_workers(n_net: int) -> int:
    """Net-axis ``ThreadPoolExecutor`` size ``make_networks`` will use.

    Host logical cores (``os.cpu_count()``), capped at ``n_net``. Each
    replicate's secular PCR stays serial so we do not nest pools. Never a
    hardcoded 8. ``SCTENIFOLD_NET_JOBS`` overrides the host count.
    """
    n = int(n_net)
    if n <= 0:
        return 0
    raw = os.environ.get("SCTENIFOLD_NET_JOBS")
    if raw is not None and raw != "":
        try:
            host = int(raw)
        except (TypeError, ValueError):
            host = os.cpu_count() or 1
    else:
        host = os.cpu_count() or 1
    return max(1, min(int(host), n))


def _embed_network(net: np.ndarray, keep: np.ndarray, n_genes: int) -> np.ndarray:
    n_keep = int(np.sum(keep))
    if n_keep == n_genes:
        return np.asarray(net, dtype=np.float64)
    out = np.zeros((n_genes, n_genes), dtype=np.float64)
    kept = np.flatnonzero(keep)
    out[np.ix_(kept, kept)] = net
    return out


def make_networks(
    counts: np.ndarray,
    gene_names: np.ndarray | None = None,
    *,
    n_net: int = 10,
    n_cells: int = 500,
    n_comp: int = 3,
    scale_scores: bool = True,
    symmetric: bool = False,
    q: float = 0.95,
    prior_network=None,
    backend: str = "auto",
    seed: int | None = 1,
    cell_indices: list[np.ndarray] | None = None,
    n_jobs: int | None = None,
    pcnet_n_jobs: int | None = None,
    as_sparse: bool = False,
) -> list:
    """``makeNetworks`` with Fast pcNet.

    ``cell_indices`` replays a fixed list of 0-based column draws (R
    ``sample(..., replace=TRUE)`` minus one). When omitted, NumPy
    ``default_rng(seed)`` draws ``n_net`` replacements up front so a
    threaded net loop cannot change the sample sequence.
    """
    array = np.asarray(counts, dtype=np.float64)
    if gene_names is None:
        names = np.array([f"g{i}" for i in range(array.shape[0])], dtype=object)
    else:
        names = np.asarray(gene_names)
    n_genes, n_col = array.shape
    if names.shape[0] != n_genes:
        raise ValueError("gene_names length must match the count matrix")
    if int(n_comp) < 2 or int(n_comp) >= n_genes:
        raise ValueError("n_comp should be >= 2 and < total number of genes")
    n_net_i = int(n_net)
    if cell_indices is not None and len(cell_indices) != n_net_i:
        raise ValueError("cell_indices must have n_net entries")
    if cell_indices is None:
        rng = np.random.default_rng(seed)
        draws = [
            rng.choice(n_col, size=int(n_cells), replace=True) for _ in range(n_net_i)
        ]
    else:
        draws = [np.asarray(idx, dtype=int) for idx in cell_indices]

    workers = (
        make_networks_threadpool_workers(n_net_i)
        if n_jobs is None
        else max(1, min(int(n_jobs), n_net_i))
    )
    # GPU pcNet is serial: torch LAPACK lazy-init races inside a ThreadPool
    # ("lazy wrapper should be called at most once").
    if str(backend).lower() == "gpu":
        workers = 1
    inner_jobs = pcnet_n_jobs
    if workers > 1 and inner_jobs is None:
        # Avoid n_net × os.cpu_count() nested pools.
        inner_jobs = 1
    allow_gpu = workers <= 1

    def _one(k: int) -> np.ndarray:
        subset = array[:, draws[k]]
        keep = subset.sum(axis=1) > 0
        if int(np.sum(keep)) <= int(n_comp):
            raise ValueError("too few expressed genes in a network subsample")
        net, _backend = pcnet(
            subset[keep],
            n_comp=int(n_comp),
            scale_scores=scale_scores,
            symmetric=symmetric,
            q=float(q),
            prior_network=prior_network,
            backend=backend,
            gene_names=names[keep],
            n_jobs=inner_jobs,
            allow_gpu=allow_gpu,
        )
        return _embed_network(net, keep, n_genes)

    if workers <= 1:
        networks = [_one(k) for k in range(n_net_i)]
    else:
        # Parent-thread LAPACK so workers do not race a lazy first call.
        np.linalg.eigh(np.eye(2, dtype=np.float64))
        # Pin BLAS on the parent *and* workers. Worker-only limits still
        # deadlock OpenBLAS when the interpreter already has a 16-thread pool.
        ctx = (
            threadpool_limits(limits=1)
            if threadpool_limits is not None
            else nullcontext()
        )
        with ctx:
            with ThreadPoolExecutor(max_workers=workers) as pool:
                networks = list(pool.map(_one, range(n_net_i)))
    if as_sparse:
        return [sparse.csr_matrix(net) for net in networks]
    return networks
