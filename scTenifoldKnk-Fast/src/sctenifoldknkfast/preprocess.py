"""QC, CPM, and subsampled pcNet construction for scTenifoldKnk 1.1.

``makeNetworks`` draws cells with replacement and calls ``pcNet``. This
module reuses ``sctenifoldfast.pcnet`` (secular / leave-one-out) and
does not reimplement PCR.

Version 0.2.0 keeps the quantile-sparse pcNet factors as CSR instead of
materializing a dense ``n_genes × n_genes`` buffer per subsample.

Version 0.2.1 pre-draws every subsample (same RNG order as a serial
loop) and runs independent pcNet replicates on ``os.cpu_count()``
workers. Never a hardcoded 8.
"""

from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext

import numpy as np
from scipy import sparse

from sctenifoldfast import pcnet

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
    normalized = array / lib
    normalized *= 1e6
    return normalized


def sc_qc(
    counts: np.ndarray,
    gene_names: np.ndarray,
    *,
    min_lib_size: float = 1000.0,
    remove_outlier_cells: bool = True,
    min_pct: float = 0.05,
    max_mt_ratio: float = 0.1,
) -> tuple[np.ndarray, np.ndarray]:
    """Subset genes/cells like ``scTenifoldNet::scQC`` (boxplot.stats IQR)."""
    array = np.asarray(counts, dtype=np.float64)
    names = np.asarray(gene_names)
    array = np.where(array < 0.0, 0.0, array)
    lib = array.sum(axis=0)
    keep_cells = lib > float(min_lib_size)
    array = array[:, keep_cells]
    if remove_outlier_cells and array.shape[1] > 0:
        lib = array.sum(axis=0)
        stats = _fivenum(lib)
        iqr = stats[3] - stats[1]
        lo, hi = stats[1] - 1.5 * iqr, stats[3] + 1.5 * iqr
        keep_cells = (lib >= lo) & (lib <= hi)
        array = array[:, keep_cells]
    mt = np.array([str(name).upper().startswith("MT-") for name in names])
    if mt.any() and array.shape[1] > 0:
        ratio = array[mt].sum(axis=0) / np.maximum(array.sum(axis=0), 1e-15)
        array = array[:, ratio < float(max_mt_ratio)]
    if array.shape[1] == 0:
        raise ValueError("no cells remain after quality control")
    detected = np.mean(array != 0.0, axis=1) > float(min_pct)
    array = array[detected]
    names = names[detected]
    if array.shape[0] == 0:
        raise ValueError("no genes remain after quality control")
    return array, names


def _fivenum(x: np.ndarray) -> np.ndarray:
    """R ``stats::fivenum`` on a finite 1-D array."""
    values = np.sort(np.asarray(x, dtype=np.float64).reshape(-1))
    n = values.size
    if n == 0:
        return np.full(5, np.nan)
    d = (n - 1) / 4.0
    idxs = [0.0, d, 2.0 * d, 3.0 * d, float(n - 1)]
    out = np.empty(5, dtype=np.float64)
    for i, pos in enumerate(idxs):
        lo = int(np.floor(pos))
        hi = int(np.ceil(pos))
        out[i] = 0.5 * (values[lo] + values[hi])
    return out


def _embed_network(
    net: np.ndarray,
    keep: np.ndarray,
    n_genes: int,
) -> sparse.csr_matrix:
    """Embed a kept-gene pcNet into the full gene universe as CSR."""
    n_keep = int(keep.sum())
    if n_keep == n_genes:
        return sparse.csr_matrix(net)
    kept = np.flatnonzero(keep)
    coo = sparse.coo_matrix(net)
    return sparse.csr_matrix(
        (coo.data, (kept[coo.row], kept[coo.col])),
        shape=(n_genes, n_genes),
    )


def make_networks_threadpool_workers(n_net: int) -> int:
    """Net-axis ``ThreadPoolExecutor`` size ``make_networks`` will use.

    Host logical cores (``os.cpu_count()``), capped at ``n_net``. Each
    replicate's secular PCR stays serial so we do not nest pools. Never a
    hardcoded 8. ``SCTENIFOLDKNK_NET_JOBS`` overrides the host count.
    """
    n = int(n_net)
    if n <= 0:
        return 0
    raw = os.environ.get("SCTENIFOLDKNK_NET_JOBS")
    if raw is not None and raw != "":
        try:
            host = int(raw)
        except (TypeError, ValueError):
            host = os.cpu_count() or 1
    else:
        host = os.cpu_count() or 1
    return max(1, min(int(host), n))


def make_networks(
    counts: np.ndarray,
    gene_names: np.ndarray,
    *,
    n_net: int = 10,
    n_cells: int = 500,
    n_comp: int = 3,
    scale_scores: bool = True,
    symmetric: bool = False,
    q: float = 0.9,
    prior_network=None,
    backend: str = "auto",
    seed: int | None = 1,
    cell_indices: list[np.ndarray] | None = None,
    as_dense: bool = False,
    n_jobs: int | None = None,
    pcnet_n_jobs: int | None = None,
) -> list:
    """``makeNetworks`` with Fast pcNet. ``cell_indices`` replays R samples.

    Returns a list of ``scipy.sparse.csr_matrix`` networks by default. Pass
    ``as_dense=True`` for the 0.1.0 dense ``ndarray`` layout.

    Draws are taken up front so a threaded net loop cannot change the
    sample sequence. Default workers = ``os.cpu_count()`` capped at
    ``n_net``.
    """
    array = np.asarray(counts, dtype=np.float64)
    names = np.asarray(gene_names)
    n_genes, n_col = array.shape
    if n_genes != names.shape[0]:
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
    if str(backend).lower() == "gpu":
        workers = 1
    inner_jobs = pcnet_n_jobs
    if workers > 1 and inner_jobs is None:
        inner_jobs = 1
    allow_gpu = workers <= 1

    def _one(k: int):
        subset = array[:, draws[k]]
        keep = subset.sum(axis=1) > 0
        n_keep = int(keep.sum())
        if n_keep <= int(n_comp):
            raise ValueError("too few expressed genes in a network subsample")
        # All expressed genes is the common case; boolean indexing would
        # duplicate the entire subsample in every concurrent worker.
        expressed = subset if n_keep == n_genes else subset[keep]
        net, _backend = pcnet(
            expressed,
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
        embedded = _embed_network(net, keep, n_genes)
        return embedded.toarray() if as_dense else embedded

    if workers <= 1:
        networks = [_one(k) for k in range(n_net_i)]
    else:
        np.linalg.eigh(np.eye(2, dtype=np.float64))
        ctx = (
            threadpool_limits(limits=1)
            if threadpool_limits is not None
            else nullcontext()
        )
        with ctx:
            with ThreadPoolExecutor(max_workers=workers) as pool:
                networks = list(pool.map(_one, range(n_net_i)))
    return networks
