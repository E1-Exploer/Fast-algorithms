"""QC, CPM, and subsampled pcNet construction for scTenifoldKnk 1.1.

``makeNetworks`` draws cells with replacement and calls ``pcNet``. This
module reuses ``sctenifoldfast.pcnet`` (secular / leave-one-out) and
does not reimplement PCR.

Version 0.2.0 keeps the quantile-sparse pcNet factors as CSR instead of
materializing a dense ``n_genes × n_genes`` buffer per subsample. The
nonzero values are identical to the 0.1.0 dense embedding.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse

from sctenifoldfast import pcnet


def cpm_normalization(counts: np.ndarray) -> np.ndarray:
    """Match ``scTenifoldNet::cpmNormalization``: column-sum CPM × 1e6."""
    array = np.asarray(counts, dtype=np.float64)
    if array.ndim != 2:
        raise ValueError("counts must be genes × cells")
    lib = array.sum(axis=0)
    if np.any(lib <= 0):
        raise ValueError("at least one cell has a non-positive library size")
    return array / lib * 1e6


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
) -> list:
    """``makeNetworks`` with Fast pcNet. ``cell_indices`` replays R samples.

    Returns a list of ``scipy.sparse.csr_matrix`` networks by default. Pass
    ``as_dense=True`` for the 0.1.0 dense ``ndarray`` layout.
    """
    array = np.asarray(counts, dtype=np.float64)
    names = np.asarray(gene_names)
    n_genes, n_col = array.shape
    if n_genes != names.shape[0]:
        raise ValueError("gene_names length must match the count matrix")
    if int(n_comp) < 2 or int(n_comp) >= n_genes:
        raise ValueError("n_comp should be >= 2 and < total number of genes")
    if cell_indices is not None and len(cell_indices) != int(n_net):
        raise ValueError("cell_indices must have n_net entries")
    rng = np.random.default_rng(seed)
    networks: list = []
    for k in range(int(n_net)):
        if cell_indices is None:
            drawn = rng.choice(n_col, size=int(n_cells), replace=True)
        else:
            drawn = np.asarray(cell_indices[k], dtype=int)
        subset = array[:, drawn]
        keep = subset.sum(axis=1) > 0
        if int(keep.sum()) <= int(n_comp):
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
        )
        embedded = _embed_network(net, keep, n_genes)
        networks.append(embedded.toarray() if as_dense else embedded)
    return networks
