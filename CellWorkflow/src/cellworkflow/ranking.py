"""One expression sort for AUCell, GSVA ssGSEA and VIPER aREA.

Expression is genes x cells, with an identical complete gene background for
all three methods. Their different rules for tied values are preserved. A
motif-ranking database used by cisTarget is a different input and is not
substituted with these expression ranks.
"""
from dataclasses import dataclass

import numpy as np
from scipy import sparse

try:
    from numba import njit
except ImportError:  # The same linear derivation also works without Numba.
    njit = None


@dataclass(frozen=True)
class SharedRanks:
    average: np.ndarray
    descending_positions: np.ndarray
    aucell: np.ndarray


def _derive_from_order(expression, order, permutation):
    """Linear scans after the one sort; no sorting of tied gene groups."""
    ngenes, ncells = expression.shape
    average = np.empty((ngenes, ncells), dtype=np.float64)
    positions = np.empty((ngenes, ncells), dtype=np.uint32)
    randomized = permutation.size > 0
    aucell = np.empty((ngenes, ncells), dtype=np.uint32) if randomized else positions
    group = np.empty(ngenes, dtype=np.int64)
    cursor = np.empty(ngenes, dtype=np.int64)
    for cell in range(ncells):
        start = 0
        while start < ngenes:
            stop = start + 1
            value = expression[order[start, cell], cell]
            while stop < ngenes and expression[order[stop, cell], cell] == value:
                stop += 1
            mean = ngenes - (start + stop - 1) / 2.0
            cursor[start] = start
            for position in range(start, stop):
                gene = order[position, cell]
                average[gene, cell] = mean
                positions[gene, cell] = position
                group[gene] = start
            start = stop
        if randomized:
            # Visit genes in exactly pandas/RandomState shuffle order.
            # A separate cursor for each tied expression group assigns the
            # next rank in that group, in O(genes) time and without sorting.
            for gene in permutation:
                start = group[gene]
                aucell[gene, cell] = cursor[start]
                cursor[start] += 1
    return average, positions, aucell


def _derive_from_order_numpy(expression, order, permutation):
    """Linear grouping in NumPy/SciPy when the optional Numba is absent.

    The COO -> CSR conversion groups entries by integer row using counting
    and insertion. Priority columns are already increasing in every row,
    so they need no comparison sort. This is the same cursor operation as
    the loop above, performed by SciPy's compiled sparse constructor.
    """
    ngenes, ncells = expression.shape
    average = np.empty((ngenes, ncells), dtype=np.float64)
    positions = np.empty((ngenes, ncells), dtype=np.uint32)
    randomized = permutation.size > 0
    aucell = np.empty_like(positions) if randomized else positions
    ordinal = np.arange(ngenes, dtype=np.uint32)
    group = np.empty(ngenes, dtype=np.int64)
    for cell in range(ncells):
        genes = order[:, cell]
        values = expression[genes, cell]
        starts = np.flatnonzero(np.r_[True, values[1:] != values[:-1]])
        stops = np.r_[starts[1:], ngenes]
        lengths = stops - starts
        average[genes, cell] = np.repeat(ngenes - (starts + stops - 1) / 2, lengths)
        positions[genes, cell] = ordinal
        if randomized:
            group[genes] = np.repeat(np.arange(len(starts)), lengths)
            grouped = sparse.csr_matrix(
                (permutation, (group[permutation], ordinal)),
                shape=(len(starts), ngenes))
            aucell[grouped.data, cell] = ordinal
    return average, positions, aucell


if njit is not None:
    _derive_from_order = njit(cache=True)(_derive_from_order)
else:
    _derive_from_order = _derive_from_order_numpy


def shared_expression_ranks(expression, *, seed=21, work=None):
    """Derive three rank conventions from one stable descending sort.

    AUCell gets 0-based ranks, with ties broken after RandomState(seed)'s
    gene permutation. ``seed=None`` uses the original gene order. aREA gets
    floating ascending average ranks; ssGSEA uses their integer truncation
    and the stable descending positions in original gene order.
    """
    expression = np.asarray(expression, dtype=np.float64)
    if (expression.ndim != 2 or min(expression.shape) < 1
            or not np.isfinite(expression).all()):
        raise ValueError("expression must be finite, nonempty genes x cells")
    ngenes, ncells = expression.shape
    permutation = (np.empty(0, dtype=np.int64) if seed is None else
                   np.random.RandomState(int(seed)).permutation(ngenes))
    order = np.argsort(-expression, axis=0, kind="stable")
    if work is not None:
        work["sort_calls"] = work.get("sort_calls", 0) + 1
        work["expression_vectors_sorted"] = (
            work.get("expression_vectors_sorted", 0) + ncells)
    return SharedRanks(*_derive_from_order(expression, order, permutation))


def _expression_block(expression, start, stop):
    part = expression[:, start:stop]
    return part.toarray() if sparse.issparse(part) else np.asarray(part, dtype=np.float64)


def _validate_bundle(expression, area_plan, sample_chunk):
    if (len(expression.shape) != 2 or expression.shape[0] != len(area_plan.genes)
            or expression.shape[1] < 1):
        raise ValueError("expression must be genes x cells in the AreaPlan gene order")
    if not isinstance(sample_chunk, (int, np.integer)) or sample_chunk < 1:
        raise ValueError("sample_chunk must be a positive integer")


def _matrix_tail_shift(expression, sample_chunk):
    """R matrix aREA needs one global extreme-tie shift across all cells."""
    ngenes, ncells = expression.shape
    blocks = (_expression_block(expression, start, start + sample_chunk)
              for start in range(0, ncells, sample_chunk))
    return _matrix_tail_shift_from_blocks(ngenes, blocks)


def _matrix_tail_shift_from_blocks(ngenes, blocks):
    extreme_ties = ngenes
    for part in blocks:
        if not np.isfinite(part).all():
            raise ValueError("expression must be finite")
        low = (part == part.min(axis=0)).sum(axis=0).min()
        high = (part == part.max(axis=0)).sum(axis=0).min()
        extreme_ties = min(extreme_ties, int(low), int(high))
    max_tail = 2 * abs((extreme_ties + 1) / (2 * (ngenes + 1)) - .5)
    return (1 - max_tail) / 2


def run_rank_bundle(expression, gene_sets, area_plan, *, aucell_seed=21,
                    auc_threshold=.05, aucell_weights=None,
                    n_signature_genes=None, min_overlap=.8, alpha=.25,
                    normalize=True, area_method="auto", sample_chunk=64,
                    aucell_backend="auto", n_jobs=1):
    """Stream AUCell + ssGSEA + aREA from shared expression rank blocks.

    Returns ``auc`` (cells x sets), ``ssgsea`` (sets x cells), ``viper_es``
    and ``viper_nes`` (regulons x cells), plus measured sort-work counters.
    Counts are complete gene vectors sorted, so cell blocking cannot make
    the apparent amount of sorting smaller. Rank blocks are discarded
    after all consumers have used them.
    """
    from aucellfast import AUCellPlan
    from gsvafast import SSGSEAPlan

    _validate_bundle(expression, area_plan, sample_chunk)
    if sparse.issparse(expression):
        expression = expression.tocsc(copy=False)
    ncells = expression.shape[1]
    auc_plan = AUCellPlan(gene_sets, expression.shape[0], aucell_weights,
                          auc_threshold=auc_threshold, n_signature_genes=n_signature_genes,
                          min_overlap=min_overlap)
    ssgsea_plan = SSGSEAPlan(gene_sets, expression.shape[0])
    method = area_method
    if method == "auto":
        method = "loop" if len(area_plan.targets) > 1000 else "matrix"
    if method not in ("matrix", "loop"):
        raise ValueError("area_method must be auto, matrix or loop")
    shift = (_matrix_tail_shift(expression, sample_chunk)
             if method == "matrix" and area_plan.unsigned.nnz else None)
    work = {"sort_calls": 0, "expression_vectors_sorted": 0}
    result = {
        "auc": np.empty((ncells, len(gene_sets))),
        "ssgsea": np.empty((len(gene_sets), ncells)),
        "viper_es": np.empty((len(area_plan.names), ncells)),
        "viper_nes": np.empty((len(area_plan.names), ncells)),
        "work": work,
        "area_method": method,
    }
    for start in range(0, ncells, sample_chunk):
        stop = min(start + sample_chunk, ncells)
        part = _expression_block(expression, start, stop)
        shared = shared_expression_ranks(part, seed=aucell_seed, work=work)
        result["auc"][start:stop] = auc_plan.score(
            shared.aucell.T, backend=aucell_backend, n_jobs=n_jobs)
        result["ssgsea"][:, start:stop] = ssgsea_plan.score(
            shared.average, shared.descending_positions,
            alpha=alpha, normalize=False)
        area = area_plan.score_from_ranks(
            shared.average, block_size=sample_chunk, method=method,
            matrix_tail_shift=shift)
        result["viper_es"][:, start:stop] = area.es
        result["viper_nes"][:, start:stop] = area.nes
        del shared, part, area
    if normalize:
        span = float(np.ptp(result["ssgsea"]))
        if span == 0 or not np.isfinite(span):
            raise ValueError("cannot normalize ssGSEA scores")
        result["ssgsea"] /= span
    return result


def run_rank_separate(expression, gene_sets, area_plan, *, aucell_seed=21,
                      auc_threshold=.05, aucell_weights=None,
                      n_signature_genes=None, min_overlap=.8, alpha=.25,
                      normalize=True, area_method="auto", sample_chunk=64,
                      aucell_backend="auto", n_jobs=1):
    """Same outputs/parameters using the current independent fast APIs.

    This baseline leaves each package's implementation unchanged. It does
    not claim measured work counters: the benchmark can instrument the
    independent rank entry points to count their actual sorted vectors.
    """
    from aucellfast import aucell
    from gsvafast import ssgsea

    _validate_bundle(expression, area_plan, sample_chunk)
    dense = expression.toarray() if sparse.issparse(expression) else expression
    ranks, auc = aucell(
        np.asarray(dense).T, gene_sets, aucell_weights, seed=aucell_seed,
        auc_threshold=auc_threshold, n_signature_genes=n_signature_genes,
        min_overlap=min_overlap, backend=aucell_backend, n_jobs=n_jobs,
        cell_chunk=sample_chunk)
    del ranks
    scores = ssgsea(dense, gene_sets, alpha=alpha, normalize=normalize,
                    sample_chunk=sample_chunk)
    area = area_plan.score(expression, block_size=sample_chunk, method=area_method)
    return {"auc": auc, "ssgsea": scores, "viper_es": area.es,
            "viper_nes": area.nes, "work": None, "area_method": area.method}
