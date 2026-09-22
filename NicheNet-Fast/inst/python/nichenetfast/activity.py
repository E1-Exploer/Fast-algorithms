"""Exact-equivalent ligand-activity scoring for NicheNet.

Replaces nichenetr's per-ligand ROCR / caTools / cor.test loop with
column-batched Wilcoxon AUROC, trapezoidal AUPR, and Pearson.

CPU uses NumPy/SciPy (average ranks). GPU uses PyTorch float64.
AUPR follows nichenetr: ROCR PR curve with NA -> (recall=0, precision=1),
then trapezoidal integration over recall.
"""

from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor

import numpy as np

try:
    from scipy.stats import rankdata as scipy_rankdata
except ImportError:  # pragma: no cover
    scipy_rankdata = None

# Parallelize only when a ligand chunk is large enough that one C-level
# argsort/rank call releases the GIL for long enough to matter.
_MIN_LIGANDS_RANK_PARALLEL = 8
_MIN_LIGANDS_AUPR_PARALLEL = 32


def _trapezoid(y, x=None, axis: int = -1):
    """NumPy 2 ``trapezoid`` with a NumPy 1 ``trapz`` fallback."""
    fn = getattr(np, "trapezoid", None) or getattr(np, "trapz")
    return fn(y, x, axis=axis)

_torch = None
_torch_checked = False


def _torch_mod():
    global _torch, _torch_checked
    if not _torch_checked:
        _torch_checked = True
        try:
            import torch

            _torch = torch
        except ImportError:
            _torch = None
    return _torch


def gpu_available() -> bool:
    torch = _torch_mod()
    return bool(torch is not None and torch.cuda.is_available())


def gpu_device_info() -> dict:
    torch = _torch_mod()
    if torch is None or not torch.cuda.is_available():
        return {"available": False}
    p = torch.cuda.get_device_properties(0)
    return {
        "available": True,
        "name": torch.cuda.get_device_name(0),
        "total_memory": float(p.total_memory),
        "index": 0,
        "torch": torch.__version__,
    }


def host_thread_count() -> int:
    """Logical host cores for Fast thread pools. Never a hardcoded 8."""
    raw = os.environ.get("NICHENETFAST_JOBS") or os.environ.get("EPAB_FAST_N_JOBS")
    if raw is not None and raw != "":
        try:
            return max(1, int(raw))
        except (TypeError, ValueError):
            pass
    return max(1, int(os.cpu_count() or 1))


def ligand_chunk_workers(n_ligands: int, *, kind: str = "aupr") -> int:
    """How many ligand chunks this process will actually launch."""
    n = max(0, int(n_ligands))
    if n <= 0:
        return 0
    workers = host_thread_count()
    minimum = (
        _MIN_LIGANDS_AUPR_PARALLEL if kind == "aupr" else _MIN_LIGANDS_RANK_PARALLEL
    )
    if n < minimum or workers <= 1:
        return 1
    return min(workers, n)


def _ligand_spans(n_ligands: int, n_workers: int) -> list[tuple[int, int]]:
    n_workers = min(max(1, int(n_workers)), max(1, int(n_ligands)))
    if n_ligands <= 0:
        return []
    bounds = np.linspace(0, n_ligands, n_workers + 1, dtype=np.int64)
    spans: list[tuple[int, int]] = []
    for i in range(n_workers):
        start, stop = int(bounds[i]), int(bounds[i + 1])
        if start < stop:
            spans.append((start, stop))
    return spans


def _rankdata_average(x: np.ndarray) -> np.ndarray:
    """Average ranks, 1 = lowest. x is (n_genes, n_ligands)."""
    n_ligands = int(x.shape[1])
    workers = ligand_chunk_workers(n_ligands, kind="rank")
    if workers <= 1:
        return _rankdata_average_serial(x)
    spans = _ligand_spans(n_ligands, workers)
    out = np.empty(x.shape, dtype=np.float64, order="F")

    def _work(span: tuple[int, int]) -> tuple[int, int, np.ndarray]:
        start, stop = span
        return start, stop, _rankdata_average_serial(x[:, start:stop])

    with ThreadPoolExecutor(max_workers=len(spans)) as pool:
        for start, stop, chunk in pool.map(_work, spans):
            out[:, start:stop] = chunk
    return out


def _rankdata_average_serial(x: np.ndarray) -> np.ndarray:
    """Average ranks, 1 = lowest. x is (n_genes, n_ligands)."""
    if scipy_rankdata is not None:
        return scipy_rankdata(x, axis=0, method="average").astype(np.float64, copy=False)
    return _rankdata_average_numpy(x)


def _rankdata_average_numpy(x: np.ndarray) -> np.ndarray:
    """SciPy-free average ranks (1 = lowest) via one stable argsort."""
    n, l = x.shape
    order = np.argsort(x, axis=0, kind="mergesort")
    sorted_x = np.take_along_axis(x, order, axis=0)
    neq = np.ones((n, l), dtype=bool)
    neq[1:] = sorted_x[1:] != sorted_x[:-1]
    run_id = np.cumsum(neq, axis=0)
    ordinal = np.arange(1, n + 1, dtype=np.float64)[:, None]
    max_run = int(run_id[-1].max()) if n and l else 0
    sums = np.zeros((max_run + 1, l), dtype=np.float64)
    counts = np.zeros((max_run + 1, l), dtype=np.float64)
    cols = np.broadcast_to(np.arange(l, dtype=np.intp), (n, l))
    np.add.at(sums, (run_id, cols), np.broadcast_to(ordinal, (n, l)))
    np.add.at(counts, (run_id, cols), 1.0)
    avg = sums / np.maximum(counts, 1.0)
    ranked_sorted = avg[run_id, np.arange(l)]
    ranks = np.empty((n, l), dtype=np.float64)
    np.put_along_axis(ranks, order, ranked_sorted, axis=0)
    return ranks


def _auroc_from_ranks(ranks: np.ndarray, y: np.ndarray) -> np.ndarray:
    y = np.asarray(y, dtype=bool)
    n_pos = float(y.sum())
    n_neg = float(y.size - n_pos)
    if n_pos == 0 or n_neg == 0:
        return np.full(ranks.shape[1], np.nan, dtype=np.float64)
    sum_pos = ranks[y].sum(axis=0)
    return (sum_pos - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)


def _pearson_cols(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    y = np.asarray(y, dtype=np.float64)
    yc = y - y.mean()
    denom_y = np.sqrt(np.dot(yc, yc))
    xc = x - x.mean(axis=0, keepdims=True)
    num = xc.T @ yc
    denom_x = np.sqrt((xc * xc).sum(axis=0))
    out = np.full(x.shape[1], np.nan, dtype=np.float64)
    ok = (denom_x > 0) & (denom_y > 0)
    out[ok] = num[ok] / (denom_x[ok] * denom_y)
    return out


def _aupr_cols(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Trapezoidal AUPR matching nichenetr (ROCR + caTools::trapz, NA->(0,1)).

    Tied scores are collapsed to a single threshold (ROCR behaviour).
    Wide ligand matrices are split across ``os.cpu_count()`` workers; each
    worker runs a column-batched argsort + padded trapz. Small matrices keep
    the original per-ligand loop (bit-identical to 0.2.0).
    """
    y_int = np.asarray(y, dtype=np.int8)
    n_pos = float(y_int.sum())
    n, l = x.shape
    if n_pos == 0:
        return np.full(l, np.nan, dtype=np.float64)
    workers = ligand_chunk_workers(l, kind="aupr")
    if workers <= 1:
        return _aupr_cols_serial(x, y_int, n_pos)
    spans = _ligand_spans(l, workers)
    out = np.empty(l, dtype=np.float64)

    def _work(span: tuple[int, int]) -> tuple[int, int, np.ndarray]:
        start, stop = span
        return start, stop, _aupr_cols_vectorized(x[:, start:stop], y_int, n_pos)

    with ThreadPoolExecutor(max_workers=len(spans)) as pool:
        for start, stop, chunk in pool.map(_work, spans):
            out[start:stop] = chunk
    return out


def _aupr_cols_serial(x: np.ndarray, y: np.ndarray, n_pos: float) -> np.ndarray:
    """0.2.0 per-ligand ROCR AUPR loop."""
    l = x.shape[1]
    aupr = np.empty(l, dtype=np.float64)
    for j in range(l):
        aupr[j] = _aupr_one(x[:, j], y, n_pos)
    return aupr


def _aupr_cols_vectorized(x: np.ndarray, y: np.ndarray, n_pos: float) -> np.ndarray:
    """Column-batched ROCR AUPR. Extra padded trapz segments have zero d(recall)."""
    y = np.asarray(y, dtype=np.float64)
    n, l = x.shape
    if n_pos == 0:
        return np.full(l, np.nan, dtype=np.float64)
    order = np.argsort(-x, axis=0, kind="mergesort")
    y_sorted = y[order]
    sorted_x = np.take_along_axis(x, order, axis=0)
    end_mask = np.empty((n, l), dtype=bool)
    end_mask[:-1] = sorted_x[:-1] != sorted_x[1:]
    end_mask[-1] = True
    true_positive = np.cumsum(y_sorted, axis=0, dtype=np.float64)
    n_ends = end_mask.sum(axis=0)
    max_ends = int(n_ends.max()) if l else 0
    if max_ends == 0:
        return np.full(l, np.nan, dtype=np.float64)
    compact_tp = np.zeros((max_ends, l), dtype=np.float64)
    compact_pos = np.zeros((max_ends, l), dtype=np.float64)
    end_rank = np.cumsum(end_mask, axis=0, dtype=np.intp) - 1
    rows, cols = np.nonzero(end_mask)
    compact_tp[end_rank[rows, cols], cols] = true_positive[rows, cols]
    compact_pos[end_rank[rows, cols], cols] = rows + 1.0
    last_idx = np.maximum(n_ends - 1, 0)
    ligand_i = np.arange(l)
    last_tp = compact_tp[last_idx, ligand_i]
    last_pos = compact_pos[last_idx, ligand_i]
    pad = np.arange(max_ends)[:, None] >= n_ends[None, :]
    compact_tp = np.where(pad, last_tp[None, :], compact_tp)
    compact_pos = np.where(pad, last_pos[None, :], compact_pos)
    recall = compact_tp / n_pos
    precision = compact_tp / np.maximum(compact_pos, 1.0)
    recall = np.vstack((np.zeros((1, l), dtype=np.float64), recall))
    precision = np.vstack((np.ones((1, l), dtype=np.float64), precision))
    return _trapezoid(precision, recall, axis=0)


def _aupr_one(scores: np.ndarray, y: np.ndarray, n_pos: float) -> float:
    order = np.argsort(-scores, kind="mergesort")
    y_s = y[order]
    s = scores[order]
    # unique-threshold boundaries (ROCR groups ties)
    # first index of each run of equal scores
    change = np.empty(s.size, dtype=bool)
    change[0] = True
    change[1:] = s[1:] != s[:-1]
    idx = np.flatnonzero(change)
    # cumulative at the *end* of each tied group
    tp_all = np.cumsum(y_s, dtype=np.float64)
    fp_all = np.cumsum(1 - y_s, dtype=np.float64)
    ends = np.empty(idx.size, dtype=np.int64)
    ends[:-1] = idx[1:] - 1
    ends[-1] = s.size - 1
    tp = tp_all[ends]
    fp = fp_all[ends]
    rec = tp / n_pos
    prec = tp / np.maximum(tp + fp, 1.0)
    rec = np.concatenate(([0.0], rec))
    prec = np.concatenate(([1.0], prec))
    return float(_trapezoid(prec, rec))


def _aupr_cols_fast_noties(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Vectorized AUPR assuming no / few ties (still correct if ties are broken stably)."""
    y = np.asarray(y, dtype=np.float64)
    n_pos = y.sum()
    n, l = x.shape
    if n_pos == 0:
        return np.full(l, np.nan, dtype=np.float64)
    order = np.argsort(-x, axis=0, kind="mergesort")
    y_s = y[order]
    tp = np.cumsum(y_s, axis=0)
    fp = np.cumsum(1.0 - y_s, axis=0)
    rec = tp / n_pos
    prec = tp / np.maximum(tp + fp, 1.0)
    rec = np.vstack([np.zeros((1, l), dtype=np.float64), rec])
    prec = np.vstack([np.ones((1, l), dtype=np.float64), prec])
    return _trapezoid(prec, rec, axis=0)


def score_ligand_matrix(
    x,
    y,
    *,
    backend: str = "cpu",
    aupr_ties: bool = True,
) -> dict:
    """Score each column of x against binary labels y.

    Parameters
    ----------
    x : array (n_genes, n_ligands)
    y : array (n_genes,) bool / 0-1
    backend : 'cpu' | 'gpu'
    aupr_ties : if True, collapse tied scores (ROCR). Slightly slower.

    Returns dict of 1-d numpy arrays: auroc, aupr, aupr_corrected, pearson.
    """
    x = np.asarray(x, dtype=np.float64, order="F")
    y_bool = np.asarray(y, dtype=bool)
    if x.ndim != 2:
        raise ValueError("x must be 2-d (genes x ligands)")
    if y_bool.shape[0] != x.shape[0]:
        raise ValueError("y length must equal nrow(x)")
    n_pos = int(y_bool.sum())
    n = y_bool.size
    if n_pos == 0 or n_pos == n:
        raise ValueError("all genes have same response")

    if backend == "gpu":
        return _score_gpu(x, y_bool)

    return LigandActivityPlan(x).score_genes(y_bool, aupr_ties=aupr_ties)


def _score_gpu(x: np.ndarray, y_bool: np.ndarray) -> dict:
    torch = _torch_mod()
    if torch is None or not torch.cuda.is_available():
        raise RuntimeError("GPU backend requested but torch.cuda is not available")
    device = torch.device("cuda")
    xt = torch.as_tensor(np.ascontiguousarray(x), dtype=torch.float64, device=device)
    yt = torch.as_tensor(y_bool.astype(np.uint8), dtype=torch.float64, device=device)
    n, l = xt.shape
    n_pos = float(yt.sum().item())
    n_neg = n - n_pos

    # average-rank via double argsort + tie correction
    ranks = _rankdata_average_torch(xt)
    sum_pos = (ranks * yt[:, None]).sum(dim=0)
    auroc = (sum_pos - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)

    yc = yt - yt.mean()
    xc = xt - xt.mean(dim=0, keepdim=True)
    num = xc.T @ yc
    denom_x = torch.sqrt((xc * xc).sum(dim=0))
    denom_y = torch.sqrt(torch.dot(yc, yc))
    pearson = num / (denom_x * denom_y)
    pearson = torch.where(denom_x > 0, pearson, torch.full_like(pearson, float("nan")))

    # AUPR: exact tie-collapsed CPU path (ROCR-equivalent). The GPU
    # scan does not collapse tied zeros and would drift ~1e-3 on NicheNet priors.
    aupr = _aupr_cols(x, y_bool)

    aupr_random = n_pos / float(n)
    return {
        "auroc": auroc.detach().cpu().numpy(),
        "aupr": aupr,
        "aupr_corrected": aupr - aupr_random,
        "pearson": pearson.detach().cpu().numpy(),
    }


def _rankdata_average_torch(x):
    """Average ranks along dim 0. x is (n, L) float tensor."""
    torch = _torch_mod()
    n, l = x.shape
    sorter = torch.argsort(x, dim=0, stable=True)
    xs = torch.gather(x, 0, sorter)
    ordinal = torch.arange(1, n + 1, device=x.device, dtype=torch.float64)
    ordinal = ordinal.unsqueeze(1).expand(n, l)
    # run lengths of ties in sorted values
    neq = torch.ones((n, l), dtype=torch.bool, device=x.device)
    neq[1:] = xs[1:] != xs[:-1]
    # start indices of runs: cumsum of neq
    run_id = neq.cumsum(dim=0)
    # sum and count per run via scatter
    max_run = int(run_id[-1].max().item())
    # use a dense (max_run+1, L) buffer
    sums = torch.zeros((max_run + 1, l), dtype=torch.float64, device=x.device)
    counts = torch.zeros((max_run + 1, l), dtype=torch.float64, device=x.device)
    sums.scatter_add_(0, run_id, ordinal)
    counts.scatter_add_(0, run_id, torch.ones_like(ordinal))
    avg = sums / counts.clamp(min=1.0)
    ranked_sorted = torch.gather(avg, 0, run_id)
    ranks = torch.empty_like(ranked_sorted)
    ranks.scatter_(0, sorter, ranked_sorted)
    return ranks


def _aupr_cols_torch(x, y, n_pos: float):
    """Per-column AUPR on GPU; ties broken stably (no collapse). Close to ROCR when ties are rare."""
    torch = _torch_mod()
    n, l = x.shape
    order = torch.argsort(x, dim=0, descending=True, stable=True)
    y_s = torch.gather(y.unsqueeze(1).expand(n, l), 0, order)
    tp = torch.cumsum(y_s, dim=0)
    fp = torch.cumsum(1.0 - y_s, dim=0)
    rec = tp / n_pos
    prec = tp / torch.clamp(tp + fp, min=1.0)
    rec = torch.cat([torch.zeros((1, l), dtype=x.dtype, device=x.device), rec], dim=0)
    prec = torch.cat([torch.ones((1, l), dtype=x.dtype, device=x.device), prec], dim=0)
    return torch.trapezoid(prec, rec, dim=0)


def score_cells(
    x,
    y_cells,
    *,
    backend: str = "cpu",
    aupr_ties: bool = True,
) -> dict:
    """Score every cell (row of y_cells) against every ligand (column of x).

    Parameters
    ----------
    x : (n_genes, n_ligands) ligand-target scores
    y_cells : (n_cells, n_genes) binary genesets
    aupr_ties : collapse equal scores to ROCR thresholds when True

    Returns dict of arrays shaped (n_cells, n_ligands).
    """
    x = np.asarray(x, dtype=np.float64)
    y_cells = np.asarray(y_cells, dtype=np.float64)
    if backend == "gpu":
        return _score_cells_gpu(x, y_cells, aupr_ties=aupr_ties)
    return _score_cells_cpu(x, y_cells, aupr_ties=aupr_ties)


def _descending_order_ranks_and_ends(
    x: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, list[np.ndarray]]:
    """One stable sort supplies AUROC ranks and ROCR tie-group endpoints."""
    n, n_ligands = x.shape
    order = np.argsort(-x, axis=0, kind="mergesort")
    sorted_x = np.take_along_axis(x, order, axis=0)
    ranks = np.empty_like(x, dtype=np.float64)
    ends_by_ligand = []
    for j in range(n_ligands):
        end_mask = np.empty(n, dtype=bool)
        end_mask[:-1] = sorted_x[:-1, j] != sorted_x[1:, j]
        end_mask[-1] = True
        ends = np.flatnonzero(end_mask)
        starts = np.concatenate(([0], ends[:-1] + 1))
        lengths = ends - starts + 1
        average_rank = n - 0.5 * (starts + ends)
        ranks[order[:, j], j] = np.repeat(average_rank, lengths)
        ends_by_ligand.append(ends)
    return order, ranks, ends_by_ligand


def _aupr_one_ligand_batch(
    true_positive: np.ndarray,
    n_pos: np.ndarray,
    ends: np.ndarray,
    n_batch: int,
) -> np.ndarray:
    tp = true_positive[:, ends]
    with np.errstate(divide="ignore", invalid="ignore"):
        recall = tp / n_pos[:, None]
    precision = tp / (ends + 1.0)[None, :]
    recall = np.concatenate((np.zeros((n_batch, 1)), recall), axis=1)
    precision = np.concatenate((np.ones((n_batch, 1)), precision), axis=1)
    return _trapezoid(precision, recall, axis=1)


def _aupr_cells_preordered(
    y_cells: np.ndarray,
    order: np.ndarray,
    ends_by_ligand: list[np.ndarray],
    *,
    collapse_ties: bool,
    max_elements: int = 1_000_000,
    cell_chunk: int = 64,
) -> np.ndarray:
    """ROCR AUPR with only cells-in-block × genes temporary arrays.

    A ligand's tied thresholds and ordering are shared by all cells. Never
    gather the extra ligand dimension into a three-dimensional array.
    """
    n_cells, n = y_cells.shape
    n_ligands = order.shape[1]
    out = np.empty((n_cells, n_ligands), dtype=np.float64)
    workers = max(1, ligand_chunk_workers(n_ligands, kind="aupr"))
    batch_size = max(1, min(64, cell_chunk, n_cells, int(max_elements) // max(n * workers, 1)))
    all_ends = np.arange(n, dtype=np.int64)
    positives = y_cells.sum(axis=1)

    def _work(span):
        for j in range(*span):
            for start in range(0, n_cells, batch_size):
                stop = min(start + batch_size, n_cells)
                # Own the gathered block so its cumulative sum can overwrite
                # it. Integer/bool inputs still need floating point counts.
                tp = np.asarray(y_cells[start:stop, order[:, j]], dtype=np.float64)
                np.cumsum(tp, axis=1, out=tp)
                ends = ends_by_ligand[j] if collapse_ties else all_ends
                out[start:stop, j] = _aupr_one_ligand_batch(
                    tp, positives[start:stop], ends, stop - start
                )
    if workers <= 1:
        _work((0, n_ligands))
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            list(pool.map(_work, _ligand_spans(n_ligands, workers)))
    out[positives == 0] = np.nan
    return out


class LigandActivityPlan:
    """Prepare one fixed genes × ligands prior for multiple response sets.

    The gene background and ligand order must remain identical for all calls.
    Prepared arrays own the information they need; the original prior can be
    released or edited afterwards without changing this plan. This CPU entry
    point preserves ROCR's tied-threshold trapezoidal definition by default.
    """

    def __init__(self, x):
        x = np.asarray(x, dtype=np.float64)
        if x.ndim != 2 or x.shape[0] == 0:
            raise ValueError("prior must be a nonempty genes × ligands matrix")
        self.order, self.ranks, self.ends = _descending_order_ranks_and_ends(x)
        # The historical single-response API uses scipy.rankdata, which
        # propagates NaN columns. Its no-SciPy fallback has its own ordering.
        # Preserve that boundary without changing the old score_cells path.
        self.nan_columns = np.isnan(x).any(axis=0)
        self.nan_gene_ranks = (_rankdata_average(x[:, self.nan_columns])
                               if self.nan_columns.any() else None)
        self.centered = x - x.mean(axis=0, keepdims=True)
        self.norms = np.sqrt((self.centered * self.centered).sum(axis=0))
        self.n_genes = x.shape[0]

    def score_genes(self, y, *, aupr_ties=True):
        """One binary response set; return ligand vectors including corrected AUPR."""
        labels = np.asarray(y, dtype=bool)
        if labels.shape != (self.n_genes,):
            raise ValueError("response must follow the prior gene rows")
        n_pos = int(labels.sum())
        if n_pos == 0 or n_pos == self.n_genes:
            raise ValueError("all genes have same response")
        auroc = _auroc_from_ranks(self.ranks, labels)
        if self.nan_gene_ranks is not None:
            auroc[self.nan_columns] = _auroc_from_ranks(self.nan_gene_ranks, labels)
        yc = labels.astype(np.float64) - labels.mean()
        denom_y = np.sqrt(np.dot(yc, yc))
        with np.errstate(divide="ignore", invalid="ignore"):
            pearson = (self.centered.T @ yc) / (self.norms * denom_y)
        aupr = _aupr_cells_preordered(
            labels[None], self.order, self.ends, collapse_ties=aupr_ties)[0]
        return {"auroc": auroc, "aupr": aupr,
                "aupr_corrected": aupr - n_pos / float(self.n_genes), "pearson": pearson}

    def score_cells(self, y_cells, *, aupr_ties=True, cell_chunk=64):
        """Score cells/groups against the same prior; do not sort or center it again."""
        labels = np.asarray(y_cells, dtype=np.float64)
        if labels.ndim != 2 or labels.shape[1] != self.n_genes:
            raise ValueError("responses must be cells × genes in prior row order")
        if not isinstance(cell_chunk, (int, np.integer)) or cell_chunk < 1:
            raise ValueError("cell_chunk must be a positive integer")
        shape = (labels.shape[0], self.ranks.shape[1])
        auroc, pearson = np.empty(shape), np.empty(shape)
        for start in range(0, labels.shape[0], cell_chunk):
            stop = min(start + cell_chunk, labels.shape[0])
            block = labels[start:stop]
            n_pos = block.sum(axis=1, keepdims=True)
            n_neg = self.n_genes - n_pos
            sum_pos = block @ self.ranks
            yc = block - block.mean(axis=1, keepdims=True)
            denom_y = np.sqrt((yc * yc).sum(axis=1, keepdims=True))
            with np.errstate(divide="ignore", invalid="ignore"):
                auroc[start:stop] = (sum_pos - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
                pearson[start:stop] = (yc @ self.centered) / (denom_y * self.norms)
        aupr = _aupr_cells_preordered(
            labels, self.order, self.ends, collapse_ties=aupr_ties, cell_chunk=cell_chunk)
        return {"auroc": auroc, "aupr": aupr, "pearson": pearson}


def _score_cells_cpu(
    x: np.ndarray, y_cells: np.ndarray, *, aupr_ties: bool
) -> dict:
    return LigandActivityPlan(x).score_cells(y_cells, aupr_ties=aupr_ties)


def _score_cells_gpu(
    x: np.ndarray, y_cells: np.ndarray, *, aupr_ties: bool
) -> dict:
    torch = _torch_mod()
    if torch is None or not torch.cuda.is_available():
        raise RuntimeError("GPU backend requested but torch.cuda is not available")
    device = torch.device("cuda")
    xt = torch.as_tensor(np.ascontiguousarray(x), dtype=torch.float64, device=device)
    yt = torch.as_tensor(np.ascontiguousarray(y_cells), dtype=torch.float64, device=device)
    n, l = xt.shape
    order_cpu = ends = None
    if aupr_ties:
        order_cpu, ranks_cpu, ends = _descending_order_ranks_and_ends(x)
        ranks = torch.as_tensor(ranks_cpu, dtype=torch.float64, device=device)
    else:
        ranks = _rankdata_average_torch(xt)
    n_pos = yt.sum(dim=1, keepdim=True)
    n_neg = n - n_pos
    sum_pos = yt @ ranks
    auroc = (sum_pos - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)

    yc = yt - yt.mean(dim=1, keepdim=True)
    xc = xt - xt.mean(dim=0, keepdim=True)
    num = yc @ xc
    denom_y = torch.sqrt((yc * yc).sum(dim=1, keepdim=True))
    denom_x = torch.sqrt((xc * xc).sum(dim=0, keepdim=True))
    pearson = num / (denom_y * denom_x)

    if aupr_ties:
        # ROCR-equivalent exact path. Ordering is shared across all cells.
        aupr_cpu = _aupr_cells_preordered(
            y_cells, order_cpu, ends, collapse_ties=True
        )
        return {
            "auroc": auroc.detach().cpu().numpy(),
            "aupr": aupr_cpu,
            "pearson": pearson.detach().cpu().numpy(),
        }

    # Explicit approximate path: ties are broken stably on GPU.
    n_cells = yt.shape[0]
    aupr = torch.empty((n_cells, l), dtype=torch.float64, device=device)
    # memory of gather: B * n * L * 8. Keep under ~1.5 GB -> B * n * L < 2e8
    max_elems = 2e8
    b = max(1, int(max_elems / max(n * l, 1)))
    b = min(b, n_cells)
    order = torch.argsort(xt, dim=0, descending=True, stable=True)
    arange_n = torch.arange(1, n + 1, device=device, dtype=torch.float64).unsqueeze(0)
    for start in range(0, n_cells, b):
        sl = slice(start, min(start + b, n_cells))
        yb = yt[sl]  # (B, n)
        B = yb.shape[0]
        # y_sorted[b, i, lig] = yb[b, order[i, lig]]
        y_s = yb[:, order]  # (B, n, L) advanced indexing
        n_pos_b = yb.sum(dim=1)  # (B,)
        tp = torch.cumsum(y_s, dim=1)
        rec = tp / n_pos_b.clamp(min=1.0).view(B, 1, 1)
        prec = tp / arange_n.view(1, n, 1)
        rec0 = torch.zeros((B, 1, l), dtype=torch.float64, device=device)
        prec0 = torch.ones((B, 1, l), dtype=torch.float64, device=device)
        rec = torch.cat([rec0, rec], dim=1)
        prec = torch.cat([prec0, prec], dim=1)
        aupr[sl] = torch.trapezoid(prec, rec, dim=1)
    return {
        "auroc": auroc.detach().cpu().numpy(),
        "aupr": aupr.detach().cpu().numpy(),
        "pearson": pearson.detach().cpu().numpy(),
    }


def binarize_cells_quantile(expression, q: float = 0.975) -> np.ndarray:
    """R-compatible type-7 quantile threshold per cell (rows)."""
    expression = np.asarray(expression, dtype=np.float64)
    thr = np.quantile(expression, q, axis=1, method="linear")
    return (expression >= thr[:, None]).astype(np.float64)
