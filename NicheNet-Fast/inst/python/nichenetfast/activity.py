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

    # One stable sort supplies both AUROC and the tied PR curve. Group
    # endpoints are compact 1-D arrays, avoiding padded curve/rank matrices.
    outputs = {key: np.empty(x.shape[1], dtype=np.float64)
               for key in ("auroc", "aupr", "pearson")}
    yc = y_bool.astype(np.float64) - n_pos / float(n)
    denom_y = np.sqrt(np.dot(yc, yc))
    n_neg = n - n_pos
    n_ligands = x.shape[1]
    # Bound the combined slab workspace, including endpoint vectors, to
    # roughly 64 MiB; one column remains the minimum unit of work.
    workspace = 64 * 1024**2
    workers = min(host_thread_count(), max(1, n_ligands // 32),
                  max(1, workspace // (128 * n)))
    width = max(1, workspace // (128 * n * workers))
    width = min(width, max(1, (n_ligands + workers - 1) // workers))
    spans = [(a, min(a + width, n_ligands)) for a in range(0, n_ligands, width)]

    def _score_span(span: tuple[int, int]) -> None:
        a, b = span
        scores = x[:, a:b]
        order = np.argsort(-scores, axis=0, kind="stable")
        sorted_scores = np.take_along_axis(scores, order, axis=0)
        tp_all = np.cumsum(y_bool[order], axis=0, dtype=np.float64)
        end_mask = np.empty(order.shape, dtype=bool)
        end_mask[:-1] = sorted_scores[:-1] != sorted_scores[1:]
        end_mask[-1] = True
        # nonzero on the transpose groups endpoints by ligand.
        cols, rows = np.nonzero(end_mask.T)
        first = np.r_[True, cols[1:] != cols[:-1]]
        group_starts = np.flatnonzero(first)
        tp = tp_all[rows, cols]
        previous_tp = np.roll(tp, 1)
        previous_tp[first] = 0.0
        positive_in_group = tp - previous_tp
        previous_count = np.roll(rows + 1, 1)
        previous_count[first] = 0
        average_rank = n - 0.5 * (previous_count + rows)
        rank_sum = np.add.reduceat(positive_in_group * average_rank, group_starts)
        outputs["auroc"][a:b] = (rank_sum - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)
        if aupr_ties:
            precision = tp / (rows + 1.0)
            previous_precision = np.roll(precision, 1)
            previous_precision[first] = 1.0
            area = 0.5 * (precision + previous_precision) * positive_in_group
            outputs["aupr"][a:b] = np.add.reduceat(area, group_starts) / n_pos
        else:
            precision = tp_all / np.arange(1.0, n + 1.0)[:, None]
            delta_tp = np.empty_like(tp_all)
            delta_tp[0] = tp_all[0] * 0.5 * (1.0 + precision[0])
            delta_tp[1:] = np.diff(tp_all, axis=0) * 0.5 * (precision[1:] + precision[:-1])
            outputs["aupr"][a:b] = delta_tp.sum(axis=0) / n_pos
        centered = scores - scores.mean(axis=0)
        denom_x = np.sqrt(np.einsum("ij,ij->j", centered, centered))
        with np.errstate(divide="ignore", invalid="ignore"):
            outputs["pearson"][a:b] = np.einsum("ij,i->j", centered, yc) / (denom_x * denom_y)
        outputs["auroc"][a:b][np.isnan(scores).any(axis=0)] = np.nan

    if workers <= 1:
        for span in spans:
            _score_span(span)
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for _ in pool.map(_score_span, spans):
                pass
    outputs["aupr_corrected"] = outputs["aupr"] - n_pos / float(n)
    return outputs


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
    precision = tp / (ends + 1.0)[None, :]
    # Integrate directly in TP coordinates, then divide by n_pos once.
    # This removes recall arrays and two concatenations per ligand batch.
    delta_tp = np.empty_like(tp)
    delta_tp[:, 0] = tp[:, 0]
    np.subtract(tp[:, 1:], tp[:, :-1], out=delta_tp[:, 1:])
    delta_tp[:, 0] *= 0.5 * (1.0 + precision[:, 0])
    delta_tp[:, 1:] *= 0.5 * (precision[:, 1:] + precision[:, :-1])
    with np.errstate(divide="ignore", invalid="ignore"):
        return delta_tp.sum(axis=1) / n_pos


def _aupr_cells_preordered(
    y_cells: np.ndarray,
    order: np.ndarray,
    ends_by_ligand: list[np.ndarray],
    *,
    collapse_ties: bool,
    max_elements: int = 1_000_000,
) -> np.ndarray:
    """Stream ligand columns; never allocate cells × genes × ligands."""
    n_cells, n = y_cells.shape
    n_ligands = order.shape[1]
    out = np.empty((n_cells, n_ligands), dtype=np.float64)
    if not n_cells or not n_ligands:
        return out
    workers = ligand_chunk_workers(n_ligands, kind="aupr")
    # The budget is shared, never multiplied by the machine's core count.
    # Six arrays cover the gather, tied endpoints and integration workspace.
    elem_budget = max(1, int(max_elements))
    workers = min(workers, max(1, elem_budget // max(6 * n, 1)))
    batch_size = max(1, min(n_cells, elem_budget // max(6 * n * workers, 1)))
    all_ends = np.arange(n, dtype=np.int64)
    n_pos_all = y_cells.sum(axis=1)

    def _work(span: tuple[int, int]) -> None:
        for j in range(*span):
            ends = ends_by_ligand[j] if collapse_ties else all_ends
            for start in range(0, n_cells, batch_size):
                stop = min(start + batch_size, n_cells)
                # np.take keeps genes contiguous for the cumulative scan.
                true_positive = np.take(y_cells[start:stop], order[:, j], axis=1)
                np.cumsum(true_positive, axis=1, out=true_positive)
                out[start:stop, j] = _aupr_one_ligand_batch(
                    true_positive, n_pos_all[start:stop], ends, stop - start
                )

    spans = _ligand_spans(n_ligands, workers)
    if workers <= 1:
        _work(spans[0])
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for _ in pool.map(_work, spans):
                pass
    return out


def _score_cells_cpu(
    x: np.ndarray, y_cells: np.ndarray, *, aupr_ties: bool
) -> dict:
    order, ranks, ends_by_ligand = _descending_order_ranks_and_ends(x)
    n = x.shape[0]
    n_pos = y_cells.sum(axis=1, keepdims=True)
    n_neg = n - n_pos
    sum_pos = y_cells @ ranks
    with np.errstate(divide="ignore", invalid="ignore"):
        auroc = (sum_pos - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)
    xc = x - x.mean(axis=0, keepdims=True)
    denom_x = np.sqrt(np.einsum("ij,ij->j", xc, xc))[None, :]
    pearson = np.empty_like(auroc)
    batch_size = max(1, 8_000_000 // max(n, 1))
    for start in range(0, y_cells.shape[0], batch_size):
        stop = min(start + batch_size, y_cells.shape[0])
        yc = y_cells[start:stop] - y_cells[start:stop].mean(axis=1, keepdims=True)
        denom_y = np.sqrt(np.einsum("ij,ij->i", yc, yc))[:, None]
        with np.errstate(divide="ignore", invalid="ignore"):
            pearson[start:stop] = (yc @ xc) / (denom_y * denom_x)
    aupr = _aupr_cells_preordered(
        y_cells, order, ends_by_ligand, collapse_ties=aupr_ties
    )
    return {"auroc": auroc, "aupr": aupr, "pearson": pearson}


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
