"""singscore 1.30 rankGenes + simpleScore / multiScore.

Official Φ (Foroutan et al.; ``singscore`` ``rankExpr`` / ``calcScores``):

* Per-sample ranks use ``matrixStats::colRanks(..., ties.method="min")``:
  the lowest value is rank 1; ties take the minimum rank.
* ``low = (n_set + 1) / 2``, ``high = (2 N - n_set + 1) / 2``.
* Normalized score ``(mean(ranks) - low) / (high - low)``.
* ``centerScore=TRUE`` adds ``-0.5`` on the up score and on the flipped
  down score. Down score is ``1 - normalized``.
* Dispersion is R ``mad`` (constant 1.4826) of the set's ranks.
  MAD is not a sum, so operator B does not replace it.

Operators: **A** one pass of means across sets; **C** cell tiles of an
already ranked matrix; **D** one ranking reused by every signature.
``share_ranks=False`` recomputes that same full-background ranking once
per signature. ``batch=False`` scores sets in a Python loop. Both
ablations keep the same numbers.
"""

from __future__ import annotations

import numpy as np
from scipy.stats import rankdata

_MAD_CONSTANT = 1.4826


def rank_genes(expression: np.ndarray) -> np.ndarray:
    """Genes × cells ranks. Lowest expression has rank 1; ties use min."""
    expression = np.asarray(expression, dtype=np.float64)
    if expression.ndim != 2:
        raise ValueError("expression must be genes × cells")
    return rankdata(expression, axis=0, method="min")


def _bounds(n_set: int, n_genes: int) -> tuple[float, float]:
    low = (n_set + 1) / 2.0
    high = (2.0 * n_genes - n_set + 1) / 2.0
    return low, high


def _mad(ranks: np.ndarray) -> np.ndarray:
    """R ``mad`` along axis 0. ``ranks`` is genes-in-set × cells."""
    center = np.median(ranks, axis=0)
    return _MAD_CONSTANT * np.median(np.abs(ranks - center), axis=0)


def _direction(ranks: np.ndarray, index: np.ndarray, *, center: bool) -> tuple[np.ndarray, np.ndarray]:
    if index.size < 1:
        raise ValueError("a direction with genes must be non-empty")
    if np.any(index < 0) or np.any(index >= ranks.shape[0]):
        raise ValueError("gene index out of range")
    taken = ranks[index]
    low, high = _bounds(int(index.size), int(ranks.shape[0]))
    span = high - low
    if span == 0.0:
        raise ValueError("gene set is the entire background; score is undefined")
    normalized = (taken.mean(axis=0) - low) / span
    offset = -0.5 if center else 0.0
    return normalized + offset, _mad(taken)


def _write_pair(total, dispersion, up, down, j, up_score, up_disp, downs, ranks, center):
    if downs is None or downs[j].size == 0:
        total[j] = up_score
        dispersion[j] = up_disp
        up[j] = up_score
        if down is not None:
            down[j] = np.nan
        return
    down_norm, down_disp = _direction(ranks, downs[j], center=False)
    offset = -0.5 if center else 0.0
    down_score = 1.0 - down_norm + offset
    total[j] = up_score + down_score
    dispersion[j] = 0.5 * (up_disp + down_disp)
    up[j] = up_score
    down[j] = down_score


def _grouped_direction(ranks: np.ndarray, indices: list[np.ndarray], *, center: bool):
    """Means for several sets of one width. ``indices`` are equal length."""
    stacked = np.stack(indices)
    taken = ranks[stacked]
    low, high = _bounds(int(stacked.shape[1]), int(ranks.shape[0]))
    span = high - low
    if span == 0.0:
        raise ValueError("gene set is the entire background; score is undefined")
    normalized = (taken.mean(axis=1) - low) / span
    offset = -0.5 if center else 0.0
    center_rank = np.median(taken, axis=1)
    mad = _MAD_CONSTANT * np.median(np.abs(taken - center_rank[:, None, :]), axis=1)
    return normalized + offset, mad


def _score_matrix(ranks: np.ndarray, ups: list[np.ndarray], downs, *, center: bool, batch: bool) -> dict[str, np.ndarray]:
    n_sets = len(ups)
    n_cells = ranks.shape[1]
    total = np.empty((n_sets, n_cells), dtype=np.float64)
    dispersion = np.empty((n_sets, n_cells), dtype=np.float64)
    up = np.empty((n_sets, n_cells), dtype=np.float64)
    down = None if downs is None else np.full((n_sets, n_cells), np.nan)
    if not batch:
        for j in range(n_sets):
            up_score, up_disp = _direction(ranks, ups[j], center=center)
            _write_pair(total, dispersion, up, down, j, up_score, up_disp, downs, ranks, center)
    else:
        by_width: dict[int, list[int]] = {}
        for j, idx in enumerate(ups):
            by_width.setdefault(int(idx.size), []).append(j)
        for members in by_width.values():
            up_score, up_disp = _grouped_direction(ranks, [ups[j] for j in members], center=center)
            for local, j in enumerate(members):
                _write_pair(
                    total, dispersion, up, down, j, up_score[local], up_disp[local], downs, ranks, center
                )
    out = {"total": total, "dispersion": dispersion, "up": up}
    if down is not None:
        out["down"] = down
    return out


def singscore(
    expression: np.ndarray,
    up_sets,
    down_sets=None,
    *,
    center: bool = True,
    ranks: np.ndarray | None = None,
    share_ranks: bool = True,
    batch: bool = True,
    cell_chunk: int | None = None,
) -> dict[str, np.ndarray]:
    """Score many signatures on a genes × cells matrix.

    ``down_sets`` must match ``up_sets`` in length when given. An empty
    down index means an up-only signature.
    """
    expression = np.asarray(expression, dtype=np.float64)
    if expression.ndim != 2:
        raise ValueError("expression must be genes × cells")
    ups = [np.atleast_1d(np.asarray(s, dtype=np.intp)) for s in up_sets]
    if not ups:
        raise ValueError("need at least one up set")
    downs = None
    if down_sets is not None:
        downs = [np.atleast_1d(np.asarray(s, dtype=np.intp)) for s in down_sets]
        if len(downs) != len(ups):
            raise ValueError("down_sets length must match up_sets")
    n_genes, n_cells = expression.shape

    if not share_ranks:
        if cell_chunk not in (None, n_cells):
            raise ValueError("cell tiling requires the shared ranking")
        pieces = []
        for j, idx in enumerate(ups):
            one_down = None if downs is None else [downs[j]]
            pieces.append(
                _score_matrix(rank_genes(expression), [idx], one_down, center=center, batch=True)
            )
        keys = pieces[0]
        return {key: np.concatenate([p[key] for p in pieces], axis=0) for key in keys}

    if ranks is None:
        ranks = rank_genes(expression)
    else:
        ranks = np.asarray(ranks)
        if ranks.shape != (n_genes, n_cells):
            raise ValueError("ranks shape must match expression")
    if cell_chunk is None or int(cell_chunk) >= n_cells:
        return _score_matrix(ranks, ups, downs, center=center, batch=batch)
    parts = []
    for start in range(0, n_cells, int(cell_chunk)):
        parts.append(
            _score_matrix(
                ranks[:, start : start + int(cell_chunk)],
                ups,
                downs,
                center=center,
                batch=batch,
            )
        )
    return {key: np.concatenate([p[key] for p in parts], axis=1) for key in parts[0]}
