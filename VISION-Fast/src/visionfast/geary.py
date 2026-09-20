"""Shared sparse-graph evaluation of VISION's Geary C statistic.

The statistical definition follows YosefLab/VISION commit
0de1c08ec06100a6831684ba62ec4202772e7b90, src/Geary.cpp and
R/methods-Signature.R::sigsVsProjection_n. Neighbor indices here are zero based.
"""

from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.stats import rankdata


def _neighbors(indices, weights):
    indices = np.asarray(indices)
    weights = np.asarray(weights, dtype=np.float64)
    if indices.ndim != 2 or weights.shape != indices.shape:
        raise ValueError("indices and weights must have the same cells × neighbors shape")
    if indices.dtype.kind not in "iu":
        raise ValueError("neighbor indices must be zero-based integers")
    n = indices.shape[0]
    if n < 2 or indices.shape[1] == 0:
        raise ValueError("need at least two cells and one neighbor per cell")
    if np.any(indices < 0) or np.any(indices >= n):
        raise ValueError("neighbor index is outside the cell range")
    if not np.isfinite(weights).all() or np.any(weights < 0):
        raise ValueError("weights must be finite and nonnegative")
    if not np.isfinite(weights.sum()) or weights.sum() <= 0:
        raise ValueError("total graph weight must be finite and positive")
    return indices, weights


def _scores(scores, n):
    scores = np.asarray(scores)
    if scores.ndim != 2 or scores.shape[0] != n:
        raise ValueError("scores must have cells × signatures shape matching the graph")
    if scores.dtype.kind not in "fiu":
        raise ValueError("scores must contain real numbers")
    # Conversion and finite checking happen per block below to avoid a full copy.
    return scores


def _block(scores, rank_scores):
    x = np.array(scores, dtype=np.float64, order="C", copy=True)
    if not np.isfinite(x).all():
        raise ValueError("scores must be finite; missing scores are not supported")
    if rank_scores:
        x = rankdata(x, axis=0, method="average")
    constant = np.ptp(x, axis=0) == 0 if not rank_scores else None
    # Geary C is invariant to shifts. Center before the quadratic identity to
    # avoid subtracting large nearly equal squares when scores have an offset.
    x -= x.mean(axis=0)
    # Decimal constants can have a rounded mean different from the stored
    # value. They still have mathematically zero variance (undefined Geary C).
    if constant is not None:
        x[:, constant] = 0
    return x


def weights_from_distances(distances):
    """VISION computeKNNWeights transform, given the SAME neighbor distances.

    Does not find neighbors: VISION's own approximate search may select a
    different graph than an exact KNN implementation. Rows remain directed.
    """
    d = np.asarray(distances, dtype=np.float64)
    if d.ndim != 2 or not d.shape[1] or not np.isfinite(d).all() or np.any(d < 0):
        raise ValueError("distances must be a finite nonnegative cells × neighbors matrix")
    sigma = d.max(axis=1, keepdims=True)
    sigma[sigma == 0] = 1.0
    weights = np.exp(-np.square(d / sigma))
    weights /= weights.sum(axis=1, keepdims=True)
    return weights


@dataclass(frozen=True)
class GearyGraph:
    """A graph prepared once and reused for all observed/random signatures.

    No symmetrization or normalization is silently performed. Duplicate
    neighbors are summed, which preserves the upstream edge-sum formula.
    """

    matrix: sparse.csr_matrix
    degree: np.ndarray
    total_weight: float

    @classmethod
    def from_neighbors(cls, indices, weights):
        indices, weights = _neighbors(indices, weights)
        n, k = indices.shape
        graph = sparse.csr_matrix(
            (weights.ravel().copy(), indices.ravel().copy(), np.arange(n + 1) * k),
            shape=(n, n),
        )
        graph.sum_duplicates()
        degree = np.asarray(graph.sum(axis=0)).ravel() + np.asarray(graph.sum(axis=1)).ravel()
        return cls(graph, degree, float(graph.sum()))

    def geary_c(self, scores, *, rank_scores=False, block_size=64):
        """Return one Geary C per signature; constant columns return NaN.

        Set rank_scores=True for the numeric gene-signature path in VISION.
        The default permits already ranked scores and upstream kernel tests.
        Temporary score storage is O(cells × block_size), not O(edges × signatures).
        """
        scores = _scores(scores, self.matrix.shape[0])
        if not isinstance(block_size, (int, np.integer)) or block_size < 1:
            raise ValueError("block_size must be a positive integer")
        n, p = scores.shape
        result = np.empty(p, dtype=np.float64)
        factor = (n - 1) / (2 * self.total_weight)
        for start in range(0, p, block_size):
            end = min(start + block_size, p)
            x = _block(scores[:, start:end], rank_scores)
            variance = np.einsum("ij,ij->j", x, x)
            neighbors = self.matrix @ x
            numerator = np.einsum("i,ij,ij->j", self.degree, x, x)
            numerator -= 2 * np.einsum("ij,ij->j", x, neighbors)
            # The exact numerator is nonnegative; cancellation can give -eps.
            np.maximum(numerator, 0, out=numerator)
            with np.errstate(divide="ignore", invalid="ignore"):
                result[start:end] = factor * numerator / variance
        return result

    def consistency(self, scores, *, rank_scores=True, block_size=64):
        """VISION numeric-signature consistency: 1 - Geary C of average ranks.

        This returns the effect-size statistic only, without random signatures,
        empirical p values, gene-set scoring, clustering, or VISION reports.
        """
        return 1.0 - self.geary_c(scores, rank_scores=rank_scores, block_size=block_size)


def geary_reference(scores, indices, weights, *, rank_scores=False):
    """Direct per-signature edge sum for formula tests, NOT an upstream baseline."""
    indices, weights = _neighbors(indices, weights)
    scores = _scores(scores, indices.shape[0])
    result = np.empty(scores.shape[1], dtype=np.float64)
    factor = (scores.shape[0] - 1) / (2 * weights.sum())
    for j in range(scores.shape[1]):
        x = _block(scores[:, j:j + 1], rank_scores)[:, 0]
        numerator = np.sum(weights * np.square(x[:, None] - x[indices]))
        with np.errstate(divide="ignore", invalid="ignore"):
            result[j] = factor * numerator / np.dot(x, x)
    return result
