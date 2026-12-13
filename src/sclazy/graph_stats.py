"""Shared sparse-graph autocorrelation kernels: VISION Geary's C, Hotspot, and Moran's I.

All three methods operate on the exact same prepared cell-neighborhood graph
``SharedCellGraph`` (sparse weight matrix W, row/column degrees, and Cliff-Ord
graph invariants S0, S1, S2) and reuse shared gene/feature means and variances.

References:
- VISION: DeTomaso et al. (2019), Nat Commun 10:4376.
- Hotspot: DeTomaso & Yosef (2021), Cell Systems 12(4):346-356.
- Moran's I: Cliff & Ord (1981); Monocle3 graph_test / Seurat RunMoransI.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.special import erfc
from scipy.stats import rankdata


def _validate_neighbors(indices, weights):
    indices = np.asarray(indices)
    weights = np.asarray(weights, dtype=np.float64)
    if indices.ndim != 2 or weights.shape != indices.shape:
        raise ValueError("indices and weights must have the same cells x neighbors shape")
    if indices.dtype.kind not in "iu":
        raise ValueError("neighbor indices must be zero-based integers")
    n = indices.shape[0]
    if n < 3 or indices.shape[1] == 0:
        raise ValueError("need at least three cells and one neighbor per cell")
    if np.any(indices < 0) or np.any(indices >= n):
        raise ValueError("neighbor index is outside the cell range")
    if not np.isfinite(weights).all() or np.any(weights < 0):
        raise ValueError("weights must be finite and nonnegative")
    if not np.isfinite(weights.sum()) or weights.sum() <= 0:
        raise ValueError("total graph weight must be finite and positive")
    return indices, weights


def weights_from_distances(distances: np.ndarray) -> np.ndarray:
    """VISION / Hotspot Gaussian KNN weight kernel from neighbor distances."""
    d = np.asarray(distances, dtype=np.float64)
    if d.ndim != 2 or not d.shape[1] or not np.isfinite(d).all() or np.any(d < 0):
        raise ValueError("distances must be finite nonnegative cells x neighbors")
    sigma = d.max(axis=1, keepdims=True)
    sigma[sigma == 0] = 1.0
    w = np.exp(-np.square(d / sigma))
    w /= w.sum(axis=1, keepdims=True)
    return w


@dataclass(frozen=True)
class SharedCellGraph:
    """Prepared sparse cell-neighborhood graph shared by VISION, Hotspot, and Moran's I.

    Precomputes once:
    - ``matrix``: CSR sparse weight matrix W (n_cells x n_cells)
    - ``row_sum`` / ``col_sum`` / ``degree`` (= row_sum + col_sum)
    - ``s0`` = sum_{i,j} w_{ij}
    - ``s1`` = 0.5 * sum_{i,j} (w_{ij} + w_{ji})^2
    - ``s2`` = sum_i (w_{i.} + w_{.i})^2
    - ``w_sq_sum`` = sum_{i,j} w_{ij}^2  (for Hotspot normal-model analytical variance)
    """

    matrix: sparse.csr_matrix
    row_sum: np.ndarray
    col_sum: np.ndarray
    degree: np.ndarray
    s0: float
    s1: float
    s2: float
    w_sq_sum: float

    @property
    def n_cells(self) -> int:
        return int(self.matrix.shape[0])

    @classmethod
    def from_neighbors(cls, indices, weights) -> "SharedCellGraph":
        indices, weights = _validate_neighbors(indices, weights)
        n, k = indices.shape
        graph = sparse.csr_matrix(
            (weights.ravel().copy(), indices.ravel().copy(), np.arange(n + 1) * k),
            shape=(n, n),
        )
        graph.sum_duplicates()
        return cls.from_sparse(graph)

    @classmethod
    def from_sparse(cls, matrix: sparse.spmatrix) -> "SharedCellGraph":
        graph = sparse.csr_matrix(matrix, dtype=np.float64)
        if not graph.has_canonical_format:
            graph = graph.copy()
            graph.sum_duplicates()
        if graph.ndim != 2 or graph.shape[0] != graph.shape[1] or graph.shape[0] < 3:
            raise ValueError("graph must be a square sparse matrix with at least 3 cells")
        row_sum = np.asarray(graph.sum(axis=1)).ravel()
        col_sum = np.asarray(graph.sum(axis=0)).ravel()
        degree = row_sum + col_sum
        s0 = float(row_sum.sum())
        if not np.isfinite(s0) or s0 <= 0:
            raise ValueError("total graph weight S0 must be finite and positive")
        w_sym = graph + graph.T
        s1 = 0.5 * float(w_sym.multiply(w_sym).sum())
        s2 = float(np.dot(degree, degree))
        w_sq_sum = float(graph.multiply(graph).sum())
        return cls(
            matrix=graph,
            row_sum=row_sum,
            col_sum=col_sum,
            degree=degree,
            s0=s0,
            s1=s1,
            s2=s2,
            w_sq_sum=w_sq_sum,
        )

    def geary_c(
        self, scores: np.ndarray, *, rank_scores: bool = False, block_size: int = 64
    ) -> np.ndarray:
        """VISION Geary's C across columns (cells x signatures)."""
        scores = np.asarray(scores)
        if scores.ndim != 2 or scores.shape[0] != self.n_cells:
            raise ValueError("scores must have shape (n_cells, n_features)")
        n, p = scores.shape
        result = np.empty(p, dtype=np.float64)
        factor = (n - 1) / (2.0 * self.s0)
        for start in range(0, p, block_size):
            end = min(start + block_size, p)
            x = np.array(scores[:, start:end], dtype=np.float64, order="C", copy=True)
            if not np.isfinite(x).all():
                raise ValueError("scores must be finite")
            if rank_scores:
                x = rankdata(x, axis=0, method="average")
            constant = np.ptp(x, axis=0) == 0 if not rank_scores else None
            x -= x.mean(axis=0)
            if constant is not None:
                x[:, constant] = 0.0
            variance = np.einsum("ij,ij->j", x, x)
            neighbors = self.matrix @ x
            numerator = np.einsum("i,ij,ij->j", self.degree, x, x)
            numerator -= 2.0 * np.einsum("ij,ij->j", x, neighbors)
            np.maximum(numerator, 0.0, out=numerator)
            with np.errstate(divide="ignore", invalid="ignore"):
                result[start:end] = factor * numerator / variance
        return result

    def vision_consistency(
        self, scores: np.ndarray, *, rank_scores: bool = True, block_size: int = 64
    ) -> np.ndarray:
        """VISION consistency: 1 - Geary's C."""
        return 1.0 - self.geary_c(scores, rank_scores=rank_scores, block_size=block_size)

    def morans_i(
        self,
        features: np.ndarray | sparse.spmatrix,
        *,
        feature_means: np.ndarray | None = None,
        block_size: int = 256,
    ) -> dict[str, np.ndarray]:
        """Exact Cliff-Ord Moran's I, analytical Z-score, and two-sided p-value.

        Parameters
        ----------
        features : cells x genes (or signatures) dense or sparse matrix.
        feature_means : optional precomputed per-feature means (shared from scLazy).
        block_size : number of features per block.
        """
        n, p = features.shape
        if n != self.n_cells:
            raise ValueError("features row count must match graph n_cells")
        if feature_means is not None:
            means_all = np.asarray(feature_means, dtype=np.float64)
            if means_all.shape != (p,):
                raise ValueError("feature_means shape must match n_features")
        else:
            means_all = None

        is_sp = sparse.issparse(features)
        feat_csc = features.tocsc(copy=False) if is_sp else np.asarray(features, dtype=np.float64)

        I_vals = np.full(p, np.nan, dtype=np.float64)
        z_vals = np.full(p, np.nan, dtype=np.float64)
        p_vals = np.full(p, np.nan, dtype=np.float64)

        ei = -1.0 / (n - 1.0)
        s0 = self.s0
        s1 = self.s1
        s2 = self.s2
        s0_sq = s0 * s0
        denom_var = (n - 1.0) * (n - 2.0) * (n - 3.0) * s0_sq

        for start in range(0, p, block_size):
            end = min(start + block_size, p)
            part = feat_csc[:, start:end]
            x = (part.toarray().astype(np.float64, copy=False) if is_sp
                 else np.array(part, dtype=np.float64, copy=True))
            if not np.isfinite(x).all():
                raise ValueError("features must be finite")
            mu = means_all[start:end] if means_all is not None else x.mean(axis=0)
            constant = np.ptp(x, axis=0) == 0
            x -= mu[None, :]
            if np.any(constant):
                x[:, constant] = 0.0

            m2 = np.einsum("ij,ij->j", x, x)  # sum (x_i - mu)^2
            wx = self.matrix @ x
            num = np.einsum("ij,ij->j", x, wx)

            valid = (m2 > 0.0) & (~constant)
            if not np.any(valid):
                continue

            i_blk = np.full(end - start, np.nan, dtype=np.float64)
            z_blk = np.full(end - start, np.nan, dtype=np.float64)
            p_blk = np.full(end - start, np.nan, dtype=np.float64)

            i_v = (n / s0) * (num[valid] / m2[valid])
            i_blk[valid] = i_v

            if n > 3:
                x_v = x[:, valid]
                m4 = np.einsum("ij,ij->j", x_v * x_v, x_v * x_v)
                b2 = (n * m4) / (m2[valid] * m2[valid])
                t1 = n * ((n * n - 3.0 * n + 3.0) * s1 - n * s2 + 3.0 * s0_sq)
                t2 = b2 * ((n * n - n) * s1 - 2.0 * n * s2 + 6.0 * s0_sq)
                ei2 = (t1 - t2) / denom_var
                var_i = np.maximum(ei2 - ei * ei, 0.0)
                sd_i = np.sqrt(var_i)
                ok_sd = sd_i > 0.0
                z_v = np.full_like(i_v, np.nan)
                p_v = np.full_like(i_v, np.nan)
                z_v[ok_sd] = (i_v[ok_sd] - ei) / sd_i[ok_sd]
                p_v[ok_sd] = erfc(np.abs(z_v[ok_sd]) / np.sqrt(2.0))
                z_blk[valid] = z_v
                p_blk[valid] = p_v

            I_vals[start:end] = i_blk
            z_vals[start:end] = z_blk
            p_vals[start:end] = p_blk

        return {"I": I_vals, "expected_I": ei, "z_score": z_vals, "p_value": p_vals}

    def hotspot_autocorrelation(
        self,
        features: np.ndarray | sparse.spmatrix,
        *,
        feature_means: np.ndarray | None = None,
        feature_variances: np.ndarray | None = None,
        block_size: int = 256,
    ) -> dict[str, np.ndarray]:
        """Exact Hotspot normal-model local autocorrelation (C, Z-score, one-sided p-value).

        Follows DeTomaso & Yosef (2021) ``hotspot/local_stats.py`` under the
        normal null model: for each feature standardized to mean 0 and sample/pop
        variance 1 (z_i = (x_i - mu) / sd), the local covariance statistic is

            G = sum_{i,j} w_{ij} z_i z_j = z^T W z

        with exact zero-mean null variance under i.i.d. standard-normal cells:

            Var(G) = 0.5 * sum_{i,j} (w_{ij} + w_{ji})^2 = S1   (for zero-diagonal W)
            C = G / (2 * S0)  (normalized Hotspot C in [-1, 1] scale matching Geary/Hotspot)
            Z = G / sqrt(Var(G))

        When diagonal entries w_{ii} = 0 (standard KNN graph without self-loops),
        E[G] = 0 and Var(G) = sum_{i,j} w_{ij}^2 + sum_{i,j} w_{ij} w_{ji} = S1.
        """
        n, p = features.shape
        if n != self.n_cells:
            raise ValueError("features row count must match graph n_cells")
        if (feature_means is None) != (feature_variances is None):
            raise ValueError("feature_means and feature_variances must be supplied together")

        is_sp = sparse.issparse(features)
        feat_csc = features.tocsc(copy=False) if is_sp else np.asarray(features, dtype=np.float64)

        # Diagonal correction if graph contains self-loops
        diag_w = self.matrix.diagonal()
        e_g = float(diag_w.sum())
        # Exact Var(z^T W z) for i.i.d. N(0,1) z: tr((W + W^T)^2) / 2 = S1 (off-diag) + 2*sum(w_ii^2)
        # Note: S1 = 0.5 * sum_{i,j} (w_ij + w_ji)^2 = sum_{i!=j}(w_ij^2 + w_ij w_ji) + 2*sum_i w_ii^2
        # which is identically 0.5 * tr((W + W^T)^2) = Var(z^T W z)!
        sd_g = float(np.sqrt(self.s1))

        g_vals = np.full(p, np.nan, dtype=np.float64)
        c_vals = np.full(p, np.nan, dtype=np.float64)
        z_vals = np.full(p, np.nan, dtype=np.float64)
        p_vals = np.full(p, np.nan, dtype=np.float64)

        for start in range(0, p, block_size):
            end = min(start + block_size, p)
            part = feat_csc[:, start:end]
            x = (part.toarray().astype(np.float64, copy=False) if is_sp
                 else np.array(part, dtype=np.float64, copy=True))
            if not np.isfinite(x).all():
                raise ValueError("features must be finite")
            constant = np.ptp(x, axis=0) == 0
            if feature_means is not None:
                mu = np.asarray(feature_means[start:end], dtype=np.float64)
                # Convert sample variance (ddof=1) to population std for exact unit-norm z
                sd = np.sqrt(np.asarray(feature_variances[start:end], dtype=np.float64) * ((n - 1.0) / n))
            else:
                mu = x.mean(axis=0)
                sd = x.std(axis=0, ddof=0)

            valid = (sd > 0.0) & (~constant)
            if not np.any(valid):
                continue

            z = (x[:, valid] - mu[valid][None, :]) / sd[valid][None, :]
            wz = self.matrix @ z
            g = np.einsum("ij,ij->j", z, wz)

            c_stat = (g - e_g) / self.s0
            z_stat = (g - e_g) / sd_g if sd_g > 0 else np.full_like(g, np.nan)
            # One-sided upper-tail p-value (positive autocorrelation)
            p_stat = 0.5 * erfc(z_stat / np.sqrt(2.0))

            idx_valid = np.flatnonzero(valid) + start
            g_vals[idx_valid] = g
            c_vals[idx_valid] = c_stat
            z_vals[idx_valid] = z_stat
            p_vals[idx_valid] = p_stat

        return {"G": g_vals, "C": c_vals, "Z": z_vals, "p_value": p_vals}


def morans_i_reference(features: np.ndarray, indices: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """Direct per-feature edge-sum Moran's I reference for exactness tests."""
    indices, weights = _validate_neighbors(indices, weights)
    x = np.asarray(features, dtype=np.float64)
    n, p = x.shape
    s0 = float(weights.sum())
    out = np.full(p, np.nan, dtype=np.float64)
    for j in range(p):
        col = x[:, j] - x[:, j].mean()
        denom = float(np.dot(col, col))
        if denom == 0.0:
            continue
        num = float(np.sum(weights * (col[:, None] * col[indices])))
        out[j] = (n / s0) * (num / denom)
    return out


def hotspot_reference(features: np.ndarray, indices: np.ndarray, weights: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Direct per-feature edge-sum Hotspot G and C reference for exactness tests."""
    indices, weights = _validate_neighbors(indices, weights)
    x = np.asarray(features, dtype=np.float64)
    n, p = x.shape
    s0 = float(weights.sum())
    g_out = np.full(p, np.nan, dtype=np.float64)
    c_out = np.full(p, np.nan, dtype=np.float64)
    diag_sum = float(np.sum(weights[indices == np.arange(n)[:, None]]))
    for j in range(p):
        sd = float(x[:, j].std(ddof=0))
        if sd == 0.0:
            continue
        z = (x[:, j] - x[:, j].mean()) / sd
        g = float(np.sum(weights * (z[:, None] * z[indices])))
        g_out[j] = g
        c_out[j] = (g - diag_sum) / s0
    return g_out, c_out
