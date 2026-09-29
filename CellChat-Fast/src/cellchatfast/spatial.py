"""Spatial kernels matching CellChat 2.2 ``P.spatial``.

Given a region-distance matrix ``d`` (already in physical units):

    d ← d * scale.distance
    diag(d) ← NaN
    P ← 1/d ;  P[isnan(d)] ← 0 ;  diag(P) ← max(P)

``computeRegionDistance`` does Annoy 1-NN inside a sample × i × j
loop. Exact 1-NN is ``min_b ||x_a − y_b||`` per cell in cluster i,
which is a GEMM-friendly pairwise reduction and is the same estimator
when Annoy does not approximate (k = 1, small n).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def cell_distance(
    coordinates: np.ndarray,
    *,
    ratio: float | None = None,
    interaction_range: float | None = None,
    tol: float | None = None,
) -> np.ndarray:
    """Pairwise Euclidean distances (``collapse::fdist``)."""
    coords = np.asarray(coordinates, dtype=np.float64)
    if coords.ndim != 2 or coords.shape[1] != 2:
        raise ValueError("coordinates must be an n × 2 matrix")
    delta = coords[:, None, :] - coords[None, :, :]
    dist = np.sqrt(np.sum(delta * delta, axis=-1))
    if ratio is not None:
        dist = dist * float(ratio)
    if interaction_range is not None and tol is not None:
        dist = dist.copy()
        dist[dist > (float(interaction_range) + float(tol))] = np.nan
    return dist


def spatial_kernel(
    distance: np.ndarray,
    *,
    scale_distance: float = 0.01,
    distance_use: bool = True,
    adj_contact: np.ndarray | None = None,
) -> np.ndarray:
    """Build ``P.spatial`` from a cluster-level distance matrix."""
    d = np.array(distance, dtype=np.float64, copy=True)
    n = d.shape[0]
    if not distance_use:
        p = np.ones((n, n), dtype=np.float64)
        p[np.isnan(d)] = 0.0
        if adj_contact is not None:
            p = p * np.asarray(adj_contact, dtype=np.float64)
        return p
    d = d * float(scale_distance)
    np.fill_diagonal(d, np.nan)
    finite = d[np.isfinite(d)]
    if finite.size and float(np.min(finite)) < 1.0:
        raise ValueError(
            "scaled distances have min < 1; increase scale_distance "
            f"(suggested slightly below {1.0 / float(np.min(finite)):.2f})"
        )
    p = np.zeros_like(d)
    ok = np.isfinite(d)
    p[ok] = 1.0 / d[ok]
    if np.any(p > 0):
        np.fill_diagonal(p, float(np.max(p)))
    else:
        np.fill_diagonal(p, 0.0)
    if adj_contact is not None:
        p = p * np.asarray(adj_contact, dtype=np.float64)
    return p


def _trimmed_mean(values: np.ndarray, trim: float = 0.1) -> float:
    x = np.asarray(values, dtype=np.float64)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return float("nan")
    if trim <= 0:
        return float(np.mean(x))
    return _mean_trim(x, trim)


def _mean_trim(x: np.ndarray, trim: float) -> float:
    y = np.sort(x)
    k = int(np.floor(trim * y.size))
    if 2 * k >= y.size:
        return float(np.median(y))
    return float(np.mean(y[k : y.size - k]))


@dataclass(frozen=True)
class RegionDistance:
    d_spatial: np.ndarray
    adj_contact: np.ndarray
    adj_spatial: np.ndarray


def region_distance(
    coordinates: np.ndarray,
    group: np.ndarray,
    *,
    interaction_range: float = 250.0,
    ratio: float = 1.0,
    tol: float = 0.0,
    k_min: int = 10,
    contact_range: float | None = None,
    do_symmetric: bool = True,
) -> RegionDistance:
    """Exact 1-NN version of ``computeRegionDistance`` (single sample).

    For each ordered cluster pair (i, j), every cell in i takes its
    nearest neighbor in j. That replaces Annoy ``queryKNN(..., k=1)``.
    """
    coords = np.asarray(coordinates, dtype=np.float64)
    labels = np.asarray(group)
    names, inverse = np.unique(labels, return_inverse=True)
    n_c = names.size
    d_mat = np.full((n_c, n_c), np.nan, dtype=np.float64)
    adj_s = np.zeros((n_c, n_c), dtype=np.float64)
    adj_c = np.zeros((n_c, n_c), dtype=np.float64)
    contact = 10000.0 if contact_range is None else float(contact_range)
    buckets = [np.flatnonzero(inverse == c) for c in range(n_c)]
    for i in range(n_c):
        src = coords[buckets[i]]
        if src.size == 0:
            continue
        for j in range(n_c):
            dst = coords[buckets[j]]
            if dst.size == 0:
                continue
            delta = src[:, None, :] - dst[None, :, :]
            dist = np.sqrt(np.sum(delta * delta, axis=-1)) * float(ratio)
            nn = np.min(dist, axis=1)
            nn_idx = np.argmin(dist, axis=1)
            in_range = nn - float(interaction_range) < float(tol)
            in_contact = nn - contact < float(tol)
            adj_s[i, j] = float(np.unique(nn_idx[in_range]).size >= int(k_min))
            adj_c[i, j] = float(np.unique(nn_idx[in_contact]).size >= int(k_min))
            d_mat[i, j] = _trimmed_mean(nn, 0.1)
    if do_symmetric:
        adj_s = adj_s * adj_s.T
        adj_c = adj_c * adj_c.T
    d_mat = 0.5 * (d_mat + d_mat.T)
    adj_s = (adj_s > 0).astype(np.float64)
    adj_c = (adj_c > 0).astype(np.float64)
    d_out = d_mat.copy()
    d_out[adj_s == 0] = np.nan
    return RegionDistance(d_spatial=d_out, adj_contact=adj_c, adj_spatial=adj_s)
