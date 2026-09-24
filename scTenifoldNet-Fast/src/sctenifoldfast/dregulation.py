"""Differential regulation on aligned manifolds (scTenifoldNet 1.4).

After manifold alignment, 1.4 takes Euclidean distances between each
gene's X and Y embeddings, picks a Box–Cox power with MASS::boxcox on
the grid ``seq(-2, 2, length.out=1000)`` excluding 0, then reports
z-scores, ``FC = d² / mean(d²)``, and chi-square / BH p-values.

The loop over genes is replaced by a single vectorized distance. The
Box–Cox profile likelihood matches MASS (geometric-mean scaling).

Distances below ``1e-12`` are replaced by that floor before the power
that produces Z. Fold change and chi-square p-values keep the raw
distances. The floor is the gap between a one-ulp manifold residual and
distances the alignment treats as geometry.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.stats import chi2

# ``manifoldAlignment`` drops eigenvalues ≤ 1e-8. Paired embedding rows for a
# gene that is all zeros in both networks still differ by about one ulp
# (~1e-16), and independent eigensolvers do not share that ulp. Official
# ``dRegulation`` then evaluates ``d^λ`` with λ near 0.1, which maps 1e-16 to
# about 0.03 and moves every z-score through the mean and sd. 1e-12 is above
# that residual and below distances this pipeline treats as geometry (the
# reproduced non-null distances start near 1e-4).
SOLVER_DISTANCE_FLOOR = 1e-12


@dataclass(frozen=True)
class DRegulationResult:
    gene: np.ndarray
    distance: np.ndarray
    z: np.ndarray
    fc: np.ndarray
    p_value: np.ndarray
    p_adj: np.ndarray
    lambda_boxcox: float | None


def boxcox_lambda_mass(
    y: np.ndarray,
    *,
    n_grid: int = 1000,
    lo: float = -2.0,
    hi: float = 2.0,
) -> float | None:
    """MASS::boxcox profile MLE on a fixed lambda grid (exclude 0)."""
    values = np.asarray(y, dtype=np.float64)
    if values.size < 2 or np.any(values <= 0.0) or not np.all(np.isfinite(values)):
        return None
    grid = np.linspace(lo, hi, int(n_grid), dtype=np.float64)
    grid = grid[grid != 0.0]
    log_y = np.log(values)
    gm = float(np.exp(np.mean(log_y)))
    n = values.size
    # Same MASS grid arithmetic as the 0.3.0 Python loop, broadcast on λ.
    # argmax matches the old strict-`>` first-max on unique linspace knots.
    powered = np.power(values[:, None], grid[None, :])
    transformed = (powered - 1.0) / grid[None, :]
    transformed = transformed / (gm ** (grid[None, :] - 1.0))
    centered = transformed - transformed.mean(axis=0)
    rss = np.sum(centered * centered, axis=0)
    valid = (rss > 0.0) & np.isfinite(rss)
    loglik = np.full(grid.shape, -np.inf, dtype=np.float64)
    loglik[valid] = -0.5 * n * np.log(rss[valid] / n)
    if not np.any(np.isfinite(loglik)):
        return None
    return float(grid[int(np.argmax(loglik))])


def censor_solver_distances(
    distance: np.ndarray,
    floor: float = SOLVER_DISTANCE_FLOOR,
) -> np.ndarray:
    """Replace eigensolver residuals with one shared positive token.

    Entries below ``floor`` become ``floor`` only when some other distance
    stays at or above it. An all-residual vector is left unchanged so the
    scale is not forced to zero. Fold-change and chi-square p-values keep
    the raw distances; only the Box–Cox z-score uses this vector.
    """
    out = np.array(np.asarray(distance, dtype=np.float64), copy=True)
    if out.ndim != 1:
        raise ValueError("distance must be one-dimensional")
    below = out < float(floor)
    if np.any(below) and np.any(~below):
        out[below] = float(floor)
    return out


def _power_transform(distance: np.ndarray, lam: float | None) -> np.ndarray:
    if lam is None:
        return np.array(distance, dtype=np.float64, copy=True)
    if lam < 0.0:
        return 1.0 / np.power(distance, lam)
    return np.power(distance, lam)


def z_from_distances(distance: np.ndarray) -> np.ndarray:
    """Official z-score after :func:`censor_solver_distances`."""
    scored = censor_solver_distances(distance)
    transformed = _power_transform(scored, boxcox_lambda_mass(scored))
    std = float(transformed.std(ddof=1))
    if not np.isfinite(std) or std == 0.0:
        raise ValueError("Box–Cox scale is zero")
    return (transformed - transformed.mean()) / std


def _bh_adjust(p_values: np.ndarray) -> np.ndarray:
    """R ``p.adjust(..., method='fdr')`` (Benjamini–Hochberg)."""
    p = np.asarray(p_values, dtype=np.float64)
    n = p.size
    order = np.argsort(p)
    ranked = p[order]
    adj = ranked * n / np.arange(1, n + 1, dtype=np.float64)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty_like(adj)
    out[order] = adj
    return out


def d_regulation(
    manifold_output: np.ndarray,
    *,
    row_names: np.ndarray | None = None,
) -> DRegulationResult:
    """Match ``scTenifoldNet::dRegulation`` on a ``2n × d`` embedding."""
    coords = np.asarray(manifold_output, dtype=np.float64)
    if coords.ndim != 2 or coords.shape[0] % 2 != 0:
        raise ValueError("manifold_output must have an even number of rows")
    n_genes = coords.shape[0] // 2
    if row_names is None:
        genes = np.array([f"g{i}" for i in range(n_genes)], dtype=object)
    else:
        names = [str(name) for name in np.asarray(row_names)]
        if len(names) != 2 * n_genes:
            raise ValueError("row_names must have 2 n entries")
        x_genes = [name[2:] if name.startswith("X_") else name for name in names[:n_genes]]
        y_genes = [name[2:] if name.startswith("Y_") else name for name in names[n_genes:]]
        if x_genes != y_genes:
            raise ValueError(
                "Genes are not ordered as expected. "
                "X_ genes should be followed by Y_ genes in the same order"
            )
        genes = np.asarray(x_genes, dtype=object)

    delta = coords[:n_genes] - coords[n_genes:]
    distance = np.sqrt(np.sum(delta * delta, axis=1))
    # Z uses the censored distances. FC and p-values stay on the raw
    # Euclidean distances, which already match R inside 1e-10.
    scored = censor_solver_distances(distance)
    lam = boxcox_lambda_mass(scored)
    transformed = _power_transform(scored, lam)
    z = (transformed - transformed.mean()) / transformed.std(ddof=1)
    expected = float(np.mean(distance * distance))
    fc = (distance * distance) / expected
    p_value = chi2.sf(fc, df=1)
    p_adj = _bh_adjust(p_value)
    order = np.argsort(p_value, kind="mergesort")
    return DRegulationResult(
        gene=genes[order],
        distance=distance[order],
        z=z[order],
        fc=fc[order],
        p_value=p_value[order],
        p_adj=p_adj[order],
        lambda_boxcox=lam,
    )
