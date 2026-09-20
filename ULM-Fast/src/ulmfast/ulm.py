"""decoupler univariate linear model (Badia-i-Mompel et al. 2022).

Official Φ (``decoupler.mt._ulm._func_ulm``):

* For each observation (cell/sample) and each source (TF/pathway), fit
  ``y_i = β0 + β1 x_i + ε`` over genes, where ``y`` is the observation
  and ``x`` is the source weight vector.
* Enrichment score = t-value of ``β1``.
* ``r = cor(adj, mat.T)`` then
  ``t = r * sqrt(df / ((1-r+ε)(1+r+ε)))`` with ``ε = 2.2e-16``,
  ``df = n_genes - 2``.
* Two-sided p = ``2 * t.sf(|t|, df)``.

Operators: **A** covariance as GEMM; **B** correlation / t is sufficient
(no per-source Python loop); **D** the design ``adj`` is shared across
observations.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.stats import t as student_t

_EPS = 2.2e-16


def _cov(A: np.ndarray, b: np.ndarray) -> np.ndarray:
    """decoupler ``_cov(A, b)``: ``((b − mean)ᵀ (A − mean)) / (n − 1)``."""
    return np.dot(b.T - b.mean(), A - A.mean(axis=0)) / (b.shape[0] - 1)


def _cor(A: np.ndarray, b: np.ndarray) -> np.ndarray:
    cov = _cov(A, b)
    ssd = np.std(A, axis=0, ddof=1) * np.std(b, axis=0, ddof=1).reshape(-1, 1)
    return cov / ssd


def _tval(r: np.ndarray, df: float) -> np.ndarray:
    return r * np.sqrt(df / ((1.0 - r + _EPS) * (1.0 + r + _EPS)))


@dataclass(frozen=True)
class ULMResult:
    tvalue: np.ndarray
    pvalue: np.ndarray
    correlation: np.ndarray
    df: int


def ulm(
    mat: np.ndarray,
    adj: np.ndarray,
    *,
    tval: bool = True,
) -> ULMResult:
    """decoupler ULM.

    Parameters
    ----------
    mat
        Observations × genes.
    adj
        Genes × sources (weights; 0 = not a member).
    tval
        If True (default), ``tvalue`` is the slope t-statistic. If False it
        is the slope coefficient ``r * sd(y) / sd(x)``.
    """
    mat = np.asarray(mat, dtype=np.float64)
    adj = np.asarray(adj, dtype=np.float64)
    if mat.ndim != 2 or adj.ndim != 2:
        raise ValueError("mat and adj must be 2-d")
    if mat.shape[1] != adj.shape[0]:
        raise ValueError("mat genes != adj rows")
    n_var, n_src = adj.shape
    if n_var < 3:
        raise ValueError("need at least 3 genes")
    df = n_var - 2
    r = _cor(adj, mat.T)
    t = _tval(r, df)
    pv = student_t.sf(np.abs(t), df) * 2.0
    if tval:
        es = t
    else:
        es = r * (
            np.std(mat.T, ddof=1, axis=0).reshape(-1, 1) / np.std(adj, ddof=1, axis=0)
        )
    return ULMResult(tvalue=es, pvalue=pv, correlation=r, df=df)
