"""Knockout-oriented manifold alignment with a cached structured matvec.

``sctenifoldfast.manifold_alignment`` already exposes a structured ARPACK
path, but each matvec recomputes ``X.sum(0)`` and ``Y.sum(0)``. Those are
exact invariants of the joint Laplacian, so caching them yields the same
operator with far less traffic. For the Knk default ``d=2`` this dominates
the post-tensor wall time on mid-size gene sets.
"""

from __future__ import annotations

from typing import Literal

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigs, eigsh

from sctenifoldfast.manifold import (
    _select_vectors,
    _is_symmetric_pair,
    correspondence_weight,
    manifold_alignment as _net_manifold_alignment,
)

ManifoldBackend = Literal["auto", "structured", "dense", "net"]


def _as_square(network, gene_names) -> tuple[np.ndarray, np.ndarray]:
    array = np.asarray(network, dtype=np.float64)
    if array.ndim != 2 or array.shape[0] != array.shape[1]:
        raise ValueError("network must be a square gene × gene matrix")
    if gene_names is not None:
        names = np.asarray(gene_names)
    else:
        names = np.array([f"g{i}" for i in range(array.shape[0])], dtype=object)
    if names.shape[0] != array.shape[0]:
        raise ValueError("gene_names length must match the network")
    return array, names


def _eigs_structured_cached(
    x: np.ndarray, y: np.ndarray, k: int
) -> tuple[np.ndarray, np.ndarray]:
    n = x.shape[0]
    mu = correspondence_weight(x, y)
    # Cache the exact degree contributions once; the Net matvec rebuilds them.
    scale_x = x.sum(axis=0) + n + mu
    scale_y = y.sum(axis=0) + n + mu

    def matvec(z: np.ndarray) -> np.ndarray:
        vector = np.asarray(z, dtype=np.float64)
        u = vector[:n]
        v = vector[n:]
        out_x = scale_x * u - x @ u - float(u.sum()) - mu * v
        out_y = scale_y * v - y @ v - float(v.sum()) - mu * u
        return np.concatenate([out_x, out_y])

    operator = LinearOperator((2 * n, 2 * n), matvec=matvec, dtype=np.float64)
    k = min(int(k), 2 * n - 2)
    ncv = min(2 * n - 1, max(2 * k + 20, 40))
    if _is_symmetric_pair(x, y):
        values, vectors = eigsh(
            operator, k=k, which="SA", ncv=ncv, tol=1e-12, maxiter=8000
        )
        return values, vectors
    values, vectors = eigs(
        operator, k=k, which="SR", ncv=ncv, tol=1e-12, maxiter=8000
    )
    return np.real(values), np.real(vectors)


def manifold_alignment_knk(
    x,
    y,
    *,
    d: int = 2,
    x_genes=None,
    y_genes=None,
    backend: ManifoldBackend = "auto",
) -> tuple[np.ndarray, dict]:
    """Manifold alignment tuned for Knk's small ``d`` and repeated KO calls.

    ``backend='net'`` delegates to scTenifoldNet-Fast unchanged. ``auto``
    prefers the cached structured operator once ``n >= 64``; denser LAPACK
    remains available for tiny graphs and golden comparisons.
    """
    requested = str(backend).lower()
    if requested == "net":
        return _net_manifold_alignment(
            x, y, d=d, x_genes=x_genes, y_genes=y_genes, backend="auto"
        )
    if requested == "dense":
        return _net_manifold_alignment(
            x, y, d=d, x_genes=x_genes, y_genes=y_genes, backend="dense"
        )

    x_arr, x_names = _as_square(x, None if x_genes is None else np.asarray(x_genes))
    y_arr, y_names = _as_square(y, None if y_genes is None else np.asarray(y_genes))
    x_lookup = {str(name): i for i, name in enumerate(x_names)}
    shared = [str(name) for name in x_names if str(name) in {str(g) for g in y_names}]
    if not shared:
        raise ValueError("X and Y have no shared gene names")
    y_lookup = {str(name): i for i, name in enumerate(y_names)}
    x_idx = np.array([x_lookup[g] for g in shared], dtype=int)
    y_idx = np.array([y_lookup[g] for g in shared], dtype=int)
    x_sub = np.ascontiguousarray(x_arr[np.ix_(x_idx, x_idx)], dtype=np.float64)
    y_sub = np.ascontiguousarray(y_arr[np.ix_(y_idx, y_idx)], dtype=np.float64)
    n = x_sub.shape[0]
    if int(d) < 1:
        raise ValueError("d must be >= 1")
    if 2 * n <= int(d) + 1:
        raise ValueError(f"need more than {d} shared genes to embed {d} dimensions")

    if requested not in {"auto", "structured"}:
        raise ValueError("backend must be auto, structured, dense, or net")
    selected = requested
    if requested == "auto":
        # Cached structured beats dense well below the Net threshold (~250).
        selected = "dense" if n < 64 else "structured"
    if selected == "dense":
        return _net_manifold_alignment(
            x_sub,
            y_sub,
            d=d,
            x_genes=np.asarray(shared, dtype=object),
            y_genes=np.asarray(shared, dtype=object),
            backend="dense",
        )

    k = min(int(d) * 2, 2 * n - 2)
    values, vectors = _eigs_structured_cached(x_sub, y_sub, k)
    values, aligned = _select_vectors(values, vectors, int(d))
    row_names = [f"X_{g}" for g in shared] + [f"Y_{g}" for g in shared]
    info = {
        "backend": "structured_cached",
        "n_shared": n,
        "mu": correspondence_weight(x_sub, y_sub),
        "eigenvalues": values,
        "row_names": np.asarray(row_names, dtype=object),
        "col_names": np.array([f"NLMA {i + 1}" for i in range(int(d))], dtype=object),
        "shared_genes": np.asarray(shared, dtype=object),
    }
    return aligned, info
