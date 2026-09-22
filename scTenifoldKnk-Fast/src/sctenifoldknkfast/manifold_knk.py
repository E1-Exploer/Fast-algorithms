"""Knockout-oriented manifold alignment with shared WT statistics.

The general structured operator is shared with the Net formulation. The
Knk-specific path also uses the fact that KO differs in exactly one row,
so a batch can reuse WT statistics and read WT for both matrix products.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigs, eigsh

from sctenifoldfast.manifold import (
    _select_vectors,
    _is_symmetric_pair,
    manifold_alignment as _net_manifold_alignment,
)

ManifoldBackend = Literal["auto", "structured", "dense", "net"]


def _take_square(array: np.ndarray, indices: np.ndarray) -> np.ndarray:
    # Local to Knk: Net 0.3.1, the supported minimum, has no such helper.
    if np.array_equal(indices, np.arange(array.shape[0])):
        return np.ascontiguousarray(array)
    return np.ascontiguousarray(array[np.ix_(indices, indices)])


@dataclass(frozen=True)
class _ReferenceStats:
    columns: np.ndarray
    total: float
    symmetric: bool


@dataclass(frozen=True)
class _KnockoutReference:
    stats: _ReferenceStats
    names: np.ndarray
    indices: dict[str, int]


def _reference_stats(x: np.ndarray) -> _ReferenceStats:
    return _ReferenceStats(
        columns=x.sum(axis=0),
        total=float(x.sum()),
        symmetric=_is_symmetric_pair(x, x),
    )


def _prepare_knockout_reference(x, names, backend) -> _KnockoutReference | None:
    """Prepare once for a single call or a multi-KO batch; never cache globally."""
    requested = str(backend).lower()
    if requested != "structured" and not (requested == "auto" and len(names) >= 64):
        return None
    strings = [str(name) for name in names]
    indices = {name: i for i, name in enumerate(strings)}
    # Preserve the generic intersection semantics for duplicate names.
    if len(indices) != len(strings):
        return None
    return _KnockoutReference(_reference_stats(x), np.asarray(strings, dtype=object), indices)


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


def _structured_operator(
    x: np.ndarray,
    y: np.ndarray | None,
    *,
    reference: _ReferenceStats | None = None,
    knockout_row: int | None = None,
) -> tuple[LinearOperator, float, bool]:
    n = x.shape[0]
    stats = _reference_stats(x) if reference is None else reference
    if knockout_row is None:
        if y is None:
            raise ValueError("a second network is required without a knockout row")
        columns_y = y.sum(axis=0)
        total_y = float(y.sum())
        symmetric = stats.symmetric and _is_symmetric_pair(y, y)
    else:
        # KO = WT - e_i WT[i,:]. Only O(n) preparation per knockout.
        row = x[knockout_row]
        columns_y = stats.columns - row
        total_y = stats.total - float(row.sum())
        column = x[:, knockout_row]
        symmetric = stats.symmetric and bool(
            np.all(np.abs(column[:knockout_row]) <= 1e-12)
            and np.all(np.abs(column[knockout_row + 1:]) <= 1e-12)
        )
    # sum(X + 1) = sum(X) + n²: avoid temporary shifted n × n arrays.
    mu = float(0.9 * (stats.total + total_y + 2.0 * n * n) / (2.0 * n))
    scale_x = stats.columns + n + mu
    scale_y = columns_y + n + mu

    def matvec(z: np.ndarray) -> np.ndarray:
        vector = np.asarray(z, dtype=np.float64)
        u = vector[:n]
        v = vector[n:]
        out_x = scale_x * u - x @ u - float(u.sum()) - mu * v
        if knockout_row is None:
            yv = y @ v
        else:
            yv = x @ v
            yv[knockout_row] = 0.0
        out_y = scale_y * v - yv - float(v.sum()) - mu * u
        return np.concatenate([out_x, out_y])

    operator = LinearOperator((2 * n, 2 * n), matvec=matvec, dtype=np.float64)
    return operator, mu, symmetric


def _eigs_structured_cached(
    x: np.ndarray,
    y: np.ndarray | None,
    k: int,
    *,
    reference: _ReferenceStats | None = None,
    knockout_row: int | None = None,
) -> tuple[np.ndarray, np.ndarray, float]:
    n = x.shape[0]
    operator, mu, symmetric = _structured_operator(
        x, y, reference=reference, knockout_row=knockout_row
    )
    k = min(int(k), 2 * n - 2)
    ncv = min(2 * n - 1, max(2 * k + 20, 40))
    if symmetric:
        values, vectors = eigsh(
            operator, k=k, which="SA", ncv=ncv, tol=1e-12, maxiter=8000
        )
        return values, vectors, mu
    values, vectors = eigs(
        operator, k=k, which="SR", ncv=ncv, tol=1e-12, maxiter=8000
    )
    return np.real(values), np.real(vectors), mu


def _aligned_result(x, y, names, d, *, reference=None, knockout_row=None):
    n = x.shape[0]
    if int(d) < 1:
        raise ValueError("d must be >= 1")
    if 2 * n <= int(d) + 1:
        raise ValueError(f"need more than {d} shared genes to embed {d} dimensions")
    k = min(int(d) * 2, 2 * n - 2)
    values, vectors, mu = _eigs_structured_cached(
        x, y, k, reference=reference, knockout_row=knockout_row
    )
    values, aligned = _select_vectors(values, vectors, int(d))
    row_names = [f"X_{g}" for g in names] + [f"Y_{g}" for g in names]
    return aligned, {
        "backend": "structured_cached",
        "n_shared": n,
        "mu": mu,
        "eigenvalues": values,
        "row_names": np.asarray(row_names, dtype=object),
        "col_names": np.array([f"NLMA {i + 1}" for i in range(int(d))], dtype=object),
        "shared_genes": np.asarray(names, dtype=object),
    }


def _align_knockout(x, y, gene, reference, *, d):
    """Internal row-KO path; y may be omitted when no KO output is needed."""
    return _aligned_result(
        x, y, reference.names, d,
        reference=reference.stats, knockout_row=reference.indices[str(gene)],
    )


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
    y_name_set = {str(g) for g in y_names}
    shared = [str(name) for name in x_names if str(name) in y_name_set]
    if not shared:
        raise ValueError("X and Y have no shared gene names")
    y_lookup = {str(name): i for i, name in enumerate(y_names)}
    x_idx = np.array([x_lookup[g] for g in shared], dtype=int)
    y_idx = np.array([y_lookup[g] for g in shared], dtype=int)
    x_sub = _take_square(x_arr, x_idx)
    y_sub = _take_square(y_arr, y_idx)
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

    return _aligned_result(x_sub, y_sub, shared, d)
