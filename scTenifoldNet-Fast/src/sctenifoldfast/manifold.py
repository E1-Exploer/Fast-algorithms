"""Nonlinear manifold alignment matching scTenifoldNet 1.4.

The original ``manifoldAlignment`` builds a dense ``2n × 2n`` joint
Laplacian because it first writes ``W_X = X + 1`` (and the same for Y).
That densifies every block even when the input networks are sparse, then
calls ``RSpectra::eigs(W, 2d, "SR")``.

The same operator is

    L [u; v] = [
        (colsum(X) + n + μ) ⊙ u − X u − 1ᵀu − μ v
        (colsum(Y) + n + μ) ⊙ v − Y v − 1ᵀv − μ u
    ]

with ``μ = 0.9 (sum(X+1) + sum(Y+1)) / (2n)``. A structured matvec is
``O(nnz(X)+nnz(Y)+n)`` and never stores ``4 n²`` entries. Eigenpairs of
this operator are the same as those of the dense Laplacian.
"""

from __future__ import annotations

from typing import Literal

import numpy as np
from scipy.linalg import eig as dense_eig
from scipy.sparse.linalg import LinearOperator, eigs, eigsh

from .utils import _take_square

ManifoldBackend = Literal["auto", "structured", "dense"]


def _as_square(network, gene_names: np.ndarray | None) -> tuple[np.ndarray, np.ndarray]:
    array = np.asarray(network, dtype=np.float64)
    if array.ndim != 2 or array.shape[0] != array.shape[1]:
        raise ValueError("network must be a square gene × gene matrix")
    if gene_names is not None:
        names = np.asarray(gene_names)
    elif getattr(network, "index", None) is not None:
        names = np.asarray(network.index)
    else:
        names = np.array([f"g{i}" for i in range(array.shape[0])], dtype=object)
    if names.shape[0] != array.shape[0]:
        raise ValueError("gene_names length must match the network")
    return array, names


def correspondence_weight(x: np.ndarray, y: np.ndarray) -> float:
    n = x.shape[0]
    return float(0.9 * (np.sum(x + 1.0) + np.sum(y + 1.0)) / (2.0 * n))


def joint_laplacian_dense(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, float]:
    """Materialize the 1.4 joint Laplacian (reference / tiny graphs)."""
    n = x.shape[0]
    mu = correspondence_weight(x, y)
    w = np.zeros((2 * n, 2 * n), dtype=np.float64)
    w[:n, :n] = x + 1.0
    w[n:, n:] = y + 1.0
    idx = np.arange(n)
    w[idx, idx + n] = mu
    w[idx + n, idx] = mu
    np.fill_diagonal(w, 0.0)
    degree = w.sum(axis=0)
    np.fill_diagonal(w, degree)
    laplacian = -w
    np.fill_diagonal(laplacian, -np.diag(laplacian))
    return laplacian, mu


def joint_laplacian_matvec(
    z: np.ndarray,
    x: np.ndarray,
    y: np.ndarray,
    mu: float,
    *,
    scale_x: np.ndarray | None = None,
    scale_y: np.ndarray | None = None,
) -> np.ndarray:
    """Apply the 1.4 joint Laplacian without forming ``2n × 2n``.

    ``scale_x`` / ``scale_y`` may supply the precomputed vectors
    ``X.sum(0) + n + μ`` and ``Y.sum(0) + n + μ``. ARPACK calls this
    operator many times; those degree terms are invariants of ``X,Y,μ``.
    """
    n = x.shape[0]
    u = z[:n]
    v = z[n:]
    if scale_x is None:
        scale_x = x.sum(axis=0) + n + mu
    if scale_y is None:
        scale_y = y.sum(axis=0) + n + mu
    out_x = scale_x * u - x @ u - float(u.sum()) - mu * v
    out_y = scale_y * v - y @ v - float(v.sum()) - mu * u
    return np.concatenate([out_x, out_y])


def _structured_operator(x: np.ndarray, y: np.ndarray, mu: float) -> LinearOperator:
    n = x.shape[0]
    # Cache exact degree contributions once per operator lifetime.
    scale_x = x.sum(axis=0) + n + mu
    scale_y = y.sum(axis=0) + n + mu

    def matvec(z: np.ndarray) -> np.ndarray:
        return joint_laplacian_matvec(
            np.asarray(z, dtype=np.float64),
            x,
            y,
            mu,
            scale_x=scale_x,
            scale_y=scale_y,
        )

    return LinearOperator((2 * n, 2 * n), matvec=matvec, dtype=np.float64)


def _select_vectors(
    values: np.ndarray,
    vectors: np.ndarray,
    d: int,
) -> tuple[np.ndarray, np.ndarray]:
    # scTenifoldNet 1.4: Re(values/vectors), sort, drop λ ≤ 1e-8, take d.
    # Complex conjugate pairs therefore become two copies of Re(v); the
    # phase of v is solver-dependent (documented in OPTIMIZATION_REPORT).
    values = np.real(values)
    vectors = np.real(vectors)
    norms = np.linalg.norm(vectors, axis=0)
    norms = np.where(norms == 0.0, 1.0, norms)
    vectors = vectors / norms
    order = np.argsort(values)
    values = values[order]
    vectors = vectors[:, order]
    keep = values > 1e-8
    vectors = vectors[:, keep]
    values = values[keep]
    if vectors.shape[1] < d:
        raise RuntimeError(
            f"only {vectors.shape[1]} Laplacian modes above 1e-8; requested d={d}"
        )
    return values[:d], vectors[:, :d]


def _is_symmetric_pair(x: np.ndarray, y: np.ndarray, tol: float = 1e-12) -> bool:
    for matrix in (x, y):
        for start in range(0, matrix.shape[0], 256):
            block = matrix[start:start + 256] - matrix.T[start:start + 256]
            if not np.all(np.abs(block) <= tol):
                return False
    return True


def _eigs_structured(x: np.ndarray, y: np.ndarray, k: int) -> tuple[np.ndarray, np.ndarray]:
    mu = correspondence_weight(x, y)
    operator = _structured_operator(x, y, mu)
    k = min(int(k), 2 * x.shape[0] - 2)
    ncv = min(2 * x.shape[0] - 1, max(2 * k + 20, 40))
    # 1.4 uses RSpectra::eigs(..., "SR") because X+1 need not be symmetric.
    # When both blocks are symmetric the joint operator is Hermitian and the
    # cheaper Lanczos path is exact.
    if _is_symmetric_pair(x, y):
        values, vectors = eigsh(
            operator, k=k, which="SA", ncv=ncv, tol=1e-12, maxiter=8000
        )
        return values, vectors
    values, vectors = eigs(
        operator, k=k, which="SR", ncv=ncv, tol=1e-12, maxiter=8000
    )
    return np.real(values), np.real(vectors)


def _eigs_dense(x: np.ndarray, y: np.ndarray, k: int) -> tuple[np.ndarray, np.ndarray]:
    laplacian, _mu = joint_laplacian_dense(x, y)
    k = min(int(k), laplacian.shape[0])
    if _is_symmetric_pair(x, y):
        values, vectors = np.linalg.eigh(laplacian)
        return values[:k], vectors[:, :k]
    values, vectors = dense_eig(laplacian, right=True)
    values = np.real(values)
    vectors = np.real(vectors)
    order = np.argsort(values)
    return values[order][:k], vectors[:, order][:, :k]


def manifold_alignment(
    x,
    y,
    *,
    d: int = 30,
    x_genes=None,
    y_genes=None,
    backend: ManifoldBackend = "auto",
) -> tuple[np.ndarray, dict]:
    """Align two gene networks. Returns ``(2n × d)`` coordinates and info.

    Row order matches 1.4: ``X_<gene>`` then ``Y_<gene>`` for shared genes
    in ``intersect`` order (X names first, then the same genes in Y).
    """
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

    requested = str(backend).lower()
    if requested not in {"auto", "structured", "dense"}:
        raise ValueError("backend must be auto, structured, or dense")
    selected = requested
    if requested == "auto":
        # With cached degree terms, structured ARPACK beats dense LAPACK
        # well below the old n≈250 crossover (kept for tiny graphs).
        selected = "dense" if n < 64 else "structured"

    k = min(int(d) * 2, 2 * n - 2)
    if selected == "dense":
        values, vectors = _eigs_dense(x_sub, y_sub, k)
    else:
        values, vectors = _eigs_structured(x_sub, y_sub, k)
    values, aligned = _select_vectors(values, vectors, int(d))
    row_names = [f"X_{g}" for g in shared] + [f"Y_{g}" for g in shared]
    info = {
        "backend": selected,
        "n_shared": n,
        "mu": correspondence_weight(x_sub, y_sub),
        "eigenvalues": values,
        "row_names": np.asarray(row_names, dtype=object),
        "col_names": np.array([f"NLMA {i + 1}" for i in range(int(d))], dtype=object),
        "shared_genes": np.asarray(shared, dtype=object),
    }
    return aligned, info
