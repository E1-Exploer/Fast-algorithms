"""Vectorized NNDSVD matching R NMF 0.28, without a full SVD."""

from __future__ import annotations

import os
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy import sparse
from scipy.linalg import eigh
from scipy.linalg.blas import dsyrk

try:
    from threadpoolctl import threadpool_limits
except ImportError:  # pragma: no cover
    threadpool_limits = None
from contextlib import nullcontext

Densify = Literal["none", "average", "random"]
Backend = Literal["exact", "full", "approx"]
SvdMethod = Literal["truncated", "full"]


def randomized_svd(
    A: ArrayLike | sparse.spmatrix,
    k: int,
    *,
    n_oversamples: int = 10,
    n_iter: int = 2,
    rng: np.random.Generator | int | None = 0,
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Halko–Martinsson–Tropp randomized SVD (range finder + small SVD).

    Returns ``U, S, Vh`` with shapes ``(m, k)``, ``(k,)``, ``(k, n)``.
    Cost is ``O(m n (k + p) n_iter)`` instead of a full ``O(min(m n^2, n m^2))``
    LAPACK SVD. Works on dense arrays and SciPy sparse matrices without
    densifying ``A``.
    """
    if sparse.issparse(A):
        A_op = A.tocsr()
        m, n = A_op.shape
    else:
        A_op = np.asarray(A, dtype=np.float64)
        if A_op.ndim != 2:
            raise ValueError("A must be 2-D")
        m, n = A_op.shape
    if k < 1 or k > min(m, n):
        raise ValueError(f"k={k} must be in 1..min(m,n)={min(m, n)}")

    rng = np.random.default_rng(rng)
    p = min(k + n_oversamples, min(m, n))
    omega = rng.standard_normal((n, p))
    y = A_op @ omega
    q, _ = np.linalg.qr(y, mode="reduced")
    for _ in range(n_iter):
        q, _ = np.linalg.qr(A_op.T @ q, mode="reduced")
        q, _ = np.linalg.qr(A_op @ q, mode="reduced")
    b = q.T @ A_op
    if sparse.issparse(b):
        b = np.asarray(b.todense())
    ub, s, vh = np.linalg.svd(b, full_matrices=False)
    u = q @ ub
    return u[:, :k], s[:k].copy(), vh[:k, :].copy()


def nndsvd_blas_threads() -> int:
    """LAPACK/BLAS threads for Gram + eigh. Never a hardcoded 8."""
    raw = os.environ.get("NMFFAST_NUM_THREADS")
    if raw is not None and raw != "":
        try:
            host = int(raw)
        except (TypeError, ValueError):
            host = os.cpu_count() or 1
    else:
        host = os.cpu_count() or 1
    return max(1, int(host))


def _blas_ctx():
    n = nndsvd_blas_threads()
    if threadpool_limits is None:
        return nullcontext()
    return threadpool_limits(limits=n)


def _dense_gram(A: np.ndarray, *, transpose: bool) -> np.ndarray:
    """Only the lower triangle is consumed by eigh; no symmetry copy.

    A C-contiguous input has an F-contiguous transpose view, so neither
    common input layout needs a second full expression matrix for BLAS.
    """
    if A.flags.f_contiguous:
        operand, trans = A, int(transpose)
    elif A.flags.c_contiguous:
        operand, trans = A.T, int(not transpose)
    else:
        operand, trans = np.asfortranarray(A), int(transpose)
    return dsyrk(1.0, operand, trans=trans, lower=1)


def _gram_ata(A_op) -> np.ndarray:
    """Lower triangle of A.T @ A, in column-major storage for eigh."""
    if sparse.issparse(A_op):
        gram = A_op.T @ A_op
        return np.asarray(gram.toarray(order="F"), dtype=np.float64)
    return _dense_gram(A_op, transpose=True)


def _gram_aat(A_op) -> np.ndarray:
    """Lower triangle of A @ A.T, in column-major storage for eigh."""
    if sparse.issparse(A_op):
        gram = A_op @ A_op.T
        return np.asarray(gram.toarray(order="F"), dtype=np.float64)
    return _dense_gram(A_op, transpose=False)


def gram_svd(
    A: ArrayLike | sparse.spmatrix,
    k: int,
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Leading SVD through a Gram eigenproblem and Rayleigh--Ritz refinement.

    This is a deterministic, mathematically exact backend (up to floating
    point), not a randomized approximation. For a tall matrix it computes the
    top ``k`` eigenvectors of ``A.T @ A``; for a wide matrix it uses
    ``A @ A.T``. A thin QR and small SVD then restore orthonormal singular
    vectors without computing unused vectors.

    If the retained spectrum is numerically rank deficient, this function
    falls back to LAPACK SVD because normal equations square the condition
    number.
    """
    if sparse.issparse(A):
        A_op = A.tocsr().astype(np.float64, copy=False)
        m, n = A_op.shape
    else:
        A_op = np.asarray(A, dtype=np.float64)
        if A_op.ndim != 2:
            raise ValueError("A must be 2-D")
        m, n = A_op.shape
    q = min(m, n)
    if k < 1 or k > q:
        raise ValueError(f"k={k} must be in 1..min(m,n)={q}")

    with _blas_ctx():
        if m >= n:
            gram = _gram_ata(A_op)
            values, seed = eigh(
                gram,
                subset_by_index=[n - k, n - 1],
                driver="evr",
                lower=True,
                check_finite=False,
                overwrite_a=True,
            )
            values = values[::-1]
            seed = seed[:, ::-1]
            if values[-1] <= np.finfo(np.float64).eps * q * values[0]:
                return _full_svd(A_op, k)
            y = A_op @ seed
            q_left, _ = np.linalg.qr(np.asarray(y), mode="reduced")
            small = q_left.T @ A_op
            if sparse.issparse(small):
                small = small.toarray()
            ub, singular, vh = np.linalg.svd(
                np.asarray(small), full_matrices=False
            )
            u = q_left @ ub
            return u[:, :k], singular[:k].copy(), vh[:k].copy()

        gram = _gram_aat(A_op)
        values, seed = eigh(
            gram,
            subset_by_index=[m - k, m - 1],
            driver="evr",
            lower=True,
            check_finite=False,
            overwrite_a=True,
        )
        values = values[::-1]
        seed = seed[:, ::-1]
        if values[-1] <= np.finfo(np.float64).eps * q * values[0]:
            return _full_svd(A_op, k)
        y = A_op.T @ seed
        q_right, _ = np.linalg.qr(np.asarray(y), mode="reduced")
        small = A_op @ q_right
        if sparse.issparse(small):
            small = small.toarray()
        u, singular, vh_small = np.linalg.svd(
            np.asarray(small), full_matrices=False
        )
        v = q_right @ vh_small.T
        return u[:, :k], singular[:k].copy(), v[:, :k].T.copy()


def _full_svd(
    A: ArrayLike | sparse.spmatrix,
    k: int,
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    dense = A.toarray() if sparse.issparse(A) else np.asarray(A)
    u, s, vh = np.linalg.svd(dense, full_matrices=False)
    u_retained = u[:, :k].copy() if k < u.shape[1] else u
    return u_retained, s[:k].copy(), vh[:k].copy()


def nndsvd_from_svd(
    U: ArrayLike,
    S: ArrayLike,
    V: ArrayLike,
    *,
    densify: Densify = "none",
    eps: float = 1e-10,
    average: float | None = None,
    rng: np.random.Generator | int | None = None,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Build NNDSVD factors from a rank-``k`` SVD, matching R NMF 0.28.

    Parameters
    ----------
    U :
        Left singular vectors, shape ``(m, k)`` (R ``s$u``).
    S :
        Singular values, length ``k`` (R ``s$d[1:k]``).
    V :
        Right singular vectors, shape ``(n, k)`` (R ``s$v``), **not** ``Vh``.
    densify :
        ``none`` / ``average`` / ``random`` — R ``flag`` 0 / 1 / 2.
    eps :
        Entries below this are zeroed (R uses ``1e-10``).
    average :
        Fill value for average/random densify. Required for those modes
        unless the caller later overwrites zeros.

    Notes
    -----
    R loops ``i = 2..k`` and picks the larger of the positive / negative
    outer products. Here the same choice is a single vectorized compare.
    Ties use ``>=`` like R, not sklearn's ``>``.
    """
    U = np.asarray(U, dtype=np.float64)
    S = np.asarray(S, dtype=np.float64).reshape(-1)
    V = np.asarray(V, dtype=np.float64)
    if U.ndim != 2 or V.ndim != 2:
        raise ValueError("U and V must be 2-D")
    m, k = U.shape
    n, kv = V.shape
    if kv != k or S.shape[0] < k:
        raise ValueError("U, S, V ranks do not match")
    S = S[:k]

    W = np.empty((m, k), dtype=np.float64)
    H = np.empty((k, n), dtype=np.float64)
    scale0 = np.sqrt(S[0])
    W[:, 0] = scale0 * np.abs(U[:, 0])
    H[0, :] = scale0 * np.abs(V[:, 0])

    # Bound sign-splitting scratch independently of the requested rank.
    # A singleton tail changes NumPy's norm reduction order for C-order
    # vectors. Near equal positive/negative norms that can flip the selected
    # sign, so keep at least two columns when the original had multiple.
    starts = list(range(1, k, 32))
    if len(starts) > 1 and k - starts[-1] == 1:
        starts[-1] -= 1
    for start, stop in zip(starts, starts[1:] + [k]):
        u_rest = U[:, start:stop]
        v_rest = V[:, start:stop]
        u_pos = np.clip(u_rest, 0.0, None)
        u_neg = np.clip(-u_rest, 0.0, None)
        v_pos = np.clip(v_rest, 0.0, None)
        v_neg = np.clip(-v_rest, 0.0, None)
        n_up = np.linalg.norm(u_pos, axis=0)
        n_un = np.linalg.norm(u_neg, axis=0)
        n_vp = np.linalg.norm(v_pos, axis=0)
        n_vn = np.linalg.norm(v_neg, axis=0)
        term_p = n_up * n_vp
        term_n = n_un * n_vn
        use_p = term_p >= term_n
        n_u = np.where(use_p, n_up, n_un)
        n_v = np.where(use_p, n_vp, n_vn)
        np.copyto(u_pos, u_neg, where=~use_p)
        np.copyto(v_pos, v_neg, where=~use_p)
        del u_neg, v_neg
        sigma = np.where(use_p, term_p, term_n)
        scale = np.sqrt(S[start:stop] * sigma)
        safe_u = np.where(n_u > 0.0, n_u, 1.0)
        safe_v = np.where(n_v > 0.0, n_v, 1.0)
        np.divide(u_pos, safe_u, out=u_pos)
        np.divide(v_pos, safe_v, out=v_pos)
        np.multiply(u_pos, scale, out=u_pos)
        np.multiply(v_pos, scale, out=v_pos)
        W[:, start:stop] = u_pos
        H[start:stop, :] = v_pos.T

    W[W < eps] = 0.0
    H[H < eps] = 0.0

    if densify == "none":
        return W, H
    if average is None:
        raise ValueError("average is required when densify is not 'none'")
    if densify == "average":
        W[W == 0.0] = average
        H[H == 0.0] = average
        return W, H
    if densify == "random":
        rng = np.random.default_rng(rng)
        z_w = W == 0.0
        z_h = H == 0.0
        W[z_w] = average * rng.random(int(z_w.sum())) / 100.0
        H[z_h] = average * rng.random(int(z_h.sum())) / 100.0
        return W, H
    raise ValueError(f"unknown densify={densify!r}")


def nndsvd(
    A: ArrayLike | sparse.spmatrix,
    k: int,
    *,
    backend: Backend = "exact",
    method: SvdMethod | None = None,
    densify: Densify = "none",
    eps: float = 1e-10,
    n_oversamples: int = 10,
    n_iter: int = 2,
    rng: np.random.Generator | int | None = 0,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """NNDSVD initialization (Boutsidis & Gallopoulos 2008).

    R NMF 0.28 calls ``svd(A, k, k)``. In R that still runs a full LAPACK
    SVD (``s$d`` has length ``min(m, n)``) then drops extra vectors.
    ``backend='exact'`` uses a deterministic Gram eigenproblem plus
    Rayleigh--Ritz refinement and falls back to LAPACK for numerically
    rank-deficient inputs. ``backend='full'`` always uses LAPACK for the
    closest numerical alignment with R. ``backend='approx'`` is the explicit
    randomized range-finder path.

    ``method='full'`` and ``method='truncated'`` remain compatibility aliases
    for ``backend='full'`` and ``backend='approx'`` respectively.
    """
    selected = str(backend).lower()
    if method is not None:
        if method not in {"full", "truncated"}:
            raise ValueError("method must be full or truncated")
        selected = {"full": "full", "truncated": "approx"}[method]
    if selected not in {"exact", "full", "approx"}:
        raise ValueError("backend must be exact, full, or approx")

    if sparse.issparse(A):
        if np.any(A.data < 0):
            raise ValueError("The input matrix contains negative elements !")
        average = float(A.mean()) if densify != "none" else None
        if selected == "exact":
            u, s, vh = gram_svd(A, k)
        elif selected == "full":
            u, s, vh = _full_svd(A, k)
        else:
            u, s, vh = randomized_svd(
                A, k, n_oversamples=n_oversamples, n_iter=n_iter, rng=rng
            )
    else:
        A_arr = np.asarray(A, dtype=np.float64)
        if A_arr.ndim != 2:
            raise ValueError("A must be 2-D")
        if np.any(A_arr < 0):
            raise ValueError("The input matrix contains negative elements !")
        average = float(A_arr.mean()) if densify != "none" else None
        if selected == "exact":
            u, s, vh = gram_svd(A_arr, k)
        elif selected == "full":
            u, s, vh = _full_svd(A_arr, k)
        else:
            u, s, vh = randomized_svd(
                A_arr, k, n_oversamples=n_oversamples, n_iter=n_iter, rng=rng
            )

    return nndsvd_from_svd(
        u, s, vh.T, densify=densify, eps=eps, average=average, rng=rng
    )
