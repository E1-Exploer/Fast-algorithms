from __future__ import annotations

import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pytest
from scipy import sparse

from nmffast import gram_svd, nndsvd, nndsvd_from_svd, randomized_svd

Rscript = os.environ.get("R", "/root/data/conda_envs/NMU_Doctor_F_r453/bin/Rscript")


def _nndsvd_loop(U, S, V, eps=1e-10):
    """Scalar reference matching R NMF:::.nndsvd.internal (flag=0)."""
    m, k = U.shape
    n = V.shape[0]
    W = np.zeros((m, k))
    H = np.zeros((k, n))
    W[:, 0] = np.sqrt(S[0]) * np.abs(U[:, 0])
    H[0, :] = np.sqrt(S[0]) * np.abs(V[:, 0])
    for i in range(1, k):
        uu, vv = U[:, i], V[:, i]
        uup, uun = np.clip(uu, 0, None), np.clip(-uu, 0, None)
        vvp, vvn = np.clip(vv, 0, None), np.clip(-vv, 0, None)
        n_uup, n_vvp = np.linalg.norm(uup), np.linalg.norm(vvp)
        n_uun, n_vvn = np.linalg.norm(uun), np.linalg.norm(vvn)
        termp, termn = n_uup * n_vvp, n_uun * n_vvn
        if termp >= termn:
            W[:, i] = np.sqrt(S[i] * termp) * uup / n_uup
            H[i, :] = np.sqrt(S[i] * termp) * vvp / n_vvp
        else:
            W[:, i] = np.sqrt(S[i] * termn) * uun / n_uun
            H[i, :] = np.sqrt(S[i] * termn) * vvn / n_vvn
    W[W < eps] = 0
    H[H < eps] = 0
    return W, H


def _r_available() -> bool:
    if not Path(Rscript).is_file():
        return False
    try:
        subprocess.run(
            [Rscript, "--vanilla", "-e", "suppressPackageStartupMessages(library(NMF))"],
            check=True,
            capture_output=True,
            timeout=30,
        )
        return True
    except (subprocess.CalledProcessError, OSError, subprocess.TimeoutExpired):
        return False


def _r_nndsvd(A: np.ndarray, k: int, flag: int = 0):
    with tempfile.TemporaryDirectory() as td:
        a_path = Path(td) / "A.bin"
        np.ascontiguousarray(A, dtype=np.float64).ravel(order="F").tofile(a_path)
        r = f"""
        suppressPackageStartupMessages(library(NMF))
        m <- {A.shape[0]}; n <- {A.shape[1]}; k <- {k}
        A <- matrix(readBin("{a_path}", "double", n=m*n), m, n)
        s <- svd(A, k, k)
        res <- NMF:::.nndsvd.internal(A, k, {flag})
        writeBin(as.vector(s$u), "{Path(td) / "U.bin"}")
        writeBin(as.double(s$d), "{Path(td) / "S.bin"}")
        writeBin(as.vector(s$v), "{Path(td) / "V.bin"}")
        writeBin(as.vector(res$W), "{Path(td) / "W.bin"}")
        writeBin(as.vector(res$H), "{Path(td) / "H.bin"}")
        """
        subprocess.run([Rscript, "--vanilla", "-e", r], check=True, capture_output=True)
        m, n = A.shape
        U = np.fromfile(Path(td) / "U.bin").reshape((m, k), order="F")
        S = np.fromfile(Path(td) / "S.bin")[:k]
        V = np.fromfile(Path(td) / "V.bin").reshape((n, k), order="F")
        W = np.fromfile(Path(td) / "W.bin").reshape((m, k), order="F")
        H = np.fromfile(Path(td) / "H.bin").reshape((k, n), order="F")
        return U, S, V, W, H


def test_from_svd_matches_loop():
    rng = np.random.default_rng(0)
    U, _ = np.linalg.qr(rng.standard_normal((60, 8)))
    V, _ = np.linalg.qr(rng.standard_normal((35, 8)))
    S = np.linspace(5.0, 0.4, 8)
    W, H = nndsvd_from_svd(U, S, V)
    Wr, Hr = _nndsvd_loop(U, S, V)
    assert float(np.max(np.abs(W - Wr))) < 1e-15
    assert float(np.max(np.abs(H - Hr))) < 1e-15


@pytest.mark.parametrize("shape", [(78, 45), (45, 78)])
@pytest.mark.parametrize("layout", ["C", "F", "strided", "sparse"])
def test_exact_layouts_do_not_modify_input(shape, layout):
    dense = np.random.default_rng(52).random(shape)
    if layout == "sparse":
        dense[dense < 0.6] = 0
        A = sparse.csr_matrix(dense)
    elif layout == "strided":
        storage = np.zeros((shape[0] * 2, shape[1] * 2))
        A = storage[::2, ::2]
        A[:] = dense
    else:
        A = np.array(dense, order=layout)
    if not sparse.issparse(A):
        A.flags.writeable = False
    actual = nndsvd(A, 7, backend="exact")
    expected = nndsvd(dense, 7, backend="full")
    for result, reference in zip(actual, expected):
        np.testing.assert_allclose(result, reference, atol=2e-12, rtol=2e-12)
    np.testing.assert_array_equal(A.toarray() if sparse.issparse(A) else A, dense)


def test_sign_components_across_block_boundary():
    rng = np.random.default_rng(53)
    U, _ = np.linalg.qr(rng.normal(size=(90, 66)))
    V, _ = np.linalg.qr(rng.normal(size=(80, 66)))
    S = np.linspace(20, 0.1, 66)
    expected = _nndsvd_loop(U, S, V)
    actual = nndsvd_from_svd(U, S, V)
    for result, reference in zip(actual, expected):
        np.testing.assert_allclose(result, reference, atol=1e-15, rtol=1e-15)
    U[:, 34] = 0
    V[:, 34] = 0
    W, H = nndsvd_from_svd(U, S, V)
    assert np.all(W[:, 34] == 0) and np.all(H[34] == 0)


@pytest.mark.parametrize("k", [2, 34, 66])
def test_near_equal_sign_norms_keep_original_branch_at_tail(k):
    # Paired magnitudes give almost equal norms. Reducing the final column
    # in isolation used to change the rounding and select the opposite sign.
    rng = np.random.default_rng(2)
    z = rng.normal(size=100) ** 2
    v = np.concatenate((z, -z[rng.permutation(100)]))
    v /= np.linalg.norm(v)
    q, _ = np.linalg.qr(np.column_stack((v, rng.normal(size=(200, k - 1)))))
    U = np.ascontiguousarray(np.column_stack((q[:, 1:], q[:, 0])))
    S = np.linspace(3, 1, k)
    # Original full-width sign decision, before block partitioning.
    positive = np.clip(U[:, 1:], 0, None)
    negative = np.clip(-U[:, 1:], 0, None)
    up = np.linalg.norm(positive, axis=0)
    un = np.linalg.norm(negative, axis=0)
    chosen = positive[:, -1] if up[-1] ** 2 >= un[-1] ** 2 else negative[:, -1]
    expected = np.sqrt(S[-1]) * chosen  # U == V, so the two norms cancel.
    W, H = nndsvd_from_svd(U, S, U.copy())
    np.testing.assert_allclose(W[:, -1], expected, atol=1e-15, rtol=1e-15)
    np.testing.assert_allclose(H[-1], expected, atol=1e-15, rtol=1e-15)


def test_factors_nonnegative_and_zeroed():
    rng = np.random.default_rng(1)
    A = rng.random((40, 25))
    W, H = nndsvd(A, 6, method="full")
    assert np.all(W >= 0) and np.all(H >= 0)
    assert np.all((W == 0) | (W >= 1e-10))


def test_nndsvda_fills_zeros():
    rng = np.random.default_rng(2)
    A = rng.random((30, 20))
    W, H = nndsvd(A, 5, method="full", densify="average")
    assert np.all(W > 0) and np.all(H > 0)
    avg = float(A.mean())
    W0, H0 = nndsvd(A, 5, method="full", densify="none")
    assert np.allclose(W[W0 == 0], avg)
    assert np.allclose(H[H0 == 0], avg)


def test_sparse_truncated_path():
    rng = np.random.default_rng(3)
    dense = rng.random((50, 40))
    dense[dense < 0.7] = 0
    A = sparse.csr_matrix(dense)
    W, H = nndsvd(A, 4, method="truncated", rng=3)
    assert W.shape == (50, 4) and H.shape == (4, 40)
    assert np.all(W >= 0) and np.all(H >= 0)
    recon = float(np.linalg.norm(dense - W @ H) / np.linalg.norm(dense))
    assert recon < 0.85


@pytest.mark.parametrize("shape,k", [((90, 40), 8), ((40, 90), 8)])
def test_exact_gram_backend_matches_full(shape, k):
    A = np.random.default_rng(31).random(shape)
    W_full, H_full = nndsvd(A, k, backend="full")
    W_exact, H_exact = nndsvd(A, k, backend="exact")
    np.testing.assert_allclose(W_exact, W_full, atol=2e-12, rtol=2e-12)
    np.testing.assert_allclose(H_exact, H_full, atol=2e-12, rtol=2e-12)


def test_default_is_exact_and_approx_is_explicit():
    A = np.random.default_rng(32).random((100, 50))
    default = nndsvd(A, 7)
    exact = nndsvd(A, 7, backend="exact")
    np.testing.assert_array_equal(default[0], exact[0])
    np.testing.assert_array_equal(default[1], exact[1])
    approx = nndsvd(A, 7, backend="approx", rng=3)
    legacy = nndsvd(A, 7, method="truncated", rng=3)
    np.testing.assert_array_equal(approx[0], legacy[0])
    np.testing.assert_array_equal(approx[1], legacy[1])
    from nmffast import nndsvd_blas_threads

    assert nndsvd_blas_threads() >= 1


def test_rank_deficient_exact_falls_back_stably():
    rng = np.random.default_rng(33)
    left = rng.random((80, 3))
    right = rng.random((3, 50))
    A = left @ right
    U, S, Vh = gram_svd(A, 8)
    assert np.isfinite(U).all() and np.isfinite(S).all() and np.isfinite(Vh).all()
    W, H = nndsvd(A, 8, backend="exact")
    assert np.isfinite(W).all() and np.isfinite(H).all()


def test_sparse_exact_backend():
    rng = np.random.default_rng(34)
    A = rng.random((100, 60))
    A[A < 0.8] = 0.0
    W, H = nndsvd(sparse.csr_matrix(A), 8, backend="exact")
    assert W.shape == (100, 8) and H.shape == (8, 60)
    assert np.isfinite(W).all() and np.isfinite(H).all()


@pytest.mark.skipif(not _r_available(), reason="R NMF not installed")
def test_from_r_svd_matches_r_nndsvd():
    rng = np.random.default_rng(4)
    A = rng.random((80, 40))
    U, S, V, Wr, Hr = _r_nndsvd(A, 8, flag=0)
    W, H = nndsvd_from_svd(U, S, V)
    assert float(np.max(np.abs(W - Wr))) < 1e-15
    assert float(np.max(np.abs(H - Hr))) < 1e-15


@pytest.mark.skipif(not _r_available(), reason="R NMF not installed")
def test_full_svd_path_matches_r():
    rng = np.random.default_rng(5)
    A = rng.random((80, 40))
    *_, Wr, Hr = _r_nndsvd(A, 8, flag=0)
    W, H = nndsvd(A, 8, method="full")
    assert float(np.max(np.abs(W - Wr))) < 1e-13
    assert float(np.max(np.abs(H - Hr))) < 1e-13


@pytest.mark.skipif(not _r_available(), reason="R NMF not installed")
def test_nndsvda_matches_r():
    rng = np.random.default_rng(6)
    A = rng.random((50, 30))
    *_, Wr, Hr = _r_nndsvd(A, 6, flag=1)
    W, H = nndsvd(A, 6, method="full", densify="average")
    assert float(np.max(np.abs(W - Wr))) < 1e-13
    assert float(np.max(np.abs(H - Hr))) < 1e-13


def test_randomized_svd_recon():
    rng = np.random.default_rng(7)
    U, _ = np.linalg.qr(rng.standard_normal((120, 8)))
    V, _ = np.linalg.qr(rng.standard_normal((70, 8)))
    S = np.array([9.0, 6.0, 4.0, 2.0, 1.0, 0.5, 0.2, 0.1])
    A = (U * S) @ V.T
    Ur, Sr, Vhr = randomized_svd(A, 8, n_oversamples=8, n_iter=3, rng=7)
    rel = float(np.linalg.norm(A - (Ur * Sr) @ Vhr) / np.linalg.norm(A))
    assert rel < 1e-12
