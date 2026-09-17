from __future__ import annotations

import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pytest

from gsvafast import col_ranks_integer, plage, scale_genes, ssgsea, zscore

Rscript = os.environ.get("R", "/root/data/conda_envs/NMU_Doctor_F_r453/bin/Rscript")


def _r_available() -> bool:
    if not Path(Rscript).is_file():
        return False
    try:
        subprocess.run(
            [Rscript, "--vanilla", "-e", "suppressPackageStartupMessages(library(GSVA))"],
            check=True,
            capture_output=True,
            timeout=60,
        )
        return True
    except (subprocess.CalledProcessError, OSError, subprocess.TimeoutExpired):
        return False


def _write_sets(path: Path, sets: list[np.ndarray]) -> None:
    with path.open("w") as fh:
        for s in sets:
            fh.write(",".join(str(int(i) + 1) for i in s) + "\n")


def _r_method(method: str, X: np.ndarray, sets: list[np.ndarray], extra: str = "") -> np.ndarray:
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        X.astype(np.float64).ravel(order="F").tofile(td / "X.bin")
        _write_sets(td / "sets.txt", sets)
        r = f"""
        suppressPackageStartupMessages(library(GSVA))
        m <- {X.shape[0]}; n <- {X.shape[1]}
        X <- matrix(readBin("{td / "X.bin"}", "double", n=m*n), m, n)
        lines <- readLines("{td / "sets.txt"}")
        sets <- lapply(lines, function(s) as.integer(strsplit(s, ",", fixed=TRUE)[[1]]))
        names(sets) <- paste0("s", seq_along(sets))
        es <- GSVA:::{method}(X, sets, {extra}verbose=FALSE)
        writeBin(as.double(as.vector(es)), "{td / "es.bin"}")
        """
        subprocess.run([Rscript, "--vanilla", "-e", r], check=True, capture_output=True)
        return np.fromfile(td / "es.bin").reshape((len(sets), X.shape[1]), order="F")


def _align_rows(A: np.ndarray, ref: np.ndarray) -> np.ndarray:
    out = A.copy()
    dots = np.sum(out * ref, axis=1)
    out[dots < 0] *= -1
    return out


def _rand_problem(rng, n_genes=80, n_samples=30, n_sets=6, set_size=12):
    X = rng.random((n_genes, n_samples))
    sets = [np.sort(rng.choice(n_genes, size=set_size, replace=False)) for _ in range(n_sets)]
    return X, sets


def test_scale_matches_r_formula():
    rng = np.random.default_rng(0)
    X = rng.random((10, 7))
    Z = scale_genes(X)
    mu = X.mean(axis=1, keepdims=True)
    sd = X.std(axis=1, ddof=1, keepdims=True)
    np.testing.assert_allclose(Z, (X - mu) / sd, atol=1e-15)


def test_zscore_formula():
    rng = np.random.default_rng(1)
    X, sets = _rand_problem(rng)
    Z = scale_genes(X)
    ref = np.stack([Z[s].sum(0) / np.sqrt(len(s)) for s in sets])
    np.testing.assert_allclose(zscore(X, sets), ref, atol=1e-15)


def test_thread_helpers_use_host_cores():
    from gsvafast import gsva_threadpool_workers

    assert gsva_threadpool_workers(12) >= 1
    assert gsva_threadpool_workers(12) <= 12


def test_plage_unit_rows():
    rng = np.random.default_rng(2)
    X, sets = _rand_problem(rng)
    V = plage(X, sets)
    np.testing.assert_allclose(np.linalg.norm(V, axis=1), 1.0, atol=1e-12)


def test_integer_average_ranks_with_ties():
    X = np.array(
        [
            [4.0, 1.0],
            [4.0, 3.0],
            [1.0, 3.0],
            [2.0, 3.0],
        ]
    )
    # Average ranks are truncated exactly as R ``mode(R) <- "integer"``.
    expected = np.array([[3, 1], [3, 3], [1, 3], [2, 3]])
    np.testing.assert_array_equal(col_ranks_integer(X), expected)


@pytest.mark.skipif(not _r_available(), reason="R GSVA not installed")
def test_zscore_matches_r():
    rng = np.random.default_rng(3)
    X, sets = _rand_problem(rng, 90, 35, 7, 14)
    ours = zscore(X, sets)
    ref = _r_method("zscore", X, sets)
    assert float(np.max(np.abs(ours - ref))) < 1e-12


@pytest.mark.skipif(not _r_available(), reason="R GSVA not installed")
def test_plage_matches_r_up_to_sign():
    rng = np.random.default_rng(4)
    X, sets = _rand_problem(rng, 90, 35, 7, 14)
    ref = _r_method("plage", X, sets)
    ours = _align_rows(plage(X, sets), ref)
    assert float(np.max(np.abs(ours - ref))) < 1e-12


@pytest.mark.skipif(not _r_available(), reason="R GSVA not installed")
def test_ssgsea_raw_matches_r():
    rng = np.random.default_rng(5)
    X, sets = _rand_problem(rng, 100, 25, 5, 16)
    ours = ssgsea(X, sets, alpha=0.25, normalize=False)
    ref = _r_method("ssgsea", X, sets, extra="alpha=0.25, normalization=FALSE, ")
    assert float(np.max(np.abs(ours - ref))) < 1e-12


@pytest.mark.skipif(not _r_available(), reason="R GSVA not installed")
def test_ssgsea_normalized_matches_r():
    rng = np.random.default_rng(6)
    X, sets = _rand_problem(rng, 100, 25, 5, 16)
    ours = ssgsea(X, sets, alpha=0.25, normalize=True)
    ref = _r_method("ssgsea", X, sets, extra="alpha=0.25, normalization=TRUE, ")
    assert float(np.max(np.abs(ours - ref))) < 1e-12


@pytest.mark.skipif(not _r_available(), reason="R GSVA not installed")
def test_ssgsea_ties_match_r():
    rng = np.random.default_rng(8)
    X = rng.integers(0, 6, size=(80, 20)).astype(np.float64)
    sets = [np.sort(rng.choice(80, size=13, replace=False)) for _ in range(6)]
    ours = ssgsea(X, sets, alpha=0.25, normalize=False)
    ref = _r_method("ssgsea", X, sets, extra="alpha=0.25, normalization=FALSE, ")
    assert float(np.max(np.abs(ours - ref))) < 1e-12
