"""Golden tests against scTenifoldKnk 1.1 / scTenifoldNet 1.4."""

from __future__ import annotations

import os
import subprocess

import numpy as np
import pytest
from conftest import RSCRIPT, r_library_available, work_tmp

from sctenifoldfast import d_regulation, manifold_alignment
from sctenifoldknkfast import (
    apply_knockout,
    cpm_normalization,
    make_networks,
    sc_tenifold_knk,
    strict_direction,
)

Rscript = RSCRIPT
TMP = work_tmp()
NET_R_AVAILABLE = r_library_available("scTenifoldNet")
KNK_R_AVAILABLE = r_library_available("scTenifoldKnk", "scTenifoldNet")


def _run_r(code: str, timeout: int = 90) -> subprocess.CompletedProcess:
    TMP.mkdir(parents=True, exist_ok=True)
    script = TMP / f"knk_golden_{os.getpid()}_{np.random.randint(1_000_000_000)}.R"
    script.write_text(code)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "2"
    env["OPENBLAS_NUM_THREADS"] = "1"
    try:
        return subprocess.run(
            [Rscript, "--vanilla", str(script)],
            check=True,
            timeout=timeout,
            env=env,
            capture_output=True,
            text=True,
        )
    finally:
        script.unlink(missing_ok=True)


@pytest.mark.skipif(not KNK_R_AVAILABLE, reason="R scTenifoldKnk/scTenifoldNet missing")
def test_strict_direction_matches_r():
    TMP.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(4)
    x = rng.normal(size=(12, 12))
    np.savetxt(TMP / "dir_in.csv", x, delimiter=",")
    _run_r(
        f"""
        suppressPackageStartupMessages(library(scTenifoldKnk))
        X <- as.matrix(read.csv('{TMP / "dir_in.csv"}', header=FALSE))
        write.csv(as.matrix(scTenifoldKnk:::strictDirection(X, lambda=0)),
                  '{TMP / "dir0.csv"}', row.names=FALSE)
        write.csv(as.matrix(scTenifoldKnk:::strictDirection(X, lambda=1)),
                  '{TMP / "dir1.csv"}', row.names=FALSE)
        write.csv(as.matrix(scTenifoldKnk:::strictDirection(X, lambda=0.4)),
                  '{TMP / "dir4.csv"}', row.names=FALSE)
        """
    )
    for lam, name in ((0.0, "dir0.csv"), (1.0, "dir1.csv"), (0.4, "dir4.csv")):
        r = np.loadtxt(TMP / name, delimiter=",", skiprows=1)
        py = strict_direction(x, lam)
        err = float(np.max(np.abs(py - r)))
        assert err < 1e-12, (lam, err)


@pytest.mark.skipif(not NET_R_AVAILABLE, reason="R scTenifoldNet missing")
def test_cpm_matches_r():
    TMP.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(1)
    counts = rng.poisson(3.0, size=(10, 8)).astype(np.float64) + 0.0
    counts[0, 0] += 1
    np.savetxt(TMP / "cpm_in.csv", counts, delimiter=",")
    _run_r(
        f"""
        suppressPackageStartupMessages(library(scTenifoldNet))
        X <- as.matrix(read.csv('{TMP / "cpm_in.csv"}', header=FALSE))
        write.csv(as.matrix(cpmNormalization(X)), '{TMP / "cpm_out.csv"}',
                  row.names=FALSE)
        """
    )
    r = np.loadtxt(TMP / "cpm_out.csv", delimiter=",", skiprows=1)
    py = cpm_normalization(counts)
    assert float(np.max(np.abs(py - r))) < 1e-8


@pytest.mark.skipif(not KNK_R_AVAILABLE, reason="R scTenifoldKnk/scTenifoldNet missing")
def test_knockout_and_downstream_match_r():
    TMP.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(6)
    n, d = 14, 2
    names = np.array([f"g{i}" for i in range(n)])
    wt = rng.normal(scale=0.2, size=(n, n))
    wt = 0.5 * (wt + wt.T)
    np.fill_diagonal(wt, 0.0)
    np.savetxt(TMP / "wt.csv", wt, delimiter=",")
    _run_r(
        f"""
        suppressPackageStartupMessages(library(scTenifoldKnk))
        suppressPackageStartupMessages(library(scTenifoldNet))
        WT <- as.matrix(read.csv('{TMP / "wt.csv"}', header=FALSE))
        rownames(WT) <- colnames(WT) <- paste0('g', 0:{n - 1})
        WT <- as.matrix(scTenifoldKnk:::strictDirection(WT, lambda=1))
        diag(WT) <- 0
        WT <- t(WT)
        KO <- WT
        KO['g3', ] <- 0
        write.csv(WT, '{TMP / "wt_post.csv"}', row.names=FALSE)
        write.csv(KO, '{TMP / "ko.csv"}', row.names=FALSE)
        MA <- manifoldAlignment(WT, KO, d={d}, nCores=1)
        write.csv(MA, '{TMP / "ma.csv"}', row.names=TRUE)
        DR <- dRegulation(MA)
        write.csv(DR, '{TMP / "dr.csv"}', row.names=FALSE)
        """
    )
    r_wt = np.loadtxt(TMP / "wt_post.csv", delimiter=",", skiprows=1)
    r_ko = np.loadtxt(TMP / "ko.csv", delimiter=",", skiprows=1)
    py_wt = strict_direction(wt, 1.0)
    np.fill_diagonal(py_wt, 0.0)
    py_wt = py_wt.T.copy()
    py_ko = apply_knockout(py_wt, "g3", names)
    assert float(np.max(np.abs(py_wt - r_wt))) < 1e-15
    assert float(np.max(np.abs(py_ko - r_ko))) < 1e-15

    coords, info = manifold_alignment(
        py_wt, py_ko, d=d, x_genes=names, y_genes=names, backend="dense"
    )
    r_ma = np.loadtxt(TMP / "ma.csv", delimiter=",", skiprows=1, usecols=range(1, d + 1))
    flipped = coords.copy()
    for k in range(d):
        if np.dot(flipped[:, k], r_ma[:, k]) < 0:
            flipped[:, k] *= -1.0
    assert float(np.max(np.abs(flipped - r_ma))) < 1e-8

    result = d_regulation(coords, row_names=info["row_names"])
    r_dr = np.genfromtxt(TMP / "dr.csv", delimiter=",", names=True, dtype=None, encoding="utf-8")
    r_dist = {str(g).strip('"'): float(v) for g, v in zip(r_dr["gene"], r_dr["distance"])}
    for gene, dist in zip(result.gene, result.distance):
        np.testing.assert_allclose(dist, r_dist[str(gene)], atol=1e-10)


@pytest.mark.skipif(not NET_R_AVAILABLE, reason="R scTenifoldNet missing")
def test_make_networks_fixed_cells_matches_r_pcnet():
    TMP.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(3)
    genes, cells = 16, 20
    counts = rng.poisson(2.5, size=(genes, cells)).astype(np.float64) + 0.2
    names = np.array([f"g{i}" for i in range(genes)])
    idx = np.array([0, 2, 4, 4, 7, 9, 11, 13, 15, 1, 3, 5], dtype=int)
    np.savetxt(TMP / "counts.csv", counts, delimiter=",")
    np.savetxt(TMP / "idx.csv", idx + 1, delimiter=",", fmt="%d")
    _run_r(
        f"""
        suppressPackageStartupMessages(library(scTenifoldNet))
        X <- as.matrix(read.csv('{TMP / "counts.csv"}', header=FALSE))
        rownames(X) <- paste0('g', 0:{genes - 1})
        idx <- as.integer(read.csv('{TMP / "idx.csv"}', header=FALSE)[,1])
        Z <- as.matrix(X[, idx])
        Z <- Z[apply(Z, 1, sum) > 0, ]
        net <- pcNet(Z, nComp=3, scaleScores=TRUE, symmetric=FALSE, q=0.8,
                     useRcpp=FALSE, nCores=1)
        write.csv(as.matrix(net), '{TMP / "pcnet.csv"}', row.names=FALSE)
        write.csv(rownames(net), '{TMP / "pcnet_genes.csv"}', row.names=FALSE)
        """
    )
    py_list = make_networks(
        counts,
        names,
        n_net=1,
        n_cells=len(idx),
        n_comp=3,
        q=0.8,
        backend="secular",
        cell_indices=[idx],
    )
    keep = counts[:, idx].sum(axis=1) > 0
    r_kept = np.loadtxt(TMP / "pcnet.csv", delimiter=",", skiprows=1)
    dense = np.asarray(py_list[0].toarray() if hasattr(py_list[0], "toarray") else py_list[0])
    py = dense[np.ix_(keep, keep)]
    assert py.shape == r_kept.shape
    err = float(np.max(np.abs(py - r_kept)))
    assert err < 5e-12, err


def test_pipeline_runs_on_toy_counts():
    rng = np.random.default_rng(0)
    genes, cells = 18, 40
    counts = rng.poisson(2.0, size=(genes, cells)).astype(np.float64) + 0.3
    names = np.array([f"g{i}" for i in range(genes)])
    result = sc_tenifold_knk(
        counts,
        "g2",
        gene_names=names,
        qc=False,
        nc_n_net=2,
        nc_n_cells=25,
        nc_n_comp=3,
        nc_q=0.7,
        td_k=2,
        td_max_iter=12,
        td_n_decimal=3,
        ma_n_dim=2,
        pcnet_backend="secular",
        manifold_backend="dense",
        seed=1,
    )
    assert result.wild_type.shape == (genes, genes)
    np.testing.assert_allclose(result.knockout[2], 0.0)
    assert result.manifold.shape[0] == 2 * genes
    assert result.regulation.gene.shape[0] == genes
    # knockout is wild type with one row cleared
    delta = result.wild_type - result.knockout
    assert np.count_nonzero(delta) == np.count_nonzero(result.wild_type[2])
