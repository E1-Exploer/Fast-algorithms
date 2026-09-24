"""Golden tests against the installed scTenifoldNet 1.4 R package."""

from __future__ import annotations

import json
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pytest

from sctenifoldfast import d_regulation, manifold_alignment, pcnet
from sctenifoldfast.dregulation import boxcox_lambda_mass, z_from_distances
from conftest import RSCRIPT, TMP, rscript_available

Rscript = RSCRIPT


def _r_available() -> bool:
    return rscript_available()


def _run_r(code: str, timeout: int = 90) -> None:
    TMP.mkdir(parents=True, exist_ok=True)
    script = TMP / "golden.R"
    script.write_text(code)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "2"
    env["OPENBLAS_NUM_THREADS"] = "1"
    subprocess.run(
        [Rscript, "--vanilla", str(script)],
        check=True,
        timeout=timeout,
        env=env,
        capture_output=True,
        text=True,
    )


@pytest.mark.skipif(not _r_available(), reason="scTenifoldNet Rscript missing")
def test_pcnet_prior_matches_r():
    rng = np.random.default_rng(11)
    genes, cells = 18, 22
    counts = rng.poisson(2.5, size=(genes, cells)).astype(np.float64) + 0.2
    names = [f"g{i}" for i in range(genes)]
    edges = np.array([["g0", "g5"], ["g2", "g9"], ["g7", "g1"]])
    with tempfile.TemporaryDirectory(dir=TMP) as td:
        root = Path(td)
        np.savetxt(root / "X.csv", counts, delimiter=",")
        (root / "edges.csv").write_text(
            "regulators,targets\n" + "\n".join(f"{a},{b}" for a, b in edges)
        )
        out = root / "net.csv"
        _run_r(
            f"""
            suppressPackageStartupMessages(library(scTenifoldNet))
            X <- as.matrix(read.csv('{root / "X.csv"}', header=FALSE))
            rownames(X) <- paste0('g', 0:{genes - 1})
            prior <- read.csv('{root / "edges.csv"}')
            net <- pcNet(X, nComp=3, scaleScores=TRUE, symmetric=FALSE,
                         q=0.8, priorNetwork=prior, useRcpp=FALSE, nCores=1)
            write.csv(as.matrix(net), '{out}', row.names=FALSE)
            """
        )
        r_net = np.loadtxt(out, delimiter=",", skiprows=1)
    py_net, _ = pcnet(
        counts,
        n_comp=3,
        scale_scores=True,
        q=0.8,
        backend="secular",
        gene_names=np.asarray(names),
        prior_network=edges,
    )
    max_abs = float(np.max(np.abs(py_net - r_net)))
    assert max_abs < 5e-12, max_abs


@pytest.mark.skipif(not _r_available(), reason="scTenifoldNet Rscript missing")
def test_manifold_and_dregulation_match_r():
    rng = np.random.default_rng(8)
    n, d = 16, 4
    names = [f"g{i}" for i in range(n)]
    # Symmetric blocks → real simple Laplacian spectrum, so 1.4's Re(eigs)
    # basis is unique up to sign and comparable to dense eigh.
    x = rng.normal(scale=0.15, size=(n, n))
    y = x + rng.normal(scale=0.04, size=(n, n))
    x = 0.5 * (x + x.T)
    y = 0.5 * (y + y.T)
    np.fill_diagonal(x, 0.0)
    np.fill_diagonal(y, 0.0)
    with tempfile.TemporaryDirectory(dir=TMP) as td:
        root = Path(td)
        np.savetxt(root / "X.csv", x, delimiter=",")
        np.savetxt(root / "Y.csv", y, delimiter=",")
        ma_path = root / "ma.csv"
        dr_path = root / "dr.csv"
        lam_path = root / "lam.json"
        _run_r(
            f"""
            suppressPackageStartupMessages(library(scTenifoldNet))
            X <- as.matrix(read.csv('{root / "X.csv"}', header=FALSE))
            Y <- as.matrix(read.csv('{root / "Y.csv"}', header=FALSE))
            rownames(X) <- colnames(X) <- paste0('g', 0:{n - 1})
            rownames(Y) <- colnames(Y) <- paste0('g', 0:{n - 1})
            ma <- manifoldAlignment(X, Y, d={d}, nCores=1)
            write.csv(ma, '{ma_path}', row.names=TRUE)
            dr <- dRegulation(ma)
            write.csv(dr, '{dr_path}', row.names=FALSE)
            dMetric <- sqrt(rowSums((ma[1:{n},] - ma[({n}+1):(2*{n}),])^2))
            BC <- MASS::boxcox(dMetric ~ 1, plot=FALSE,
                               lambda=seq(-2,2,length.out=1000))
            lam <- BC$x[which.max(BC$y)]
            write(jsonlite::toJSON(list(lambda=unname(lam)), auto_unbox=TRUE),
                  '{lam_path}')
            """
        )
        r_ma = np.loadtxt(ma_path, delimiter=",", skiprows=1, usecols=range(1, d + 1))
        r_dr = np.genfromtxt(dr_path, delimiter=",", names=True, dtype=None, encoding="utf-8")
        r_lam = json.loads(lam_path.read_text())["lambda"]

    py_ma, info = manifold_alignment(
        x, y, d=d, x_genes=names, y_genes=names, backend="dense"
    )
    # Eigenvector signs may flip.
    flipped = py_ma.copy()
    for k in range(d):
        if np.dot(flipped[:, k], r_ma[:, k]) < 0:
            flipped[:, k] *= -1.0
    max_abs = float(np.max(np.abs(flipped - r_ma)))
    assert max_abs < 1e-8, max_abs

    result = d_regulation(py_ma, row_names=info["row_names"])
    assert result.lambda_boxcox is not None
    assert abs(result.lambda_boxcox - float(r_lam)) < 5e-3
    # Distances are sign-invariant.
    r_dist = {
        str(g).strip('"'): float(d_)
        for g, d_ in zip(r_dr["gene"], r_dr["distance"])
    }
    r_z = {str(g).strip('"'): float(z) for g, z in zip(r_dr["gene"], r_dr["Z"])}
    r_p = {
        str(g).strip('"'): float(p) for g, p in zip(r_dr["gene"], r_dr["pvalue"])
    }
    for gene, dist, z, p_value in zip(
        result.gene, result.distance, result.z, result.p_value
    ):
        key = str(gene)
        np.testing.assert_allclose(dist, r_dist[key], atol=1e-10)
        np.testing.assert_allclose(z, r_z[key], atol=1e-8)
        np.testing.assert_allclose(p_value, r_p[key], atol=1e-10)


@pytest.mark.skipif(not _r_available(), reason="scTenifoldNet Rscript missing")
def test_null_gene_z_matches_after_solver_floor():
    """Zero-row genes leave a 1 ulp X/Y gap that raw Box–Cox turns into a Z fail.

    Distances still pass atol 1e-10. Replacing residuals below 1e-12 with
    1e-12 on both sides, then using the official power and scale, brings Z
    inside atol 1e-8 for dense LAPACK and structured ARPACK against RSpectra.
    """
    rng = np.random.default_rng(21)
    n, d, n_null = 40, 6, 12
    names = [f"g{i}" for i in range(n)]
    x = rng.normal(scale=0.2, size=(n, n))
    y = x + rng.normal(scale=0.05, size=(n, n))
    x = 0.5 * (x + x.T)
    y = 0.5 * (y + y.T)
    np.fill_diagonal(x, 0.0)
    np.fill_diagonal(y, 0.0)
    x[:n_null, :] = 0.0
    x[:, :n_null] = 0.0
    y[:n_null, :] = 0.0
    y[:, :n_null] = 0.0
    with tempfile.TemporaryDirectory(dir=TMP) as td:
        root = Path(td)
        np.savetxt(root / "X.csv", x, delimiter=",")
        np.savetxt(root / "Y.csv", y, delimiter=",")
        _run_r(
            f"""
            suppressPackageStartupMessages(library(scTenifoldNet))
            X <- as.matrix(read.csv('{root / "X.csv"}', header=FALSE))
            Y <- as.matrix(read.csv('{root / "Y.csv"}', header=FALSE))
            rownames(X) <- colnames(X) <- paste0('g', 0:{n - 1})
            rownames(Y) <- colnames(Y) <- paste0('g', 0:{n - 1})
            ma <- manifoldAlignment(X, Y, d={d}, nCores=1)
            write.csv(ma, '{root / "ma.csv"}', row.names=TRUE)
            write.csv(dRegulation(ma), '{root / "dr.csv"}', row.names=FALSE)
            """,
            timeout=120,
        )
        r_ma = np.loadtxt(root / "ma.csv", delimiter=",", skiprows=1, usecols=range(1, d + 1))
        r_dr = np.genfromtxt(
            root / "dr.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"
        )

    r_z = {str(g).strip('"'): float(z) for g, z in zip(r_dr["gene"], r_dr["Z"])}
    r_dist = np.sqrt(np.sum((r_ma[:n] - r_ma[n:]) ** 2, axis=1))
    dense, info = manifold_alignment(
        x, y, d=d, x_genes=names, y_genes=names, backend="dense"
    )
    structured, _info_s = manifold_alignment(
        x, y, d=d, x_genes=names, y_genes=names, backend="structured"
    )

    def paired_distance(coords):
        return np.sqrt(np.sum((coords[:n] - coords[n:]) ** 2, axis=1))

    dense_dist = paired_distance(dense)
    structured_dist = paired_distance(structured)
    assert float(np.max(np.abs(dense_dist - r_dist))) < 1e-10
    assert float(np.max(r_dist[:n_null])) < 1e-12
    assert float(np.min(r_dist[n_null:])) > 1e-4

    def uncensored_z(distance):
        lam = boxcox_lambda_mass(distance)
        assert lam is not None and lam > 0.0
        transformed = np.power(distance, lam)
        return (transformed - transformed.mean()) / transformed.std(ddof=1)

    # The official formula on R's own distances reproduces dRegulation.
    # The same formula on an independent eigensolver does not.
    same_input = max(
        abs(float(uncensored_z(r_dist)[i]) - r_z[names[i]]) for i in range(n)
    )
    assert same_input < 1e-8
    raw_gap = max(
        abs(float(uncensored_z(dense_dist)[i]) - r_z[names[i]]) for i in range(n)
    )
    assert raw_gap > 1e-8

    def z_map(coords):
        result = d_regulation(coords, row_names=info["row_names"])
        return {str(g): float(z) for g, z in zip(result.gene, result.z)}

    stable_r = {
        names[i]: float(z) for i, z in enumerate(z_from_distances(r_dist))
    }
    for coords in (dense, structured):
        observed = z_map(coords)
        gap = max(abs(observed[g] - stable_r[g]) for g in names)
        assert gap < 1e-8, gap
