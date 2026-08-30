from __future__ import annotations

import os
import subprocess
import uuid
from pathlib import Path

import numpy as np
import pytest

from cellchatfast import (
    compose_prob,
    expr_agonist,
    expr_antagonist,
    expr_coreceptor,
    expr_lr,
    geometric_mean,
    region_distance,
    spatial_kernel,
)

from conftest import RSCRIPT as Rscript, TMP, r_library_available, r_path, rscript_available


def _run_r(code: str, timeout: int = 90, script_name: str | None = None) -> str:
    TMP.mkdir(parents=True, exist_ok=True)
    path = TMP / (script_name or f"cc_ext_{uuid.uuid4().hex}.R")
    path.write_text(code, encoding="utf-8")
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "2"
    env["OPENBLAS_NUM_THREADS"] = "1"
    proc = subprocess.run(
        [Rscript, "--vanilla", str(path)],
        check=False,
        timeout=timeout,
        env=env,
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"R failed ({proc.returncode}): {proc.stderr[-2000:]}")
    return proc.stdout


def _cleanup(names: list[str]) -> None:
    for name in names:
        path = TMP / name
        if path.is_file():
            path.unlink()


def test_geometric_mean_matches_formula():
    rng = np.random.default_rng(11)
    mat = rng.random((3, 5)) + 0.05
    py = geometric_mean(mat, axis=0)
    ref = np.exp(np.mean(np.log(mat), axis=0))
    np.testing.assert_allclose(py, ref, atol=1e-15)


@pytest.mark.skipif(not r_library_available("CellChat"), reason="R CellChat missing")
def test_expr_lr_complex_coreceptor_modulators_vs_cellchat():
    TMP.mkdir(parents=True, exist_ok=True)
    pfx = TMP / f"expr_{uuid.uuid4().hex}"
    rng = np.random.default_rng(12)
    genes = np.array(["G1", "G2", "G3", "G4", "G5", "G6"])
    data = rng.random((6, 4)) + 0.02
    np.savetxt(f"{pfx}_data.csv", data, delimiter=",")
    _run_r(
        f"""
        suppressPackageStartupMessages(library(CellChat))
        data.use <- as.matrix(read.csv('{r_path(str(pfx) + "_data.csv")}', header=FALSE))
        rownames(data.use) <- c("G1","G2","G3","G4","G5","G6")
        colnames(data.use) <- paste0("C", 1:4)
        complex_input <- data.frame(
          subunit_1 = c("G1","G3"),
          subunit_2 = c("G2","G4"),
          subunit_3 = c("",""),
          row.names = c("CX1","CX2"),
          stringsAsFactors = FALSE
        )
        geneL <- c("G5","CX1")
        geneR <- c("G6","CX2")
        dataL <- computeExpr_LR(geneL, data.use, complex_input)
        dataR <- computeExpr_LR(geneR, data.use, complex_input)
        write.csv(dataL, '{r_path(str(pfx) + "_dataL.csv")}', row.names=FALSE)
        write.csv(dataR, '{r_path(str(pfx) + "_dataR.csv")}', row.names=FALSE)

        cofactor_input <- data.frame(
          cofactor1 = c("G5","G5"),
          cofactor2 = c("G6",""),
          row.names = c("COA1","ANT1"),
          stringsAsFactors = FALSE
        )
        pair <- data.frame(
          co_A_receptor = c("COA1",""),
          co_I_receptor = c("","ANT1"),
          agonist = c("COA1",""),
          antagonist = c("","ANT1"),
          stringsAsFactors = FALSE
        )
        coA <- computeExpr_coreceptor(cofactor_input, data.use, pair, type="A")
        coI <- computeExpr_coreceptor(cofactor_input, data.use, pair, type="I")
        ago <- computeExpr_agonist(data.use, pair, cofactor_input, index.agonist=1, Kh=0.5, n=1)
        ant <- computeExpr_antagonist(data.use, pair, cofactor_input, index.antagonist=2, Kh=0.5, n=1)
        write.csv(coA, '{r_path(str(pfx) + "_coA.csv")}', row.names=FALSE)
        write.csv(coI, '{r_path(str(pfx) + "_coI.csv")}', row.names=FALSE)
        write.csv(ago, '{r_path(str(pfx) + "_ago.csv")}', row.names=FALSE)
        write.csv(ant, '{r_path(str(pfx) + "_ant.csv")}', row.names=FALSE)
        """
    )
    subunits = {"CX1": ["G1", "G2"], "CX2": ["G3", "G4"]}
    cofactors = {"COA1": ["G5", "G6"], "ANT1": ["G5"]}
    lig = expr_lr(data, genes, ["G5", "CX1"], subunits)
    rec = expr_lr(data, genes, ["G6", "CX2"], subunits)
    r_l = np.loadtxt(f"{pfx}_dataL.csv", delimiter=",", skiprows=1)
    r_r = np.loadtxt(f"{pfx}_dataR.csv", delimiter=",", skiprows=1)
    assert float(np.max(np.abs(lig - r_l))) < 1e-12
    assert float(np.max(np.abs(rec - r_r))) < 1e-12

    co_a = expr_coreceptor(data, genes, ["COA1", ""], cofactors)
    co_i = expr_coreceptor(data, genes, ["", "ANT1"], cofactors)
    r_a = np.loadtxt(f"{pfx}_coA.csv", delimiter=",", skiprows=1)
    r_i = np.loadtxt(f"{pfx}_coI.csv", delimiter=",", skiprows=1)
    if r_a.ndim == 1:
        r_a = r_a.reshape(1, -1)
    if r_i.ndim == 1:
        r_i = r_i.reshape(1, -1)
    assert float(np.max(np.abs(co_a - r_a))) < 1e-12
    assert float(np.max(np.abs(co_i - r_i))) < 1e-12

    ago = expr_agonist(data, genes, "COA1", cofactors, kh=0.5, n=1.0)
    ant = expr_antagonist(data, genes, "ANT1", cofactors, kh=0.5, n=1.0)
    r_ago = np.loadtxt(f"{pfx}_ago.csv", delimiter=",", skiprows=1).reshape(-1)
    r_ant = np.loadtxt(f"{pfx}_ant.csv", delimiter=",", skiprows=1).reshape(-1)
    assert float(np.max(np.abs(ago - r_ago))) < 1e-12
    assert float(np.max(np.abs(ant - r_ant))) < 1e-12
    for path in TMP.glob(f"{pfx.name}_*"):
        path.unlink(missing_ok=True)


@pytest.mark.skipif(not rscript_available(), reason="Rscript missing")
def test_spatial_kernel_and_compose_vs_r():
    TMP.mkdir(parents=True, exist_ok=True)
    d = np.array(
        [
            [0.0, 250.0, 400.0],
            [250.0, 0.0, 180.0],
            [400.0, 180.0, 0.0],
        ],
        dtype=np.float64,
    )
    adj = np.array(
        [
            [1.0, 1.0, 0.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ],
        dtype=np.float64,
    )
    pfx = TMP / f"spat_{uuid.uuid4().hex}"
    np.savetxt(f"{pfx}_d.csv", d, delimiter=",")
    np.savetxt(f"{pfx}_adj.csv", adj, delimiter=",")
    rng = np.random.default_rng(13)
    lig = rng.random((3, 3)) + 0.05
    rec = rng.random((3, 3)) + 0.05
    ago = rng.random((3, 3)) + 0.2
    ant = rng.random((3, 3)) + 0.2
    pop = rng.random(3)
    pop = pop / pop.sum()
    np.savetxt(f"{pfx}_L.csv", lig, delimiter=",")
    np.savetxt(f"{pfx}_R.csv", rec, delimiter=",")
    np.savetxt(f"{pfx}_ago.csv", ago, delimiter=",")
    np.savetxt(f"{pfx}_ant.csv", ant, delimiter=",")
    np.savetxt(f"{pfx}_pop.csv", pop, delimiter=",")
    _run_r(
        f"""
        d <- as.matrix(read.csv('{r_path(str(pfx) + "_d.csv")}', header=FALSE))
        adj <- as.matrix(read.csv('{r_path(str(pfx) + "_adj.csv")}', header=FALSE))
        scale.distance <- 0.01
        d.s <- d * scale.distance
        diag(d.s) <- NaN
        P.spatial <- 1/d.s
        P.spatial[is.na(d.s)] <- 0
        diag(P.spatial) <- max(P.spatial)
        P.spatial <- P.spatial * adj
        write.csv(P.spatial, '{r_path(str(pfx) + "_Pspatial.csv")}', row.names=FALSE)

        Kh <- 0.5; n <- 1
        L <- as.matrix(read.csv('{r_path(str(pfx) + "_L.csv")}', header=FALSE))
        R <- as.matrix(read.csv('{r_path(str(pfx) + "_R.csv")}', header=FALSE))
        ago <- as.matrix(read.csv('{r_path(str(pfx) + "_ago.csv")}', header=FALSE))
        ant <- as.matrix(read.csv('{r_path(str(pfx) + "_ant.csv")}', header=FALSE))
        pop <- as.numeric(read.csv('{r_path(str(pfx) + "_pop.csv")}', header=FALSE)[,1])
        for (i in 1:nrow(L)) {{
          dataLR <- crossprod(matrix(L[i,], nrow=1), matrix(R[i,], nrow=1))
          P1 <- dataLR^n / (Kh^n + dataLR^n)
          P2 <- crossprod(matrix(ago[i,], nrow=1))
          P3 <- crossprod(matrix(ant[i,], nrow=1))
          P4 <- crossprod(matrix(pop, nrow=1))
          Pnull <- P1 * P2 * P3 * P4 * P.spatial
          write.csv(Pnull, paste0('{r_path(pfx)}_Pnull_', i, '.csv'), row.names=FALSE)
        }}
        """
    )
    py_p = spatial_kernel(d, scale_distance=0.01, adj_contact=adj)
    r_p = np.loadtxt(f"{pfx}_Pspatial.csv", delimiter=",", skiprows=1)
    assert float(np.max(np.abs(py_p - r_p))) < 1e-12

    py = compose_prob(
        lig, rec, kh=0.5, n=1.0, spatial=py_p, agonist=ago, antagonist=ant, population=pop
    )
    for i in range(3):
        r = np.loadtxt(f"{pfx}_Pnull_{i + 1}.csv", delimiter=",", skiprows=1)
        assert float(np.max(np.abs(py[i] - r))) < 1e-12
    for path in TMP.glob(f"{pfx.name}_*"):
        path.unlink(missing_ok=True)


@pytest.mark.skipif(not rscript_available(), reason="Rscript missing")
def test_region_distance_trimmed_mean_and_1nn():
    rng = np.random.default_rng(14)
    coords = []
    labels = []
    centers = [(0.0, 0.0), (80.0, 0.0), (40.0, 70.0)]
    for i, (cx, cy) in enumerate(centers):
        pts = rng.normal(loc=(cx, cy), scale=3.0, size=(12, 2))
        coords.append(pts)
        labels.extend([f"C{i}"] * 12)
    coords = np.vstack(coords)
    labels = np.array(labels)
    out = region_distance(
        coords,
        labels,
        interaction_range=120.0,
        ratio=1.0,
        tol=0.0,
        k_min=3,
        contact_range=25.0,
    )
    # Exact 1-NN of C0 onto C1 vs a reference loop
    src = coords[labels == "C0"]
    dst = coords[labels == "C1"]
    nn = np.sqrt(((src[:, None, :] - dst[None, :, :]) ** 2).sum(-1)).min(axis=1)
    y = np.sort(nn)
    k = int(np.floor(0.1 * y.size))
    ref = float(np.mean(y[k : y.size - k]))
    names, inv = np.unique(labels, return_inverse=True)
    i0 = int(np.where(names == "C0")[0][0])
    i1 = int(np.where(names == "C1")[0][0])
    d01 = out.d_spatial[i0, i1]
    if np.isfinite(d01):
        assert abs(d01 - ref) < 1e-10
    assert out.adj_spatial.shape == (3, 3)
    assert np.allclose(out.adj_spatial, out.adj_spatial.T)
    assert np.allclose(np.nan_to_num(out.d_spatial), np.nan_to_num(out.d_spatial.T))

    TMP.mkdir(parents=True, exist_ok=True)
    pfx = TMP / f"reg_{uuid.uuid4().hex}"
    np.savetxt(f"{pfx}_nn.csv", nn, delimiter=",")
    _run_r(
        f"""
        x <- as.numeric(read.csv('{r_path(str(pfx) + "_nn.csv")}', header=FALSE)[,1])
        write.csv(mean(x, trim=0.1), '{r_path(str(pfx) + "_trim.csv")}', row.names=FALSE)
        """
    )
    r_trim = float(np.loadtxt(f"{pfx}_trim.csv", delimiter=",", skiprows=1))
    assert abs(ref - r_trim) < 1e-12
    for path in TMP.glob(f"{pfx.name}_*"):
        path.unlink(missing_ok=True)
