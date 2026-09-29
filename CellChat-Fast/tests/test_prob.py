from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
import uuid
from pathlib import Path

import numpy as np
import pytest

from cellchatfast import bootstrap_pvalues, communication_prob, hill, tri_mean

Rscript = os.environ.get("CELLCHATFAST_RSCRIPT") or shutil.which("Rscript") or "/root/data/conda_envs/NMU_Doctor_F_r453/bin/Rscript"
TMP = Path(os.environ.get("CELLCHATFAST_TEST_TMP", str(Path(tempfile.gettempdir()) / "cellchatfast-tests")))


def _run_r(code: str) -> None:
    TMP.mkdir(parents=True, exist_ok=True)
    path = TMP / f"cc_prob_{uuid.uuid4().hex}.R"
    path.write_text(code)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(os.cpu_count() or 1)
    proc = subprocess.run(
        [Rscript, "--vanilla", str(path)],
        check=False,
        timeout=60,
        env=env,
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"R failed ({proc.returncode}): {proc.stderr[-2000:]}")


def test_hill_and_outer_product():
    rng = np.random.default_rng(2)
    lig = rng.random((5, 4))
    rec = rng.random((5, 4))
    kh, n = 0.5, 1.0
    py = communication_prob(lig, rec, kh=kh, n=n)
    for i in range(5):
        product = np.outer(lig[i], rec[i])
        np.testing.assert_allclose(py[i], hill(product, kh=kh, n=n), atol=1e-15)


def _bootstrap_v1(lig, rec, lig_b, rec_b, *, kh=0.5, n=1.0):
    """Frozen 0.2.0 full-cube implementation for regression testing."""
    observed = communication_prob(lig, rec, kh=kh, n=n)
    product = lig_b[..., :, None] * rec_b[..., None, :]
    boot_p = hill(product, kh=kh, n=n)
    n_reject = np.sum(boot_p - observed > 0.0, axis=0)
    pval = np.where(observed == 0.0, 1.0, n_reject / float(boot_p.shape[0]))
    return observed, pval


def test_chunked_bootstrap_is_exactly_v1_and_chunk_invariant():
    rng = np.random.default_rng(2026)
    lig = rng.random((17, 5))
    rec = rng.random((17, 5))
    lig_b = rng.random((23, 17, 5))
    rec_b = rng.random((23, 17, 5))
    ref_prob, ref_pval = _bootstrap_v1(lig, rec, lig_b, rec_b, kh=0.37, n=1.7)
    for chunk in (1, 2, 7, 23, 100):
        prob, pval = bootstrap_pvalues(
            lig, rec, lig_b, rec_b, kh=0.37, n=1.7, boot_batch_size=chunk
        )
        np.testing.assert_array_equal(prob, ref_prob)
        np.testing.assert_array_equal(pval, ref_pval)


def test_chunked_bootstrap_modifiers_and_pathological_zeros():
    rng = np.random.default_rng(2027)
    b, n_lr, n_c = 11, 7, 4
    lig = rng.random((n_lr, n_c))
    rec = rng.random((n_lr, n_c))
    lig_b = rng.random((b, n_lr, n_c))
    rec_b = rng.random((b, n_lr, n_c))
    ago = rng.random((b, n_lr, n_c)) + 0.2
    ant = rng.random((b, n_lr, n_c)) + 0.2
    pop = rng.random((b, n_lr, n_c)) + 0.2
    spatial = rng.random((n_c, n_c))
    whole = bootstrap_pvalues(
        lig,
        rec,
        lig_b,
        rec_b,
        agonist_boot=ago,
        antagonist_boot=ant,
        population_boot=pop,
        spatial=spatial,
        boot_batch_size=b,
    )
    chunked = bootstrap_pvalues(
        lig,
        rec,
        lig_b,
        rec_b,
        agonist_boot=ago,
        antagonist_boot=ant,
        population_boot=pop,
        spatial=spatial,
        boot_batch_size=3,
    )
    np.testing.assert_array_equal(chunked[0], whole[0])
    np.testing.assert_array_equal(chunked[1], whole[1])

    zeros = np.zeros((n_lr, n_c))
    zeros_b = np.zeros((b, n_lr, n_c))
    prob, pval = bootstrap_pvalues(zeros, zeros, zeros_b, zeros_b, boot_batch_size=1)
    np.testing.assert_array_equal(prob, 0.0)
    np.testing.assert_array_equal(pval, 1.0)


def test_bootstrap_batch_validation():
    lig = np.ones((2, 3))
    boot = np.ones((4, 2, 3))
    with pytest.raises(ValueError, match="boot_batch_size"):
        bootstrap_pvalues(lig, lig, boot, boot, boot_batch_size=0)
    with pytest.raises(ValueError, match="equal"):
        bootstrap_pvalues(lig, lig, boot, boot[:, :1])


def test_extended_preallocation_keeps_ligand_receptor_shape_check():
    from cellchatfast import commun_prob

    data = np.arange(32, dtype=float).reshape(4, 8) / 32.0
    names = np.array(["a", "b", "c", "d"])
    with pytest.raises(ValueError, match="equal"):
        commun_prob(data, np.arange(8) % 2, np.array(["a", "b"]),
                    np.array(["c"]), names, n_boot=2)


@pytest.mark.skipif(not Path(Rscript).is_file(), reason="R missing")
def test_hill_matches_cellchat_formula():
    TMP.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(3)
    product = rng.random((6, 3, 3))
    np.save(TMP / "prod.npy", product)
    # write csv slices
    pfx = TMP / f"hill_{uuid.uuid4().hex}"
    np.savetxt(f"{pfx}_prod.csv", product.reshape(6, 9), delimiter=",")
    _run_r(
        f"""
        P <- as.matrix(read.csv('{pfx}_prod.csv', header=FALSE))
        Kh <- 0.5; n <- 1
        H <- P^n / (Kh^n + P^n)
        write.csv(H, '{pfx}_hill.csv', row.names=FALSE)
        """
    )
    r = np.loadtxt(f"{pfx}_hill.csv", delimiter=",", skiprows=1).reshape(6, 3, 3)
    py = hill(product, kh=0.5, n=1.0)
    assert float(np.max(np.abs(py - r))) < 1e-12


@pytest.mark.skipif(not Path(Rscript).is_file(), reason="R missing")
def test_trimean_matches_r():
    TMP.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(4)
    x = rng.normal(size=40)
    vec = ",".join(f"{v:.17g}" for v in x)
    out = TMP / f"tm_{uuid.uuid4().hex}.csv"
    _run_r(
        f"""
        suppressPackageStartupMessages(library(CellChat))
        x <- c({vec})
        write.csv(triMean(x), '{out}', row.names=FALSE)
        """
    )
    r = float(np.loadtxt(out, delimiter=",", skiprows=1))
    py = float(tri_mean(x))
    assert abs(py - r) < 1e-10
    out.unlink(missing_ok=True)


@pytest.mark.skipif(not Path(Rscript).is_file(), reason="R missing")
def test_bootstrap_p_matches_r_loop():
    TMP.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(5)
    n_lr, n_c, n_boot = 4, 3, 20
    lig = rng.random((n_lr, n_c))
    rec = rng.random((n_lr, n_c))
    lig_b = rng.random((n_boot, n_lr, n_c))
    rec_b = rng.random((n_boot, n_lr, n_c))
    pfx = TMP / f"boot_{uuid.uuid4().hex}"
    np.savetxt(f"{pfx}_L.csv", lig, delimiter=",")
    np.savetxt(f"{pfx}_R.csv", rec, delimiter=",")
    np.savetxt(f"{pfx}_Lb.csv", lig_b.reshape(n_boot * n_lr, n_c), delimiter=",")
    np.savetxt(f"{pfx}_Rb.csv", rec_b.reshape(n_boot * n_lr, n_c), delimiter=",")
    _run_r(
        f"""
        Kh <- 0.5; n <- 1
        L <- as.matrix(read.csv('{pfx}_L.csv', header=FALSE))
        R <- as.matrix(read.csv('{pfx}_R.csv', header=FALSE))
        Lb <- as.matrix(read.csv('{pfx}_Lb.csv', header=FALSE))
        Rb <- as.matrix(read.csv('{pfx}_Rb.csv', header=FALSE))
        nLR <- nrow(L); nC <- ncol(L); nboot <- {n_boot}
        Prob <- array(0, c(nC, nC, nLR))
        Pval <- array(0, c(nC, nC, nLR))
        for (i in 1:nLR) {{
          dataLR <- crossprod(matrix(L[i,], nrow=1), matrix(R[i,], nrow=1))
          Pnull <- dataLR^n / (Kh^n + dataLR^n)
          Prob[,,i] <- Pnull
          Pnullv <- as.vector(Pnull)
          Pboot <- sapply(1:nboot, function(nE) {{
            row <- (nE-1)*nLR + i
            dataLRB <- crossprod(matrix(Lb[row,], nrow=1), matrix(Rb[row,], nrow=1))
            as.vector(dataLRB^n / (Kh^n + dataLRB^n))
          }}, simplify = FALSE)
          Pboot <- matrix(unlist(Pboot), nrow=length(Pnullv), ncol=nboot)
          p <- rowSums(Pboot - Pnullv > 0) / nboot
          Pval[,,i] <- matrix(p, nC, nC)
        }}
        Pval[Prob == 0] <- 1
        for (i in 1:nLR) {{
          write.csv(Prob[,,i], paste0('{pfx}_prob_', i, '.csv'), row.names=FALSE)
          write.csv(Pval[,,i], paste0('{pfx}_pval_', i, '.csv'), row.names=FALSE)
        }}
        """
    )
    py_prob, py_pval = bootstrap_pvalues(lig, rec, lig_b, rec_b, kh=0.5, n=1.0)
    for i in range(n_lr):
        r_prob = np.loadtxt(f"{pfx}_prob_{i + 1}.csv", delimiter=",", skiprows=1)
        r_pval = np.loadtxt(f"{pfx}_pval_{i + 1}.csv", delimiter=",", skiprows=1)
        assert float(np.max(np.abs(py_prob[i] - r_prob))) < 1e-12
        assert float(np.max(np.abs(py_pval[i] - r_pval))) < 1e-15
