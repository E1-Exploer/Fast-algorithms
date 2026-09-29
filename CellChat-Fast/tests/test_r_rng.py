from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
import uuid
from pathlib import Path

import numpy as np
import pytest

from cellchatfast.r_rng import RGenerator, replicate_sample_int

Rscript = os.environ.get("CELLCHATFAST_RSCRIPT") or shutil.which("Rscript") or "/root/data/conda_envs/NMU_Doctor_F_r453/bin/Rscript"
TMP = Path(os.environ.get("CELLCHATFAST_TEST_TMP", str(Path(tempfile.gettempdir()) / "cellchatfast-tests")))


def _run_r(code: str) -> None:
    TMP.mkdir(parents=True, exist_ok=True)
    path = TMP / f"cc_rng_{uuid.uuid4().hex}.R"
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


def test_runif_matches_r_set_seed_21():
    rng = RGenerator(21)
    py = np.array([rng.unif_rand() for _ in range(5)])
    # R 4.5.3 Mersenne-Twister after set.seed(21)
    ref = np.array(
        [0.7861149271484464, 0.25244559557177126, 0.6992523034568876, 0.18446075334213674, 0.9596138256601989]
    )
    np.testing.assert_allclose(py, ref, atol=1e-15, rtol=0)


def test_sample_int_matches_known_r_vectors():
    np.testing.assert_array_equal(RGenerator(21).sample_int(10) + 1, [1, 3, 10, 2, 5, 9, 6, 7, 4, 8])
    np.testing.assert_array_equal(RGenerator(1).sample_int(8) + 1, [1, 4, 8, 2, 6, 3, 7, 5])
    py = replicate_sample_int(5, 2, seed=21) + 1
    np.testing.assert_array_equal(py, np.array([[1, 5], [3, 3], [5, 4], [2, 2], [4, 1]]))


@pytest.mark.skipif(not Path(Rscript).is_file(), reason="R missing")
def test_replicate_sample_int_matches_r_n1000():
    TMP.mkdir(parents=True, exist_ok=True)
    out = TMP / f"perm_{uuid.uuid4().hex}.csv"
    _run_r(
        f"""
        set.seed(21)
        p <- replicate(4L, sample.int(1000L, size = 1000L))
        write.table(p, '{out}', sep=',', row.names=FALSE, col.names=FALSE)
        """
    )
    r = np.loadtxt(out, delimiter=",", dtype=int)
    py = replicate_sample_int(1000, 4, seed=21) + 1
    np.testing.assert_array_equal(py, r)
    out.unlink(missing_ok=True)


@pytest.mark.skipif(not Path(Rscript).is_file(), reason="R missing")
def test_cluster_means_boot_labels_match_cellchat_sample_int():
    from cellchatfast import cluster_means, tri_mean

    TMP.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(7)
    n_g, n_cells, n_c, n_boot = 6, 40, 4, 5
    data = rng.random((n_g, n_cells)) + 0.01
    labels = np.repeat(np.arange(n_c), n_cells // n_c).astype(np.int32)
    pfx = TMP / f"cm_{uuid.uuid4().hex}"
    np.savetxt(f"{pfx}_data.csv", data, delimiter=",")
    np.savetxt(f"{pfx}_lab.csv", labels, delimiter=",", fmt="%d")
    _run_r(
        f"""
        suppressPackageStartupMessages(library(CellChat))
        data.use <- as.matrix(read.csv('{pfx}_data.csv', header=FALSE))
        group <- factor(scan('{pfx}_lab.csv', what=integer(), sep=',', quiet=TRUE))
        nC <- ncol(data.use); nboot <- {n_boot}
        set.seed(1L)
        permutation <- replicate(nboot, sample.int(nC, size = nC))
        for (nE in 1:nboot) {{
          groupboot <- group[permutation[, nE]]
          avg <- aggregate(t(data.use), list(groupboot), FUN = triMean)
          avg <- t(avg[, -1])
          write.csv(avg, paste0('{pfx}_boot_', nE, '.csv'), row.names=FALSE)
        }}
        """
    )
    _obs, boot, _names = cluster_means(data, labels, n_boot=n_boot, seed=1)
    for b in range(n_boot):
        r = np.loadtxt(f"{pfx}_boot_{b + 1}.csv", delimiter=",", skiprows=1)
        assert float(np.max(np.abs(boot[b] - r))) < 1e-12


def _cluster_means_mask_loop(expression, labels, *, n_boot=100, seed=1):
    """Original Fast: per-cluster boolean-mask copies + serial boot triMean."""
    from cellchatfast.prob import tri_mean
    from cellchatfast.r_rng import RGenerator

    data = np.asarray(expression, dtype=np.float64)
    groups = np.asarray(labels)
    names, inverse = np.unique(groups, return_inverse=True)
    n_c = names.size
    n_g, n_cells = data.shape
    obs = np.empty((n_g, n_c), dtype=np.float64)
    for c in range(n_c):
        obs[:, c] = tri_mean(data[:, inverse == c], axis=1)
    rng = RGenerator(int(seed))
    boot = np.empty((int(n_boot), n_g, n_c), dtype=np.float64)
    for b in range(int(n_boot)):
        shuffled = inverse[rng.sample_int(n_cells, n_cells)]
        for c in range(n_c):
            boot[b, :, c] = tri_mean(data[:, shuffled == c], axis=1)
    return obs, boot, names


def test_cluster_means_matches_mask_loop_equal_and_unequal():
    from cellchatfast import cluster_means

    rng = np.random.default_rng(21)
    data = rng.random((12, 37)) + 0.01
    labels = np.array([0, 0, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 3, 0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3, 1, 1, 2, 0, 3, 3, 2, 1, 0, 0, 2])
    assert labels.size == 37
    obs_new, boot_new, names_new = cluster_means(data, labels, n_boot=7, seed=21)
    obs_old, boot_old, names_old = _cluster_means_mask_loop(data, labels, n_boot=7, seed=21)
    np.testing.assert_array_equal(names_new, names_old)
    assert float(np.max(np.abs(obs_new - obs_old))) <= 1e-12
    assert float(np.max(np.abs(boot_new - boot_old))) <= 1e-12

    equal = np.repeat(np.arange(4), 10)
    data_eq = rng.random((8, 40)) + 0.01
    obs_new, boot_new, _ = cluster_means(data_eq, equal, n_boot=5, seed=21)
    obs_old, boot_old, _ = _cluster_means_mask_loop(data_eq, equal, n_boot=5, seed=21)
    assert float(np.max(np.abs(obs_new - obs_old))) <= 1e-12
    assert float(np.max(np.abs(boot_new - boot_old))) <= 1e-12


@pytest.mark.parametrize("workers", [1, 3])
@pytest.mark.parametrize("n_cells", [60, 61])
def test_workspace_tiling_preserves_quantiles_and_input(monkeypatch, workers, n_cells):
    from cellchatfast import cluster_means

    monkeypatch.setenv("CELLCHATFAST_BOOT_WORKERS", str(workers))
    rng = np.random.default_rng(19)
    data = rng.integers(0, 20, size=(57, n_cells)).astype(float)
    data[:, ::3] = 0
    data.setflags(write=False)
    labels = np.arange(n_cells) % 4
    reference = _cluster_means_mask_loop(data, labels, n_boot=7, seed=1)
    # Force both gene and bootstrap boundaries, including unequal groups.
    for memory_mb in (0.003, 128.0):
        actual = cluster_means(data, labels, n_boot=7, seed=1,
                               working_memory_mb=memory_mb)
        for expected, result in zip(reference, actual):
            np.testing.assert_array_equal(result, expected)


def test_simple_gene_prefilter_keeps_duplicate_lookup_and_outputs(monkeypatch):
    from cellchatfast import bootstrap_pvalues, commun_prob_simple

    monkeypatch.setenv("CELLCHATFAST_BOOT_WORKERS", "2")
    rng = np.random.default_rng(23)
    data = rng.integers(0, 30, size=(15, 41)).astype(float)[:, ::-1]
    original = data.copy()
    labels = np.arange(41) % 4
    names = np.array([f"g{i}" for i in range(15)])
    names[12] = "g2"  # Existing APIs resolve duplicate names to the last row.
    ligands = np.array(["g2", "g5", "g2"])
    receptors = np.array(["g7", "g1", "g7"])
    obs, boot, clusters = _cluster_means_mask_loop(data, labels, n_boot=7, seed=1)
    expected = bootstrap_pvalues(obs[[12, 5, 12]], obs[[7, 1, 7]],
                                 boot[:, [12, 5, 12]], boot[:, [7, 1, 7]])
    actual = commun_prob_simple(data, labels, ligands, receptors, names,
                                n_boot=7, seed=1, working_memory_mb=0.002)
    np.testing.assert_array_equal(actual.prob, expected[0])
    np.testing.assert_array_equal(actual.pval, expected[1])
    np.testing.assert_array_equal(actual.cluster_names, clusters)
    np.testing.assert_array_equal(data, original)
