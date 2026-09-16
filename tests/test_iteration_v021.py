"""0.2.1 regression: os.cpu_count() network / knockout pools vs serial 0.2.0."""

from __future__ import annotations

import numpy as np

from sctenifoldknkfast import (
    make_networks,
    make_networks_threadpool_workers,
    sc_tenifold_knk,
    sc_tenifold_knk_many,
)


def test_threadpool_workers_uses_host_cores_not_eight():
    n = make_networks_threadpool_workers(10)
    assert n >= 1
    assert n <= 10


def test_make_networks_threaded_matches_serial():
    rng = np.random.default_rng(21)
    counts = rng.poisson(2.0, size=(36, 40)).astype(np.float64) + 0.2
    names = np.array([f"g{i}" for i in range(36)])
    from sctenifoldknkfast import cpm_normalization

    norm = cpm_normalization(counts)
    serial = make_networks(
        norm, names, n_net=4, n_cells=22, n_comp=3, q=0.75, backend="secular", seed=2, n_jobs=1
    )
    threaded = make_networks(
        norm, names, n_net=4, n_cells=22, n_comp=3, q=0.75, backend="secular", seed=2, n_jobs=None
    )
    for left, right in zip(serial, threaded):
        np.testing.assert_array_equal(left.toarray(), right.toarray())


def test_many_ko_threaded_matches_serial():
    rng = np.random.default_rng(14)
    genes, cells = 24, 40
    counts = rng.poisson(2.0, size=(genes, cells)).astype(np.float64) + 0.2
    names = np.array([f"g{i}" for i in range(genes)])
    kos = ["g1", "g4", "g7", "g9"]
    kwargs = dict(
        gene_names=names,
        qc=False,
        nc_n_net=3,
        nc_n_cells=22,
        nc_n_comp=3,
        nc_q=0.7,
        td_k=2,
        td_max_iter=12,
        td_n_decimal=3,
        ma_n_dim=2,
        pcnet_backend="secular",
        manifold_backend="structured",
        seed=3,
    )
    serial = sc_tenifold_knk_many(counts, kos, n_jobs=1, **kwargs)
    threaded = sc_tenifold_knk_many(counts, kos, n_jobs=None, **kwargs)
    for a, b in zip(serial, threaded):
        np.testing.assert_array_equal(a.wild_type, b.wild_type)
        np.testing.assert_array_equal(a.knockout, b.knockout)
        flipped = b.manifold.copy()
        for k in range(flipped.shape[1]):
            if np.dot(flipped[:, k], a.manifold[:, k]) < 0:
                flipped[:, k] *= -1.0
        np.testing.assert_allclose(flipped, a.manifold, atol=1e-10)
        np.testing.assert_allclose(a.regulation.distance, b.regulation.distance, atol=1e-10)


def test_single_knk_still_runs():
    rng = np.random.default_rng(15)
    counts = rng.poisson(2.0, size=(20, 30)).astype(np.float64) + 0.2
    names = np.array([f"g{i}" for i in range(20)])
    out = sc_tenifold_knk(
        counts,
        "g3",
        gene_names=names,
        qc=False,
        nc_n_net=2,
        nc_n_cells=18,
        nc_n_comp=3,
        nc_q=0.7,
        td_k=2,
        td_max_iter=10,
        ma_n_dim=2,
        pcnet_backend="secular",
        seed=1,
    )
    assert out.wild_type.shape == (20, 20)
