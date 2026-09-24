"""0.3.1 vs frozen 0.3.0 numerics (secular chunks, Box–Cox)."""

from __future__ import annotations

import numpy as np

from sctenifoldfast.dregulation import z_from_distances
from sctenifoldfast import (
    boxcox_lambda_mass,
    make_networks,
    pcr_coefficients_secular,
    secular_batch_threadpool_workers,
    secular_topr_batch,
    select_pcnet_backend,
    standardize_like_r,
)
from sctenifoldfast.secular import _secular_topr_batch_serial


def test_secular_threadpool_matches_serial_bitwise():
    rng = np.random.default_rng(21)
    cells, genes, n_comp = 40, 80, 3
    X = rng.normal(size=(cells, genes))
    gram = X @ X.T
    values, basis = np.linalg.eigh(gram)
    values = values[::-1].copy()
    basis = np.ascontiguousarray(basis[:, ::-1])
    z = basis.T @ X
    serial = _secular_topr_batch_serial(values, z, n_comp)
    threaded = secular_topr_batch(values, z, n_comp, n_jobs=4)
    assert secular_batch_threadpool_workers(genes) >= 1
    np.testing.assert_array_equal(serial[0], threaded[0])
    np.testing.assert_array_equal(serial[1], threaded[1])


def test_pcr_secular_n_jobs_matches_serial():
    rng = np.random.default_rng(4)
    raw = rng.poisson(2.0, size=(60, 35)).astype(np.float64) + 0.2
    X = standardize_like_r(raw)
    a = pcr_coefficients_secular(X, 3, n_jobs=1)
    b = pcr_coefficients_secular(X, 3, n_jobs=4)
    np.testing.assert_array_equal(a, b)


def test_boxcox_matches_python_loop():
    rng = np.random.default_rng(9)
    values = rng.uniform(0.05, 2.5, size=40)
    grid = np.linspace(-2.0, 2.0, 1000)
    grid = grid[grid != 0.0]
    log_y = np.log(values)
    gm = float(np.exp(np.mean(log_y)))
    n = values.size
    best_ll = -np.inf
    best = None
    for lam in grid:
        transformed = (np.power(values, lam) - 1.0) / lam
        transformed = transformed / (gm ** (lam - 1.0))
        centered = transformed - transformed.mean()
        rss = float(np.dot(centered, centered))
        if rss <= 0.0 or not np.isfinite(rss):
            continue
        loglik = -0.5 * n * np.log(rss / n)
        if loglik > best_ll:
            best_ll = loglik
            best = float(lam)
    observed = boxcox_lambda_mass(values)
    assert observed is not None and best is not None
    assert observed == best


def test_solver_floor_erases_ulp_gap_in_z():
    rng = np.random.default_rng(3)
    base = np.concatenate([
        rng.uniform(1e-4, 2e-3, size=28),
        np.full(12, 1e-16),
    ])
    other = base.copy()
    other[-12:] = rng.uniform(0.4e-16, 1.1e-16, size=12)
    assert np.max(np.abs(base - other)) < 1e-15
    np.testing.assert_allclose(z_from_distances(base), z_from_distances(other), atol=1e-12, rtol=0)


def test_auto_skips_gpu_in_threadpool_shape():
    # 400 genes × 500 cells is the pack Medium cap; auto+CUDA used to pick
    # GPU inside make_networks and race torch's LAPACK lazy wrapper.
    assert (
        select_pcnet_backend(
            "auto", n_samples=500, n_genes=400, n_comp=3, allow_gpu=False
        )
        == "secular"
    )


def test_make_networks_seed_reproducible():
    rng = np.random.default_rng(21)
    counts = rng.poisson(2.0, size=(24, 40)).astype(np.float64) + 0.3
    names = np.array([f"g{i}" for i in range(24)], dtype=object)
    a = make_networks(counts, names, n_net=3, n_cells=20, n_comp=3, q=0.8, seed=21)
    b = make_networks(counts, names, n_net=3, n_cells=20, n_comp=3, q=0.8, seed=21)
    assert len(a) == 3
    np.testing.assert_array_equal(a[0], b[0])
    np.testing.assert_array_equal(a[2], b[2])


def test_make_networks_threaded_matches_serial():
    rng = np.random.default_rng(21)
    counts = rng.poisson(2.0, size=(36, 50)).astype(np.float64) + 0.3
    names = np.array([f"g{i}" for i in range(36)], dtype=object)
    draws = [rng.choice(50, size=30, replace=True) for _ in range(4)]
    serial = make_networks(
        counts, names, n_net=4, n_cells=30, n_comp=3, q=0.8,
        cell_indices=draws, n_jobs=1,
    )
    threaded = make_networks(
        counts, names, n_net=4, n_cells=30, n_comp=3, q=0.8,
        cell_indices=draws, n_jobs=4,
    )
    for a, b in zip(serial, threaded):
        np.testing.assert_array_equal(a, b)
