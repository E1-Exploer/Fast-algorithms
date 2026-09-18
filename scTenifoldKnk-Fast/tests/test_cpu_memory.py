"""Small independent references for the CPU/memory rewrites."""

import numpy as np
import pytest

from sctenifoldknkfast import (
    apply_knockout,
    cpm_normalization,
    manifold_alignment_knk,
    sc_tenifold_knk_many,
    strict_direction,
)
from sctenifoldknkfast.manifold_knk import _reference_stats, _structured_operator, _take_square


def _dense_reference(x, y):
    """Official formula, independent of both Fast operator implementations."""
    n = len(x)
    mu = 0.9 * (np.sum(x + 1.0) + np.sum(y + 1.0)) / (2 * n)
    adjacency = np.block([[x + 1, mu * np.eye(n)], [mu * np.eye(n), y + 1]])
    np.fill_diagonal(adjacency, 0)
    return np.diag(adjacency.sum(axis=0)) - adjacency, mu


def test_square_subset_reuses_only_complete_c_order():
    x = np.arange(25, dtype=float).reshape(5, 5)
    assert np.shares_memory(_take_square(x, np.arange(5)), x)
    for indices in (np.array([1, 0, 2, 3, 4]), np.array([1, 3])):
        selected = _take_square(x, indices)
        np.testing.assert_array_equal(selected, x[np.ix_(indices, indices)])
        assert not np.shares_memory(selected, x)
    selected = _take_square(x.T, np.arange(5))
    assert selected.flags.c_contiguous
    np.testing.assert_array_equal(selected, x.T)


@pytest.mark.parametrize("symmetric", [False, True])
def test_shared_wt_row_knockout_matches_independent_laplacian(symmetric):
    rng = np.random.default_rng(43)
    x = rng.normal(scale=0.2, size=(13, 13))
    if symmetric:
        x = (x + x.T) / 2
    before = x.copy()
    stats = _reference_stats(x)
    for index in (0, 6, 12):
        y = x.copy()
        y[index] = 0
        laplacian, mu = _dense_reference(x, y)
        ordinary, ordinary_mu, _ = _structured_operator(x, y)
        shared, shared_mu, is_symmetric = _structured_operator(
            x, y, reference=stats, knockout_row=index
        )
        vectors = rng.normal(size=(26, 3))
        for vector in vectors.T:
            np.testing.assert_allclose(shared @ vector, laplacian @ vector, atol=3e-14)
            np.testing.assert_allclose(ordinary @ vector, laplacian @ vector, atol=3e-14)
        np.testing.assert_allclose([ordinary_mu, shared_mu], mu, atol=3e-14)
        assert is_symmetric == bool(
            np.allclose(x, x.T, rtol=0, atol=1e-12)
            and np.allclose(y, y.T, rtol=0, atol=1e-12)
        )
    np.testing.assert_array_equal(x, before)


def test_zero_knockout_row_preserves_symmetric_solver():
    x = np.eye(6)
    y = x.copy()
    y[2] = 0
    _, _, symmetric = _structured_operator(x, y, reference=_reference_stats(x), knockout_row=2)
    assert symmetric  # Nonzero diagonal does not break symmetry after row KO.


@pytest.mark.parametrize("lam", [0.0, 0.4, 1.0])
def test_blocked_direction_is_bitwise_original_formula(lam):
    rng = np.random.default_rng(45)
    x = rng.normal(size=(263, 263)).T  # Cross block boundaries, non-C layout.
    x[0, 1], x[1, 0] = 0.25, -0.25  # Equal magnitudes must both survive.
    original = x.copy()
    kept = np.where(np.abs(x) < np.abs(x.T), 0.0, x)
    expected = kept if lam == 1 else (1 - lam) * x + lam * kept
    result = strict_direction(x, lam)
    np.testing.assert_array_equal(result, expected)
    np.testing.assert_array_equal(x, original)
    assert not np.shares_memory(result, x)


def test_cpm_matches_two_allocation_formula_without_mutating_input():
    x = np.arange(1, 121, dtype=float).reshape(10, 12).T
    original = x.copy()
    np.testing.assert_array_equal(cpm_normalization(x), x / x.sum(axis=0) * 1e6)
    np.testing.assert_array_equal(x, original)


def test_generic_alignment_preserves_reordered_intersection():
    rng = np.random.default_rng(48)
    x = rng.normal(scale=0.1, size=(12, 12))
    x = (x + x.T) / 2
    names = np.array([f"g{i}" for i in range(12)])
    permutation = np.array([8, 3, 9, 2, 5, 0, 11, 6, 4, 1, 10, 7])
    y = x * 0.8
    dense, _ = manifold_alignment_knk(x, y, d=2, backend="dense", x_genes=names, y_genes=names)
    result, info = manifold_alignment_knk(
        x, y[np.ix_(permutation, permutation)], d=2,
        backend="structured", x_genes=names, y_genes=names[permutation],
    )
    for col in range(2):
        result[:, col] *= -1 if result[:, col] @ dense[:, col] < 0 else 1
    np.testing.assert_allclose(result, dense, atol=2e-11)
    np.testing.assert_array_equal(info["shared_genes"], names)


def test_supplied_networks_skip_cpm_and_batch_shares_wt(monkeypatch):
    import sctenifoldknkfast.pipeline as pipeline

    rng = np.random.default_rng(13)
    counts = rng.poisson(2.0, size=(24, 40)).astype(float) + 0.2
    names = np.array([f"g{i}" for i in range(24)])
    nets = pipeline.make_networks(
        cpm_normalization(counts), names, n_net=2, n_cells=22,
        n_comp=3, q=0.7, backend="secular", seed=3, n_jobs=1,
    )

    def unexpected_cpm(*args):
        raise AssertionError("fixed network replay must not allocate normalized counts")

    monkeypatch.setattr(pipeline, "cpm_normalization", unexpected_cpm)
    results = sc_tenifold_knk_many(
        counts, ["g1", "g4"], gene_names=names, networks=nets, n_jobs=1,
        td_k=2, td_max_iter=15, seed=3, manifold_backend="structured",
    )
    assert results[0].wild_type is results[1].wild_type
    assert results[0].networks is None
    for gene, result in zip(("g1", "g4"), results):
        expected_ko = apply_knockout(result.wild_type, gene, names)
        np.testing.assert_array_equal(result.knockout, expected_ko)
        dense, _ = manifold_alignment_knk(
            result.wild_type, expected_ko, x_genes=names, y_genes=names, backend="dense"
        )
        aligned = result.manifold.copy()
        for col in range(2):
            aligned[:, col] *= -1 if aligned[:, col] @ dense[:, col] < 0 else 1
        np.testing.assert_allclose(aligned, dense, atol=2e-11)
