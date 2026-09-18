"""Regressions for memory scheduling without changing network definitions."""

import importlib
import threading
import weakref

import numpy as np
import pytest
from scipy import sparse

from sctenifoldfast.pcnet import _assemble_network, apply_prior_soft_constraint
from sctenifoldfast.utils import _symmetrize_owned, _take_rows, _take_square

networks_module = importlib.import_module("sctenifoldfast.networks")
pipeline_module = importlib.import_module("sctenifoldfast.pipeline")
manifold_module = importlib.import_module("sctenifoldfast.manifold")


@pytest.mark.parametrize("symmetric", [False, True])
@pytest.mark.parametrize("q", [0.0, 0.8, 1.0])
@pytest.mark.parametrize("with_prior", [False, True])
def test_owned_postprocess_matches_original_expression(symmetric, q, with_prior):
    rng = np.random.default_rng(4)
    coefficients = rng.normal(size=(270, 270))
    mask = rng.integers(0, 3, size=coefficients.shape).astype(float) if with_prior else None
    original = coefficients.copy()
    np.fill_diagonal(original, 0.0)
    if symmetric:
        original = 0.5 * (original + original.T)
    original = original / np.max(np.abs(original))
    expected = apply_prior_soft_constraint(original, mask, q)
    actual = _assemble_network(
        coefficients, gene_names=None, scale_scores=True,
        symmetric=symmetric, q=q, prior_mask=mask,
    )
    assert actual is coefficients
    np.testing.assert_array_equal(actual, expected)


def test_public_prior_filter_still_preserves_input_for_active_quantile():
    matrix = np.arange(16, dtype=float).reshape(4, 4)
    before = matrix.copy()
    result = apply_prior_soft_constraint(matrix, None, 0.8)
    np.testing.assert_array_equal(matrix, before)
    assert not np.shares_memory(result, matrix)


def test_sparse_conversion_happens_inside_each_network_task(monkeypatch):
    counts = np.ones((5, 8), dtype=float)
    counts[1] = 0.0
    calls = []

    def fake_pcnet(data, **kwargs):
        n = data.shape[0]
        result = np.arange(n * n, dtype=float).reshape(n, n)
        result[result % 3 != 0] = 0.0
        return result, "secular"

    original_embed = networks_module._embed_sparse_network

    def observed_embed(*args):
        calls.append(threading.current_thread().name)
        return original_embed(*args)

    monkeypatch.setattr(networks_module, "pcnet", fake_pcnet)
    monkeypatch.setattr(networks_module, "_embed_sparse_network", observed_embed)
    args = dict(n_net=3, n_cells=6, n_comp=2, seed=1, n_jobs=2)
    dense = networks_module.make_networks(counts, **args)
    compact = networks_module.make_networks(counts, as_sparse=True, **args)
    assert len(calls) == 3
    assert all(name != threading.main_thread().name for name in calls)
    for full, stored in zip(dense, compact):
        assert sparse.isspmatrix_csr(stored)
        np.testing.assert_array_equal(stored.toarray(), full)
        assert stored[1].nnz == 0


def test_working_memory_limits_parallel_networks_without_backend_change(monkeypatch):
    calls = []

    def fake_pcnet(data, **kwargs):
        calls.append((threading.current_thread().name, kwargs["allow_gpu"], kwargs["n_jobs"]))
        return np.zeros((data.shape[0], data.shape[0])), "secular"

    monkeypatch.setattr(networks_module, "pcnet", fake_pcnet)
    result = networks_module.make_networks(
        np.ones((5, 8)), n_net=3, n_cells=6, n_comp=2,
        n_jobs=3, as_sparse=True, working_memory_mb=0.001,
    )
    assert len(result) == 3
    assert all(item == (threading.main_thread().name, False, 1) for item in calls)
    assert networks_module._memory_limited_workers(10, 10000, 500, 3, 4096) == 1


@pytest.mark.parametrize("keep_networks", [False, True])
def test_pipeline_releases_each_condition_and_keeps_return_contract(monkeypatch, keep_networks):
    stages = []
    references = []

    def fake_networks(data, names, **kwargs):
        if references:
            assert all((ref() is not None) == keep_networks for ref in references)
        stages.append("networks")
        assert kwargs["as_sparse"] == (not keep_networks)
        assert kwargs["working_memory_mb"] == 123.0
        values = [np.eye(4), np.eye(4) * 2]
        if kwargs["as_sparse"]:
            values = [sparse.csr_matrix(value) for value in values]
        references.extend(weakref.ref(value) for value in values)
        return values

    def fake_cp(values, **kwargs):
        stages.append("cp")
        return np.arange(16, dtype=float).reshape(4, 4).copy()

    def fake_manifold(x, y, **kwargs):
        stages.append("manifold")
        assert all((ref() is not None) == keep_networks for ref in references)
        return np.zeros((8, 2)), {"row_names": np.arange(8)}

    monkeypatch.setattr(pipeline_module, "make_networks", fake_networks)
    monkeypatch.setattr(pipeline_module, "tensor_decomposition_fast", fake_cp)
    monkeypatch.setattr(pipeline_module, "manifold_alignment", fake_manifold)
    monkeypatch.setattr(pipeline_module, "d_regulation", lambda *args, **kwargs: None)
    result = pipeline_module.sc_tenifold_net(
        np.ones((4, 8)), np.ones((4, 8)), keep_networks=keep_networks,
        working_memory_mb=123.0,
    )
    assert stages == ["networks", "cp", "networks", "cp", "manifold"]
    for values in (result.networks_x, result.networks_y):
        if keep_networks:
            assert len(values) == 2
            assert all(isinstance(value, np.ndarray) for value in values)
        else:
            assert values is None


def test_shared_indices_reuse_only_identical_order():
    matrix = np.arange(25, dtype=float).reshape(5, 5)
    matrix.flags.writeable = False
    indices = np.arange(5)
    assert np.shares_memory(_take_rows(matrix, indices), matrix)
    assert np.shares_memory(_take_square(matrix, indices), matrix)
    duplicate_indices = np.array([1, 1, 3, 0])
    np.testing.assert_array_equal(_take_rows(matrix, duplicate_indices), matrix[duplicate_indices])
    np.testing.assert_array_equal(
        _take_square(matrix, duplicate_indices),
        matrix[np.ix_(duplicate_indices, duplicate_indices)],
    )


def test_sparse_pipeline_matches_retained_dense_networks_with_shared_random_inputs():
    rng = np.random.default_rng(17)
    x = rng.poisson(3, size=(18, 30)).astype(float) + 0.2
    y = rng.poisson(4, size=(18, 30)).astype(float) + 0.2
    draws_x = [rng.integers(0, 30, size=20) for _ in range(2)]
    draws_y = [rng.integers(0, 30, size=20) for _ in range(2)]
    init_x = (rng.normal(size=(18, 2)), rng.normal(size=(18, 2)), rng.normal(size=(2, 2)))
    init_y = (rng.normal(size=(18, 2)), rng.normal(size=(18, 2)), rng.normal(size=(2, 2)))
    kwargs = dict(
        nc_n_net=2, nc_n_cells=20, nc_n_comp=2, nc_q=0.3,
        td_k=2, td_n_decimal=3, td_max_iter=8, td_init_x=init_x,
        td_init_y=init_y, cell_indices_x=draws_x, cell_indices_y=draws_y,
        ma_n_dim=2, pcnet_backend="direct", manifold_backend="dense", n_jobs=1,
    )
    compact = pipeline_module.sc_tenifold_net(x, y, **kwargs)
    retained = pipeline_module.sc_tenifold_net(x, y, keep_networks=True, **kwargs)
    np.testing.assert_array_equal(compact.tensor_x, retained.tensor_x)
    np.testing.assert_array_equal(compact.tensor_y, retained.tensor_y)
    np.testing.assert_array_equal(compact.manifold, retained.manifold)
    np.testing.assert_array_equal(compact.regulation.distance, retained.regulation.distance)


def test_manifold_preserves_duplicate_and_reordered_name_mapping(monkeypatch):
    x = np.arange(16, dtype=float).reshape(4, 4)
    y = x + 10
    x.flags.writeable = False
    y.flags.writeable = False
    expected_x = x[np.ix_([2, 1, 2, 3], [2, 1, 2, 3])]
    expected_y = y[np.ix_([2, 3, 2, 0], [2, 3, 2, 0])]

    def fake_eigs(a, b, k):
        np.testing.assert_array_equal(a, expected_x)
        np.testing.assert_array_equal(b, expected_y)
        return np.arange(1, k + 1, dtype=float), np.eye(8, k)

    monkeypatch.setattr(manifold_module, "_eigs_structured", fake_eigs)
    _, info = manifold_module.manifold_alignment(
        x, y, x_genes=["a", "b", "a", "c"],
        y_genes=["c", "a", "a", "b"], d=2, backend="structured",
    )
    assert info["shared_genes"].tolist() == ["a", "b", "a", "c"]


def test_blocked_symmetry_preserves_full_expression_and_nan_rule():
    rng = np.random.default_rng(9)
    matrix = rng.normal(size=(270, 270))
    expected = 0.5 * (matrix + matrix.T)
    actual = _symmetrize_owned(matrix.copy())
    np.testing.assert_array_equal(actual, expected)
    assert manifold_module._is_symmetric_pair(actual, actual)
    actual[0, 0] = np.nan
    assert not manifold_module._is_symmetric_pair(actual, actual)
