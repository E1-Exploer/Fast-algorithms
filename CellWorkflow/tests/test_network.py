"""Cross-package equivalence and actual omitted GRN work."""

from collections import Counter
import importlib

import numpy as np
import pytest

from cellworkflow.network import run_network_separate, run_network_workflow
from sctenifoldfast import compare_tensor_networks
from sctenifoldknkfast import knockout_tensor_network, strict_direction


def _record_work(monkeypatch):
    counts = Counter()
    quantiles = []
    for module_name in (
        "cellworkflow.network", "sctenifoldfast.pipeline",
        "sctenifoldknkfast.pipeline",
    ):
        module = importlib.import_module(module_name)
        for name in ("cpm_normalization", "make_networks", "tensor_decomposition_fast"):
            original = getattr(module, name)

            def counted(*args, _original=original, _name=name, **kwargs):
                counts[_name] += 1
                if _name == "make_networks":
                    quantiles.append(kwargs["q"])
                return _original(*args, **kwargs)

            monkeypatch.setattr(module, name, counted)
    return counts, quantiles


def _assert_regulation_equal(left, right):
    np.testing.assert_array_equal(left.gene, right.gene)
    for name in ("distance", "z", "fc", "p_value", "p_adj"):
        if hasattr(left, name):
            np.testing.assert_allclose(
                getattr(left, name), getattr(right, name), atol=1e-10, rtol=1e-10,
            )


@pytest.mark.parametrize("nc_lambda", [0.0, 0.6])
def test_shared_network_matches_independent_batched_execution(monkeypatch, nc_lambda):
    counts, quantiles = _record_work(monkeypatch)
    rng = np.random.default_rng(21)
    x = rng.poisson(2, size=(24, 40)).astype(float)
    y = rng.poisson(2, size=(24, 38)).astype(float)
    # Preserve full named universe while an unexpressed row is excluded
    # inside PCR and embedded again by both packages.
    x[-1] = 0
    names = np.array([f"g{i}" for i in range(24)])
    kos = ["g1", "g4", "g7"]
    samples_x = [rng.choice(40, size=26, replace=True) for _ in range(3)]
    samples_y = [rng.choice(38, size=26, replace=True) for _ in range(3)]
    settings = dict(
        pcnet_q=0.75, td_n_decimal=3, nc_n_net=3, nc_n_cells=26,
        nc_n_comp=3, td_k=2, td_max_iter=15, nc_lambda=nc_lambda,
        net_ma_n_dim=2, knk_ma_n_dim=2, pcnet_backend="secular",
        manifold_backend="dense", seed=21, n_jobs=1,
        cell_indices_x=samples_x, cell_indices_y=samples_y,
    )
    independent = run_network_separate(x, y, names, kos, **settings)
    assert counts == {
        "cpm_normalization": 3, "make_networks": 3,
        "tensor_decomposition_fast": 3,
    }
    assert quantiles == [0.75] * 3
    counts.clear()
    quantiles.clear()
    shared = run_network_workflow(x, y, names, kos, **settings)
    assert counts == {
        "cpm_normalization": 2, "make_networks": 2,
        "tensor_decomposition_fast": 2,
    }
    assert quantiles == [0.75] * 2
    np.testing.assert_array_equal(shared.comparison.tensor_x, independent.comparison.tensor_x)
    np.testing.assert_array_equal(shared.comparison.tensor_y, independent.comparison.tensor_y)
    _assert_regulation_equal(shared.comparison.regulation, independent.comparison.regulation)
    for result, reference in zip(shared.knockouts, independent.knockouts, strict=True):
        np.testing.assert_array_equal(result.wild_type, reference.wild_type)
        np.testing.assert_array_equal(result.knockout, reference.knockout)
        _assert_regulation_equal(result.regulation, reference.regulation)
    assert all(result.wild_type is shared.knockouts[0].wild_type for result in shared.knockouts)


def test_tensor_consumers_keep_original_directions_and_do_not_mutate_inputs():
    rng = np.random.default_rng(11)
    x = rng.normal(size=(18, 18))
    y = rng.normal(size=(18, 18))
    original_x, original_y = x.copy(), y.copy()
    comparison = compare_tensor_networks(x, y, ma_n_dim=2, manifold_backend="dense")
    knockouts = knockout_tensor_network(
        x, ["g1", "g3"], nc_lambda=0.4, ma_n_dim=2,
        manifold_backend="dense", n_jobs=1,
    )
    np.testing.assert_array_equal(x, original_x)
    np.testing.assert_array_equal(y, original_y)
    np.testing.assert_array_equal(comparison.tensor_x, (x + x.T) / 2)
    expected_wild = strict_direction(x, 0.4)
    np.fill_diagonal(expected_wild, 0)
    np.testing.assert_array_equal(knockouts[0].wild_type, expected_wild.T)
    expected_knockout = expected_wild.T.copy()
    expected_knockout[1] = 0
    np.testing.assert_array_equal(knockouts[0].knockout, expected_knockout)
    assert knockouts[0].wild_type is knockouts[1].wild_type


def test_duplicate_gene_rows_cannot_be_shared_between_different_name_rules():
    with pytest.raises(ValueError, match="unique"):
        run_network_workflow(
            np.ones((4, 5)), np.ones((4, 5)), ["a", "b", "a", "c"], ["a"],
            pcnet_q=0.9, td_n_decimal=3,
        )
