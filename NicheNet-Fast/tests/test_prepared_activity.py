"""CPU preparation reuse and bounded AUPR buffers, at most 800 cells."""
from unittest.mock import patch

import numpy as np
import pytest
from scipy.stats import rankdata

from nichenetfast import LigandActivityPlan, score_cells, score_ligand_matrix
from nichenetfast.activity import _aupr_cols, _aupr_cols_fast_noties, _pearson_cols


@pytest.mark.parametrize("cells", [1, 17, 65, 800])
@pytest.mark.parametrize("ties", [True, False])
def test_plan_matches_independent_rank_integral_and_correlation(cells, ties, monkeypatch):
    monkeypatch.setenv("NICHENETFAST_JOBS", "1")
    rng = np.random.default_rng(21)
    prior = rng.integers(0, 8, (47, 6)).astype(float)
    prior[:, 0] = 0
    labels = (rng.random((cells, 47)) < .2).astype(float)
    labels[:, 0], labels[:, -1] = 1, 0
    original = labels.copy()
    plan = LigandActivityPlan(prior)
    result = plan.score_cells(labels, aupr_ties=ties, cell_chunk=13)
    ranks = rankdata(prior, axis=0)
    for cell, y in enumerate(labels):
        npos = y.sum()
        auroc = (ranks[y.astype(bool)].sum(axis=0) - npos * (npos + 1) / 2) / (npos * (len(y) - npos))
        aupr = _aupr_cols(prior, y) if ties else _aupr_cols_fast_noties(prior, y)
        expected = {"auroc": auroc, "aupr": aupr, "pearson": _pearson_cols(prior, y)}
        for key, value in expected.items():
            np.testing.assert_allclose(result[key][cell], value, atol=2e-14, rtol=2e-14, equal_nan=True)
    np.testing.assert_array_equal(labels, original)


def test_one_sort_serves_genesets_and_multiple_cell_groups(monkeypatch):
    monkeypatch.setenv("NICHENETFAST_JOBS", "1")
    rng = np.random.default_rng(4)
    x = rng.random((61, 9))
    y = (rng.random((29, 61)) < .3).astype(float)
    y[:, 0], y[:, -1] = 1, 0
    with patch.object(np, "argsort", wraps=np.argsort) as sorts:
        plan = LigandActivityPlan(x)
        all_cells = plan.score_cells(y)
        parts = [plan.score_cells(y[:11]), plan.score_cells(y[11:])]
        genes = plan.score_genes(y[0])
        assert sorts.call_count == 1
    for key in all_cells:
        np.testing.assert_allclose(np.concatenate([part[key] for part in parts]), all_cells[key], atol=1e-14)
        np.testing.assert_allclose(genes[key], all_cells[key][0], atol=1e-14)
    np.testing.assert_allclose(genes["aupr_corrected"], genes["aupr"] - y[0].mean())
    # Prepared results do not silently depend on a later mutation of the prior.
    x[:] = -1
    for key, value in plan.score_cells(y).items():
        np.testing.assert_array_equal(value, all_cells[key])


@pytest.mark.parametrize("threads", [1, 3])
def test_no_three_dimensional_cumulative_buffer(threads, monkeypatch):
    monkeypatch.setenv("NICHENETFAST_JOBS", str(threads))
    rng = np.random.default_rng(2)
    x = rng.integers(0, 4, (71, 35)).astype(float)
    y = rng.integers(0, 2, (129, 71)).astype(float)
    y[0], y[1] = 0, 1
    plan = LigandActivityPlan(x)
    with patch.object(np, "cumsum", wraps=np.cumsum) as sums:
        result = plan.score_cells(y)
    assert sums.call_count > 0
    assert all(call.args[0].ndim == 2 for call in sums.call_args_list)
    assert all(call.args[0].shape[0] <= 64 for call in sums.call_args_list)
    assert np.isnan(result["auroc"][:2]).all()
    assert np.isnan(result["pearson"][:2]).all()
    assert np.isnan(result["aupr"][0]).all()
    assert np.isfinite(result["aupr"][1:]).all()
    for cell in (2, 65, 128):
        expected = score_ligand_matrix(x, y[cell])
        for key in result:
            np.testing.assert_allclose(result[key][cell], expected[key], atol=2e-14)


def test_public_cpu_entrypoints_and_shapes():
    x = np.arange(48).reshape(12, 4)
    y = np.array([0, 1] * 6)
    plan = LigandActivityPlan(x)
    for key, expected in plan.score_cells(y[None]).items():
        np.testing.assert_array_equal(score_cells(x, y[None])[key], expected)
    with pytest.raises(ValueError, match="same response"):
        plan.score_genes(np.zeros(12))
    with pytest.raises(ValueError, match="prior"):
        plan.score_cells(np.zeros((3, 11)))


@pytest.mark.parametrize("scipy_available", [True, False])
def test_geneset_nan_column_retains_previous_rank_behavior(scipy_available, monkeypatch):
    import nichenetfast.activity as activity
    if not scipy_available:
        monkeypatch.setattr(activity, "scipy_rankdata", None)
    x = np.arange(48, dtype=float).reshape(12, 4)
    x[3, 1] = np.nan
    y = np.array([0, 1] * 6, dtype=bool)
    expected = activity._auroc_from_ranks(activity._rankdata_average(x), y)
    np.testing.assert_allclose(score_ligand_matrix(x, y)["auroc"], expected, equal_nan=True)
