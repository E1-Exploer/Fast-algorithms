"""Exact-equivalence tests for new/completed scLazy algorithms:
1. JASMINE (standalone & shared-rank reuse) vs per-cell/per-set reference
2. SharedCellGraph (VISION Geary's C, Hotspot, Moran's I) vs direct edge-sum references
3. Complete VAM (distance + Gamma CDF calibration) vs direct per-set reference
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import sparse
from scipy.stats import gamma as gamma_dist

ROOT = Path(__file__).resolve().parents[1]
for sub in [
    ROOT / "src",
    ROOT / "VAM-Fast" / "src",
    ROOT / "VISION-Fast" / "src",
    ROOT / "CellWorkflow" / "src",
]:
    if str(sub) not in sys.path:
        sys.path.insert(0, str(sub))

from cellworkflow.ranking import shared_expression_ranks
from sclazy.graph_stats import (
    SharedCellGraph,
    hotspot_reference,
    morans_i_reference,
    weights_from_distances,
)
from sclazy.jasmine import jasmine, jasmine_from_ranks, jasmine_reference
from sclazy.vam_full import vam_full
from visionfast.geary import geary_reference


def _synthetic_expression(n_genes=120, n_cells=60, seed=42):
    rng = np.random.RandomState(seed)
    x = rng.exponential(scale=1.5, size=(n_genes, n_cells))
    # Inject ~65% zeros and explicit ties to stress-test tie handling
    x[rng.rand(n_genes, n_cells) < 0.65] = 0.0
    x = np.round(x, 1)
    return x


def _synthetic_sets(n_genes=120, n_sets=8, seed=7):
    rng = np.random.RandomState(seed)
    return [rng.choice(n_genes, size=rng.randint(5, 25), replace=False).tolist() for _ in range(n_sets)]


@pytest.mark.parametrize("method", ["oddsratio", "likelihood"])
def test_jasmine_exact_equivalence_and_shared_rank_reuse(method):
    expr = _synthetic_expression(n_genes=120, n_cells=50, seed=11)
    gene_sets = _synthetic_sets(n_genes=120, n_sets=6, seed=3)

    ref = jasmine_reference(expr, gene_sets, method=method)
    standalone = jasmine(expr, gene_sets, method=method, block_size=13)
    shared = shared_expression_ranks(expr, seed=21)
    from_shared = jasmine_from_ranks(expr, shared.average, gene_sets, method=method, block_size=13)
    from_sparse = jasmine_from_ranks(
        sparse.csc_matrix(expr), shared.average, gene_sets, method=method, block_size=13
    )

    for key in ("mean_rank", "enrichment", "scores"):
        assert np.max(np.abs(standalone[key] - ref[key])) < 1e-13
        assert np.max(np.abs(from_shared[key] - ref[key])) < 1e-13
        assert np.max(np.abs(from_sparse[key] - ref[key])) < 1e-13


@pytest.mark.parametrize("method", ["oddsratio", "likelihood"])
def test_signed_jasmine_positive_only_ranks(method):
    expr = _synthetic_expression(40, 19)
    expr[:, :4] = -1
    expr[::2, 5:11] -= 1.5
    expr[1:7, 5:11] = 2  # ties among expressed genes
    sets = [[1, 1, 3, 6], [0, 5, 9, 12], [2, 8]]
    ref = jasmine_reference(expr, sets, method=method)
    ranks = shared_expression_ranks(expr).average
    for matrix in (expr, sparse.csc_matrix(expr)):
        for result in (jasmine(matrix, sets, method=method, block_size=4),
                       jasmine_from_ranks(matrix, ranks, sets, method=method, block_size=4)):
            for key in ref:
                np.testing.assert_allclose(result[key], ref[key], rtol=0, atol=1e-13)


@pytest.mark.parametrize("bad", [np.nan, np.inf, -np.inf])
def test_jasmine_rejects_nonfinite_even_in_signed_chunk(bad):
    expr = np.array([[-1., bad], [2., 3.]])
    with pytest.raises(ValueError, match="finite"):
        jasmine(expr, [[0]])
    with pytest.raises(ValueError, match="finite"):
        jasmine_from_ranks(sparse.csr_matrix(expr), np.ones_like(expr), [[0]])


def test_shared_jasmine_uses_shortcut_only_on_nonnegative_chunks(monkeypatch):
    from importlib import import_module

    module = import_module("sclazy.jasmine")
    rankdata = module.rankdata
    calls = []

    def count_ranks(values, **kwargs):
        calls.append(values.copy())
        return rankdata(values, **kwargs)

    x = np.array([[0., 2., -1.], [2., 2., 0.], [1., 0., 3.], [1., 0., 3.]])
    ranks = shared_expression_ranks(x).average
    before = jasmine_from_ranks(x[:, :2], ranks[:, :2], [[0, 2]])
    monkeypatch.setattr(module, "rankdata", count_ranks)
    fast = jasmine_from_ranks(x[:, :2], ranks[:, :2], [[0, 2]], block_size=1)
    for key in before:
        np.testing.assert_array_equal(fast[key], before[key])
    assert not calls
    jasmine_from_ranks(x, ranks, [[0, 2]], block_size=1)
    assert len(calls) == 1
    np.testing.assert_array_equal(calls[0], [3., 3.])


@pytest.mark.parametrize("method", ["morans_i", "hotspot_autocorrelation"])
def test_graph_int32_csr_matches_float64(method):
    rng = np.random.default_rng(42)
    x = rng.integers(-4, 9, (39, 10), dtype=np.int32)
    x[:, 0] = 0
    x[:, 1] = 70000
    x[:, 2] *= 100000
    indices = (np.arange(len(x))[:, None] + [1, 3, 7]) % len(x)
    graph = SharedCellGraph.from_neighbors(indices, rng.uniform(.1, 2, indices.shape))
    evaluate = getattr(graph, method)
    expected = evaluate(x.astype(np.float64), block_size=3)
    actual = evaluate(sparse.csr_matrix(x), block_size=3)
    for key in expected:
        np.testing.assert_allclose(actual[key], expected[key], atol=1e-13, rtol=0)


def test_shared_cell_graph_vision_hotspot_morans_exact():
    rng = np.random.RandomState(123)
    n_cells, n_feats, k = 80, 35, 10
    features = rng.randn(n_cells, n_feats) * 2.0 + 5.0
    features[:, 0] = 3.14  # constant feature edge case

    # Build synthetic KNN graph without self-loops
    indices = np.empty((n_cells, k), dtype=np.int64)
    for i in range(n_cells):
        pool = np.delete(np.arange(n_cells), i)
        indices[i] = rng.choice(pool, size=k, replace=False)
    dists = rng.uniform(0.1, 3.0, size=(n_cells, k))
    weights = weights_from_distances(dists)

    graph = SharedCellGraph.from_neighbors(indices, weights)
    means = features.mean(axis=0)
    variances = features.var(axis=0, ddof=1)

    # 1. VISION Geary's C exactness
    geary_fast = graph.geary_c(features, rank_scores=True, block_size=11)
    geary_ref = geary_reference(features, indices, weights, rank_scores=True)
    np.testing.assert_allclose(geary_fast[1:], geary_ref[1:], rtol=0, atol=1e-13)

    # 2. Moran's I exactness (with and without shared means)
    moran_fast = graph.morans_i(features, feature_means=means, block_size=11)
    moran_indep = graph.morans_i(features, block_size=11)
    moran_ref = morans_i_reference(features, indices, weights)
    assert np.isnan(moran_fast["I"][0])
    np.testing.assert_allclose(moran_fast["I"][1:], moran_ref[1:], rtol=0, atol=1e-13)
    np.testing.assert_allclose(moran_fast["I"][1:], moran_indep["I"][1:], rtol=0, atol=1e-15)
    assert np.all(np.isfinite(moran_fast["z_score"][1:]))
    assert np.all((moran_fast["p_value"][1:] >= 0.0) & (moran_fast["p_value"][1:] <= 1.0))

    # 3. Hotspot autocorrelation exactness (with and without shared moments)
    hs_fast = graph.hotspot_autocorrelation(
        features, feature_means=means, feature_variances=variances, block_size=11
    )
    hs_indep = graph.hotspot_autocorrelation(features, block_size=11)
    hs_g_ref, hs_c_ref = hotspot_reference(features, indices, weights)
    assert np.isnan(hs_fast["G"][0])
    np.testing.assert_allclose(hs_fast["G"][1:], hs_g_ref[1:], rtol=0, atol=1e-12)
    np.testing.assert_allclose(hs_fast["C"][1:], hs_c_ref[1:], rtol=0, atol=1e-13)
    np.testing.assert_allclose(hs_fast["Z"][1:], hs_indep["Z"][1:], rtol=0, atol=1e-12)


@pytest.mark.parametrize("center", [False, True])
def test_vam_full_gamma_exact_equivalence(center):
    expr = _synthetic_expression(n_genes=80, n_cells=50, seed=19).T  # cells x genes
    # Keep only nonconstant positive genes in sets
    valid_genes = np.flatnonzero((expr.mean(axis=0) > 0) & (expr.var(axis=0, ddof=1) > 0))
    rng = np.random.RandomState(5)
    gene_sets = [rng.choice(valid_genes, size=10, replace=False).tolist() for _ in range(4)]

    # Explicit permutations to verify exact match against direct reference
    perms = [
        np.column_stack([rng.permutation(expr.shape[0]) for _ in range(len(gs))])
        for gs in gene_sets
    ]

    means = expr.mean(axis=0)
    variances = expr.var(axis=0, ddof=1)
    res_fast = vam_full(
        expr,
        gene_sets,
        center=center,
        gamma=True,
        gene_means=means,
        gene_variances=variances,
        null_permutations=perms,
    )
    res_sparse = vam_full(
        sparse.csr_matrix(expr),
        gene_sets,
        center=center,
        gamma=True,
        null_permutations=perms,
    )

    # Direct per-set reference
    for s_idx, (gs, perm_mat) in enumerate(zip(gene_sets, perms)):
        sub = expr[:, gs]
        sub_mu = sub.mean(axis=0)
        sub_var = sub.var(axis=0, ddof=1)
        x_obs = (sub - sub_mu) if center else sub
        d_obs = np.sum((x_obs ** 2) / sub_var, axis=1)

        d_null = np.zeros(expr.shape[0], dtype=np.float64)
        for k in range(len(gs)):
            col = x_obs[perm_mat[:, k], k]
            d_null += (col ** 2) / sub_var[k]
        pos = d_null[d_null > 0]
        mu = pos.mean()
        var = pos.var(ddof=1)
        shape = mu * mu / var
        scale = var / mu
        cdf_ref = np.where(d_obs > 0, gamma_dist.cdf(d_obs, a=shape, scale=scale), 0.0)

        np.testing.assert_allclose(res_fast["distance"][:, s_idx], d_obs, rtol=0, atol=1e-12)
        np.testing.assert_allclose(res_fast["cdf"][:, s_idx], cdf_ref, rtol=0, atol=1e-12)
        np.testing.assert_allclose(res_sparse["cdf"][:, s_idx], cdf_ref, rtol=0, atol=1e-12)
