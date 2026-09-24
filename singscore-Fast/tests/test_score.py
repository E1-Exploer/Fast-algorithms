import numpy as np
from scipy.stats import rankdata

from singscorefast import rank_genes, singscore


def test_ranks_match_scipy_min_and_are_one_based():
    expr = np.array([[1.0, 3.0], [3.0, 3.0], [2.0, 1.0]])
    ranks = rank_genes(expr)
    expected = rankdata(expr, axis=0, method="min")
    np.testing.assert_array_equal(ranks, expected)
    assert ranks.min() == 1


def test_up_only_matches_closed_form():
    rng = np.random.default_rng(0)
    expr = rng.random((12, 5))
    ranks = rank_genes(expr)
    idx = np.array([0, 2, 4])
    out = singscore(expr, [idx], center=True)
    low = (3 + 1) / 2
    high = (2 * 12 - 3 + 1) / 2
    manual = (ranks[idx].mean(axis=0) - low) / (high - low) - 0.5
    np.testing.assert_allclose(out["total"][0], manual)


def test_down_flip_and_ablations_match():
    rng = np.random.default_rng(1)
    expr = rng.random((15, 6))
    up = [np.array([0, 1, 2]), np.array([3, 4])]
    down = [np.array([10, 11]), np.array([], dtype=np.intp)]
    full = singscore(expr, up, down)
    looped = singscore(expr, up, down, batch=False)
    tiled = singscore(expr, up, down, cell_chunk=2)
    repeated = singscore(expr, up, down, share_ranks=False)
    for key in full:
        np.testing.assert_allclose(looped[key], full[key], equal_nan=True)
        np.testing.assert_allclose(tiled[key], full[key], equal_nan=True)
        np.testing.assert_allclose(repeated[key], full[key], equal_nan=True)
    # Down score is 1 - uncentered normalized, then centered.
    ranks = rank_genes(expr)
    low, high = (2 + 1) / 2, (2 * 15 - 2 + 1) / 2
    down_norm = (ranks[down[0]].mean(axis=0) - low) / (high - low)
    np.testing.assert_allclose(full["down"][0], 1.0 - down_norm - 0.5)
