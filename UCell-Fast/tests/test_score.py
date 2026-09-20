from __future__ import annotations

import numpy as np
from scipy.stats import rankdata

from ucellfast import rank_genes, u_stat, ucell_scores


def test_ranks_highest_is_one():
    x = np.array([[10.0, 1.0], [5.0, 2.0], [1.0, 3.0]])
    r = rank_genes(x)
    np.testing.assert_allclose(r[:, 0], [1.0, 2.0, 3.0])
    np.testing.assert_allclose(r[:, 1], [3.0, 2.0, 1.0])


def test_average_ties():
    x = np.array([[5.0], [5.0], [1.0]])
    r = rank_genes(x)
    np.testing.assert_allclose(r[:, 0], [1.5, 1.5, 3.0])


def test_u_stat_matches_formula():
    ranks = np.array([[1.0, 4.0], [2.0, 1.0], [8.0, 2.0], [3.0, 9.0]])
    max_rank = 3
    idx = np.array([0, 1, 3])
    # clipped: cell0 [1,2,3]; cell1 [3,1,3]  (9→3)
    got = u_stat(ranks, idx, max_rank=max_rank)
    n = 3
    rmin = n * (n + 1) / 2
    s0 = 1 + 2 + 3
    s1 = 3 + 1 + 3
    want = 1 - (np.array([s0, s1]) - rmin) / (n * max_rank - rmin)
    np.testing.assert_allclose(got, want)


def test_missing_impute_adds_maxrank():
    ranks = np.array([[1.0], [2.0]])
    # one present gene 0, one missing
    a = u_stat(ranks, np.array([0]), max_rank=4, n_missing=1)
    n = 2
    rmin = n * (n + 1) / 2
    rank_sum = 1 + 4
    want = 1 - (rank_sum - rmin) / (n * 4 - rmin)
    np.testing.assert_allclose(a, [want])


def test_negative_signature_clipped():
    rng = np.random.default_rng(0)
    x = rng.random((20, 8))
    pos = np.array([0, 1, 2])
    neg = np.array([3, 4])
    scores = ucell_scores(x, [(pos, neg)], max_rank=10, w_neg=1.0)
    ranks = rankdata(-x, axis=0, method="average")
    u_p = u_stat(ranks, pos, max_rank=10)
    u_n = u_stat(ranks, neg, max_rank=10)
    np.testing.assert_allclose(scores[:, 0], np.clip(u_p - u_n, 0, None))


def test_shared_ranks_across_sets():
    rng = np.random.default_rng(3)
    x = rng.random((30, 15))
    ranks = rank_genes(x)
    s1 = ucell_scores(x, [np.array([0, 1, 2]), np.array([5, 6])], max_rank=12, ranks=ranks)
    s2 = ucell_scores(x, [np.array([0, 1, 2]), np.array([5, 6])], max_rank=12)
    np.testing.assert_allclose(s1, s2)
