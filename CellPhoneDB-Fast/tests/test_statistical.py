from __future__ import annotations

import numpy as np

from cellphonedbfast import communication_means, statistical_analysis


def _naive_pair_score(x, y):
    return 0.5 * (x + y) if (x > 0.0 and y > 0.0) else 0.0


def test_zero_if_either_mean_zero():
    rng = np.random.default_rng(0)
    expr = rng.random((4, 12))
    expr[0, :6] = 0.0
    labels = np.array(["A"] * 6 + ["B"] * 6)
    names, scores = communication_means(expr, labels, [[0]], [[1]])
    assert list(names) == ["A", "B"]
    # ligand gene 0 is all-zero in cluster A
    assert scores[0, 0, 0] == 0.0
    assert scores[0, 0, 1] == 0.0


def test_complex_is_min_of_subunits():
    expr = np.array(
        [
            [2.0, 2.0, 4.0, 4.0],
            [1.0, 1.0, 8.0, 8.0],
            [3.0, 3.0, 3.0, 3.0],
        ]
    )
    labels = np.array(["A", "A", "B", "B"])
    names, scores = communication_means(expr, labels, [[0, 1]], [[2]])
    # complex min in A = min(2, 1) = 1; in B = min(4, 8) = 4
    # receptor mean 3 both clusters
    assert names.tolist() == ["A", "B"]
    np.testing.assert_allclose(scores[0, 0, 0], 0.5 * (1.0 + 3.0))
    np.testing.assert_allclose(scores[0, 1, 0], 0.5 * (4.0 + 3.0))


def test_matches_naive_permutation():
    rng = np.random.default_rng(7)
    n_genes, n_cells, n_c = 6, 21, 3
    expr = rng.random((n_genes, n_cells))
    labels = np.repeat(np.arange(n_c), n_cells // n_c)
    lig = [[0], [1, 2]]
    rec = [[3], [4]]
    n_perms = 25
    seed = 21
    fast = statistical_analysis(
        expr, labels, lig, rec, n_perms=n_perms, threshold=0.05, seed=seed
    )

    # naive observed
    names, inv = np.unique(labels, return_inverse=True)
    sizes = np.bincount(inv).astype(np.float64)
    onehot = np.zeros((n_cells, n_c))
    onehot[np.arange(n_cells), inv] = 1.0
    means = expr @ onehot / sizes
    frac = (expr > 0).astype(np.float64) @ onehot / sizes

    def reduce(stats, members):
        out = np.empty((len(members), n_c))
        for i, idx in enumerate(members):
            out[i] = stats[idx].min(axis=0) if len(idx) > 1 else stats[idx[0]]
        return out

    L, R = reduce(means, lig), reduce(means, rec)
    Lf, Rf = reduce(frac, lig), reduce(frac, rec)
    obs = np.empty((2, n_c, n_c))
    pct = np.empty((2, n_c, n_c), dtype=int)
    for i in range(2):
        for a in range(n_c):
            for b in range(n_c):
                obs[i, a, b] = _naive_pair_score(L[i, a], R[i, b])
                pct[i, a, b] = int(Lf[i, a] > 0.05 and Rf[i, b] > 0.05)

    rs = np.random.RandomState(seed)
    greater = np.zeros_like(obs)
    for _ in range(n_perms):
        sh = inv.copy()
        rs.shuffle(sh)
        oh = np.zeros((n_cells, n_c))
        oh[np.arange(n_cells), sh] = 1.0
        pm = expr @ oh / sizes
        Lp, Rp = reduce(pm, lig), reduce(pm, rec)
        for i in range(2):
            for a in range(n_c):
                for b in range(n_c):
                    if _naive_pair_score(Lp[i, a], Rp[i, b]) > obs[i, a, b]:
                        greater[i, a, b] += 1
    p = greater / n_perms
    p[(obs == 0) | (pct == 0)] = 1.0
    np.testing.assert_allclose(fast.means, obs)
    np.testing.assert_array_equal(fast.percents, pct)
    np.testing.assert_allclose(fast.pvalues, p)


def test_pvalue_forced_one_when_mean_zero():
    expr = np.zeros((2, 10))
    expr[1] = 1.0
    labels = np.array([0] * 5 + [1] * 5)
    out = statistical_analysis(expr, labels, [[0]], [[1]], n_perms=10, seed=0)
    assert np.all(out.pvalues == 1.0)


def test_speed_vs_naive_loops():
    rng = np.random.default_rng(1)
    expr = rng.random((40, 400))
    labels = np.repeat(np.arange(8), 50)
    lig = [[i] for i in range(20)]
    rec = [[20 + (i % 20)] for i in range(20)]
    import time

    t0 = time.perf_counter()
    statistical_analysis(expr, labels, lig, rec, n_perms=40, seed=3)
    fast_s = time.perf_counter() - t0
    assert fast_s < 5.0
