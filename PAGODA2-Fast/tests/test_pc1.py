import numpy as np

from pagoda2fast import pathway_pc1


def test_gram_matches_svd_and_ablations():
    rng = np.random.default_rng(2)
    expr = rng.random((25, 40))
    sets = [np.arange(10), np.array([1, 4, 8, 9, 12, 15, 18, 20, 22, 30, 31])]
    controls = []
    stream = np.random.default_rng(21)
    for idx in sets:
        controls.append([stream.choice(expr.shape[1], size=idx.size, replace=False) for _ in range(3)])
    exact = pathway_pc1(expr, sets, n_randomizations=3, control_indices=controls, min_size=10)
    svd = pathway_pc1(
        expr, sets, n_randomizations=3, control_indices=controls, min_size=10, exact_gram=False
    )
    own_mean = pathway_pc1(
        expr, sets, n_randomizations=3, control_indices=controls, min_size=10, share_means=False
    )
    ungrouped = pathway_pc1(
        expr, sets, n_randomizations=3, control_indices=controls, min_size=10, group_by_width=False
    )
    np.testing.assert_allclose(exact["sigma"], svd["sigma"], atol=1e-8)
    np.testing.assert_allclose(exact["sigma"], own_mean["sigma"], atol=1e-8)
    np.testing.assert_allclose(exact["random_sigma"], ungrouped["random_sigma"])
    scale = np.sqrt(expr.shape[0])
    np.testing.assert_allclose(exact["d"], exact["sigma"] / scale)


def test_size_window():
    expr = np.random.default_rng(3).random((8, 12))
    out = pathway_pc1(expr, [np.arange(2), np.arange(10)], n_randomizations=1, min_size=5, max_size=11)
    assert out["kept"].tolist() == [1]
