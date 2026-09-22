import numpy as np
from addmodulescorefast import (prepare_module_score, cut_number,
                                sample_control_genes, module_score_from_indices)


def test_prepared_pools_preserve_control_draws_and_order():
    rng = np.random.default_rng(15)
    x = rng.normal(size=(31, 240))
    features = [np.array([3, 3, 8, 9]), np.arange(65), np.array([17, 4])]
    seed, ctrl, nbin = 21, 7, 12
    old_rng = np.random.default_rng(seed)
    means = x.mean(0)
    jitter = old_rng.normal(size=x.shape[1]) / 1e30
    order = np.argsort(means, kind="mergesort")
    bins = np.empty(x.shape[1], dtype=int)
    bins[order] = cut_number(means[order] + jitter[order], nbin)
    original_controls = [sample_control_genes(f, bins, ctrl=ctrl, rng=old_rng) for f in features]
    plan = prepare_module_score(x, features, seed=seed, ctrl=ctrl, nbin=nbin)
    for actual, expected in zip(plan.controls, original_controls):
        np.testing.assert_array_equal(actual, expected)
    expected = np.column_stack([module_score_from_indices(x, f, c) for f, c in zip(features, original_controls)])
    np.testing.assert_allclose(plan.score(x), expected, atol=1e-14, rtol=0)
    np.testing.assert_array_equal(plan.score(x), np.concatenate([plan.score(x[:7]), plan.score(x[7:])]))


def test_fixed_duplicate_and_empty_controls_keep_multiplicities():
    x = np.arange(20 * 60, dtype=float).reshape(20, 60) / 120
    features = [np.array([3, 3, 7]), np.array([-1, 8])]
    controls = [np.array([2, 2, 2, 9]), np.array([], dtype=int)]
    plan = prepare_module_score(x, features, control_indices=controls, nbin=6, ctrl=2)
    expected = np.column_stack([module_score_from_indices(x, f, c) for f, c in zip(features, controls)])
    np.testing.assert_allclose(plan.score(x), expected, atol=1e-14, rtol=0)
