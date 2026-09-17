from __future__ import annotations

import numpy as np
import pytest
from sklearn.ensemble import ExtraTreesRegressor

from arboretofast import (
    StumpPlan,
    batched_stump_importance,
    extra_trees_stump_importance,
    genie3_et,
    infer_grn,
    make_stump_plan,
)


def _scalar_plan_reference(x, y, plan):
    """Independent target/feature loops for the documented stump estimator."""
    n, p = x.shape
    out = np.zeros((y.shape[1], p), dtype=np.float64)
    for target in range(y.shape[1]):
        parent = np.var(y[:, target])
        for features, thresholds in zip(plan.features, plan.thresholds):
            best_decrease = -np.inf
            best_feature = -1
            for feature, threshold in zip(features, thresholds):
                left = x[:, feature] <= threshold
                n_left = int(left.sum())
                if n_left == 0 or n_left == n:
                    continue
                decrease = (
                    parent
                    - (n_left / n) * np.var(y[left, target])
                    - ((n - n_left) / n) * np.var(y[~left, target])
                )
                if decrease > best_decrease:
                    best_decrease = decrease
                    best_feature = int(feature)
            if best_decrease > 0.0:
                out[target, best_feature] += best_decrease
        total = out[target].sum()
        if total > 0.0:
            out[target] /= total
    return out


def test_planted_signal_ranks_first():
    rng = np.random.default_rng(7)
    n, p, t = 80, 12, 6
    x = rng.normal(size=(n, p))
    y = np.column_stack(
        [x[:, 0] + 0.05 * rng.normal(size=n) for _ in range(t)]
    )
    imp = extra_trees_stump_importance(x, y, n_estimators=80, seed=3)
    assert imp.shape == (t, p)
    np.testing.assert_allclose(imp.sum(axis=1), 1.0, atol=1e-12)
    assert int(np.sum(np.argmax(imp, axis=1) == 0)) >= t - 1


def test_forbid_self_tf():
    rng = np.random.default_rng(8)
    x = rng.normal(size=(60, 5))
    y = x.copy()
    forbid = np.arange(5)
    imp = extra_trees_stump_importance(x, y, n_estimators=40, seed=2, forbid=forbid)
    assert np.allclose(np.diag(imp), 0.0)


def test_spearman_vs_sklearn_stumps():
    rng = np.random.default_rng(9)
    n, p, t = 50, 8, 4
    x = rng.normal(size=(n, p))
    y = rng.normal(size=(n, t)) + 1.5 * x[:, :1]
    ours = extra_trees_stump_importance(x, y, n_estimators=60, max_features="sqrt", seed=11)

    sk = np.empty_like(ours)
    for j in range(t):
        et = ExtraTreesRegressor(
            n_estimators=60,
            max_depth=1,
            max_features="sqrt",
            bootstrap=False,
            random_state=11,
            n_jobs=1,
        )
        et.fit(x, y[:, j])
        sk[j] = et.feature_importances_

    def _spearman(a, b):
        ra = np.argsort(np.argsort(a))
        rb = np.argsort(np.argsort(b))
        return float(np.corrcoef(ra, rb)[0, 1])

    # RNG streams differ from sklearn; the planted column must win on our
    # side, and sklearn should put positive mass on it.
    assert np.all(np.argmax(ours, axis=1) == 0)
    assert float(np.min(sk[:, 0])) > 0.05
    rhos = [_spearman(ours[j], sk[j]) for j in range(t)]
    assert float(np.mean(rhos)) > 0.2


def test_genie3_et_shapes():
    rng = np.random.default_rng(10)
    genes = np.array([f"g{i}" for i in range(10)])
    tfs = genes[:4]
    expr = rng.normal(size=(40, 10))
    expr[:, 0] = expr[:, 4] + 0.1 * rng.normal(size=40)
    links = genie3_et(expr, genes, tfs, n_estimators=30, seed=1)
    assert links.tf.size == links.importance.size
    assert links.importance.min() > 0
    assert set(links.tf).issubset(set(tfs))
    assert links.backend == "stumps"
    assert "depth-1" in links.estimator_scope


def test_shared_plan_matches_independent_target_evaluation():
    rng = np.random.default_rng(12)
    x = rng.normal(size=(71, 9))
    y = rng.normal(size=(71, 5)) + x[:, [2]]
    plan = make_stump_plan(x, n_estimators=47, max_features=4, seed=5)
    batched = batched_stump_importance(x, y, plan=plan)
    scalar = _scalar_plan_reference(x, y, plan)
    np.testing.assert_allclose(batched, scalar, rtol=2e-13, atol=2e-13)


def test_target_pool_matches_serial():
    rng = np.random.default_rng(21)
    x = rng.normal(size=(90, 12))
    y = rng.normal(size=(90, 40)) + x[:, [1]]
    plan = make_stump_plan(x, n_estimators=30, max_features=4, seed=7)
    serial = batched_stump_importance(x, y, plan=plan, n_jobs=1)
    pooled = batched_stump_importance(x, y, plan=plan, n_jobs=4)
    np.testing.assert_array_equal(serial, pooled)
    from arboretofast import stump_threadpool_workers

    assert stump_threadpool_workers(40) >= 1
    assert stump_threadpool_workers(40) <= 40


def test_explicit_backend_locks_scientific_scope():
    rng = np.random.default_rng(13)
    expression = rng.normal(size=(30, 7))
    names = np.array([f"g{i}" for i in range(7)])
    links = infer_grn(
        expression, names, names[:3], backend="stumps", n_estimators=12, seed=2
    )
    assert links.backend == "stumps"
    for misleading in ("genie3", "extra_trees", "grnboost2"):
        with pytest.raises(NotImplementedError, match="outside"):
            infer_grn(expression, names, names[:3], backend=misleading)


def test_plan_validation():
    x = np.arange(24, dtype=np.float64).reshape(8, 3)
    y = x[:, :2]
    bad = StumpPlan(
        features=np.array([[0, 3]], dtype=int),
        thresholds=np.array([[1.0, 2.0]]),
    )
    with pytest.raises(ValueError, match="plan"):
        batched_stump_importance(x, y, plan=bad)


def test_rejects_bad_shapes():
    with pytest.raises(ValueError):
        extra_trees_stump_importance(np.zeros((3,)), np.zeros((3, 2)))
    with pytest.raises(ValueError):
        extra_trees_stump_importance(np.zeros((4, 2)), np.zeros((3, 2)))
    with pytest.raises(ValueError, match="n_estimators"):
        make_stump_plan(np.zeros((4, 2)), n_estimators=0)
