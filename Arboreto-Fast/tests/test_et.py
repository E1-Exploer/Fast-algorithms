from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pytest
from sklearn.ensemble import ExtraTreesRegressor

import arboretofast.et as et_module
from arboretofast import (
    StumpPlan,
    batched_stump_importance,
    extra_trees_stump_importance,
    genie3_et,
    infer_grn,
    make_stump_plan,
)


def _scalar_plan_reference(x, y, plan, forbid=None):
    """Independent target/feature loops for the documented stump estimator."""
    n, p = x.shape
    if forbid is None:
        forbid = np.full(y.shape[1], -1, dtype=int)
    usable = x.max(axis=0) > x.min(axis=0)
    out = np.zeros((y.shape[1], p), dtype=np.float64)
    for target in range(y.shape[1]):
        parent = np.var(y[:, target])
        for features, thresholds in zip(plan.features, plan.thresholds):
            best_decrease = -np.inf
            best_feature = -1
            for feature, threshold in zip(features, thresholds):
                if not usable[feature] or feature == forbid[target]:
                    continue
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
    stump = infer_grn(
        expression, names, names[:3], backend="stumps", n_estimators=12, seed=2
    )
    assert stump.backend == "stumps"
    assert "depth-1" in stump.estimator_scope
    genie = infer_grn(
        expression, names, names[:3], backend="genie3", n_estimators=5, seed=2
    )
    assert genie.backend == "genie3"
    boost = infer_grn(
        expression, names, names[:3], backend="grnboost2", n_estimators=10, seed=2
    )
    assert boost.backend == "grnboost2"
    for unknown in ("extra_trees", "xgboost", "mystery"):
        with pytest.raises(NotImplementedError):
            infer_grn(expression, names, names[:3], backend=unknown)


def test_default_uses_target_pool_and_environment_limit(monkeypatch):
    rng = np.random.default_rng(41)
    x = rng.normal(size=(19, 5))
    y = rng.normal(size=(19, 160))
    plan = make_stump_plan(x, n_estimators=7, max_features=3, seed=2)
    executor = et_module.ThreadPoolExecutor
    launched = []

    def record_pool(*, max_workers):
        launched.append(max_workers)
        return executor(max_workers=max_workers)

    monkeypatch.setattr(et_module, "ThreadPoolExecutor", record_pool)
    monkeypatch.setattr(et_module.os, "cpu_count", lambda: 4)
    monkeypatch.setenv("ARBORETOFAST_JOBS", "4")
    pooled = batched_stump_importance(x, y, plan=plan)
    assert launched == [4]
    monkeypatch.setenv("ARBORETOFAST_JOBS", "1")
    serial = batched_stump_importance(x, y, plan=plan)
    assert launched == [4]
    explicit = batched_stump_importance(x, y, plan=plan, n_jobs=2)
    assert launched == [4, 2]
    np.testing.assert_allclose(pooled, serial, rtol=2e-13, atol=2e-13)
    np.testing.assert_allclose(explicit, serial, rtol=2e-13, atol=2e-13)


def test_tree_masks_are_prepared_once_and_output_is_shared(monkeypatch):
    rng = np.random.default_rng(42)
    x = rng.normal(size=(23, 7))
    y = rng.normal(size=(23, 18))
    plan = make_stump_plan(x, n_estimators=10, max_features=3, seed=4)
    x.flags.writeable = False
    y.flags.writeable = False
    plan.features.flags.writeable = False
    plan.thresholds.flags.writeable = False
    prepare = et_module._prepare_stump_block
    accumulate = et_module._stump_accumulate_block
    prepared = []
    outputs = []

    def record_prepare(*args):
        block = prepare(*args)
        assert all(not array.flags.writeable for array in block)
        prepared.append(args[1].shape[0])
        return block

    def record_accumulate(importance, *args):
        outputs.append(importance)
        return accumulate(importance, *args)

    monkeypatch.setattr(et_module.os, "cpu_count", lambda: 4)
    monkeypatch.setattr(et_module, "_prepare_stump_block", record_prepare)
    monkeypatch.setattr(et_module, "_stump_accumulate_block", record_accumulate)
    observed = batched_stump_importance(x, y, plan=plan, n_jobs=3)
    assert prepared == [4, 4, 2]
    assert len(outputs) == 9
    assert all(np.shares_memory(part, observed) for part in outputs)
    expected = _scalar_plan_reference(x, y, plan)
    np.testing.assert_allclose(observed, expected, rtol=2e-13, atol=2e-13)


@pytest.mark.parametrize("n_jobs", [1, 3])
def test_shared_plan_ties_forbidden_and_empty_splits(n_jobs):
    x = np.array([[0, 0, 1], [0, 0, 1], [1, 1, 1], [1, 1, 1]], dtype=float)
    y = np.column_stack((x[:, 0], x[:, 0], np.zeros(4)))
    plan = StumpPlan(
        features=np.array([[1, 0, 2], [0, 1, 2], [0, 1, 2]]),
        thresholds=np.array([[0.5, 0.5, 1], [2, 2, 1], [-1, -1, 1]]),
    )
    forbid = np.array([-1, 1, -1])
    observed = batched_stump_importance(x, y, plan=plan, forbid=forbid, n_jobs=n_jobs)
    expected = _scalar_plan_reference(x, y, plan, forbid)
    np.testing.assert_array_equal(observed, expected)
    np.testing.assert_array_equal(observed, [[0, 1, 0], [1, 0, 0], [0, 0, 0]])


def test_default_pool_matches_scalar_with_forbidden_features(monkeypatch):
    rng = np.random.default_rng(43)
    x = rng.normal(size=(17, 4))
    y = rng.normal(size=(17, 130))
    forbid = np.arange(y.shape[1]) % (x.shape[1] + 1) - 1
    plan = make_stump_plan(x, n_estimators=7, max_features=4, seed=3)
    monkeypatch.setattr(et_module.os, "cpu_count", lambda: 4)
    monkeypatch.setenv("ARBORETOFAST_JOBS", "4")
    observed = batched_stump_importance(x, y, plan=plan, forbid=forbid)
    spec = importlib.util.spec_from_file_location(
        "arboreto_scalar_reference",
        Path(__file__).resolve().parents[1] / "benchmarks" / "iteration_v2.py",
    )
    reference = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reference)
    expected = reference.scalar_variance_reference(x, y, plan, forbid)
    np.testing.assert_allclose(observed, expected, rtol=2e-13, atol=2e-13)
    # Complementary candidates differ by three ULPs with sum/sumsq but
    # tie in the original np.var reference. Replay, do not redefine ties.
    variance = _scalar_plan_reference(x, y, plan, forbid)
    retained_variance = reference.scalar_variance_reference(x, y, plan, forbid)
    np.testing.assert_array_equal(variance, retained_variance)
    tree = 4
    features = plan.features[tree]
    thresholds = plan.thresholds[tree]
    left_first = x[:, features[0]] <= thresholds[0]
    left_third = x[:, features[2]] <= thresholds[2]
    np.testing.assert_array_equal(left_first, ~left_third)
    assert observed[0, 1] == 0
    assert variance[0, 1] == 0
    np.testing.assert_allclose(observed, variance, rtol=2e-13, atol=2e-13)
    monkeypatch.setattr(et_module, "_PRECISION_FALLBACK", False)
    unrefined = batched_stump_importance(x, y, plan=plan, forbid=forbid)
    assert unrefined[0, 1] > 0
    assert np.max(np.abs(unrefined - variance)) > 0.2


@pytest.mark.parametrize("offset", [0.0, 0.01, 0.1, 1.0, 1e4, 1e8])
def test_precision_fallback_preserves_small_variance_and_normalization(offset):
    rng = np.random.default_rng(47)
    x = rng.normal(size=(37, 5))
    y = offset + 1e-3 * rng.normal(size=(37, 4))
    plan = make_stump_plan(x, n_estimators=13, max_features=5, seed=8)
    expected = _scalar_plan_reference(x, y, plan)
    observed = batched_stump_importance(x, y, plan=plan, n_jobs=2)
    np.testing.assert_allclose(observed, expected, rtol=2e-13, atol=2e-13)


def test_precision_fallback_replays_all_competing_candidates(monkeypatch):
    binary = np.array([0, 0, 0, 1, 1, 1], dtype=float)
    x = np.column_stack((binary, 1 - binary, binary))
    y = binary[:, None]
    plan = StumpPlan(np.array([[0, 1, 2]]), np.full((1, 3), 0.5))
    original = et_module._refine_stump_candidates
    replayed = []

    def record_candidates(y, masks, candidates, target, parent):
        replayed.append(candidates.copy())
        return original(y, masks, candidates, target, parent)

    monkeypatch.setattr(et_module, "_refine_stump_candidates", record_candidates)
    observed = batched_stump_importance(x, y, plan=plan)
    np.testing.assert_array_equal(replayed, [[0, 1, 2]])
    np.testing.assert_array_equal(observed, _scalar_plan_reference(x, y, plan))


def test_precision_fallback_all_candidates_forbidden_has_no_invalid_arithmetic():
    x = np.array([[0.0], [1.0], [2.0]])
    y = np.array([[1.0], [4.0], [2.0]])
    plan = StumpPlan(np.array([[0]]), np.array([[0.5]]))
    with np.errstate(invalid="raise"):
        observed = batched_stump_importance(x, y, plan=plan, forbid=np.array([0]))
    np.testing.assert_array_equal(observed, np.zeros((1, 1)))


def test_empty_target_matrix():
    x = np.arange(24, dtype=np.float64).reshape(8, 3)
    observed = batched_stump_importance(x, np.empty((8, 0)), n_jobs=2)
    assert observed.shape == (0, 3)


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
