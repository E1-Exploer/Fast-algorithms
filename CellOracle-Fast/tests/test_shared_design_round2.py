from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

import celloraclefast.adapter as adapter
import celloraclefast.core as core
from celloraclefast.sampling import generate_bagging_schedule


@pytest.mark.parametrize("dtype,tol", [(np.float32, 3e-6), (np.float64, 1e-12)])
def test_cholesky_factor_is_used_once_per_bag_with_all_rhs(monkeypatch, dtype, tol):
    rng = np.random.default_rng(17)
    design = rng.normal(size=(3, 15, 6)).astype(dtype)
    factor = np.linalg.cholesky(design.transpose(0, 2, 1) @ design)
    rhs = rng.normal(size=(3, 6, 5)).astype(dtype)
    expected = np.linalg.solve(factor.transpose(0, 2, 1), np.linalg.solve(factor, rhs))
    calls = []
    solve = core.cho_solve

    def observed(fact, targets, **kwargs):
        calls.append((fact[0].shape, targets.shape))
        return solve(fact, targets, **kwargs)

    monkeypatch.setattr(core, "cho_solve", observed)
    actual = core._solve_shared_cholesky(factor, rhs)
    assert calls == [((6, 6), (6, 5))] * 3
    np.testing.assert_allclose(actual, expected, atol=tol, rtol=tol)


@pytest.mark.parametrize("dtype,tol", [(np.float32, 3e-6), (np.float64, 1e-12)])
def test_interleaved_identical_designs_share_without_merging_equal_sizes(monkeypatch, dtype, tol):
    rng = np.random.default_rng(18)
    x = rng.normal(size=(77, 8)).astype(dtype)
    reordered = x[:, ::-1].copy()
    independent = x.copy()
    matrices = [x, independent, reordered, x, reordered]
    ys = [rng.normal(size=77).astype(dtype) for _ in matrices]
    names = [[f"r{i}" for i in range(8)] for _ in matrices]
    schedule = generate_bagging_schedule(77, 8, 13)
    expected = [
        core.bagging_ridge_cpu_batched(
            X, y, feature_names=columns, n_estimators=13, schedule=schedule, alpha=0.3,
        )
        for X, y, columns in zip(matrices, ys, names, strict=True)
    ]
    shared = core._cpu_shared_X_many
    calls = []

    def observed(X, responses, *args, **kwargs):
        calls.append((id(X), len(responses)))
        return shared(X, responses, *args, **kwargs)

    monkeypatch.setattr(core, "_cpu_shared_X_many", observed)
    actual = core.bagging_ridge_cpu_many(
        matrices, ys, feature_names=names, n_estimators=13, alpha=0.3,
        n_jobs=1, schedule=schedule,
    )
    assert calls == [(id(x), 2), (id(reordered), 2)]
    for left, right in zip(actual, expected, strict=True):
        assert list(left.columns) == list(right.columns)
        np.testing.assert_allclose(left, right, atol=tol, rtol=tol, equal_nan=True)


def test_shared_alpha_zero_keeps_least_squares_fallback(monkeypatch):
    x = np.zeros((30, 5), dtype=float)
    ys = [np.arange(30.0), np.arange(30.0)[::-1]]
    expected = [core.bagging_ridge_cpu_batched(x, y, alpha=0, n_estimators=9) for y in ys]

    def triangular_should_not_run(*args, **kwargs):
        raise AssertionError("singular Cholesky factors must not be used")

    monkeypatch.setattr(core, "_solve_shared_cholesky", triangular_should_not_run)
    actual = core.bagging_ridge_cpu_many([x, x], ys, alpha=0, n_estimators=9, n_jobs=1)
    for left, right in zip(actual, expected, strict=True):
        pd.testing.assert_frame_equal(left, right)


@pytest.mark.parametrize("scaling", [False, True])
def test_adapter_reuses_only_ordered_design_including_state_columns(monkeypatch, scaling):
    rng = np.random.default_rng(21)
    gem = pd.DataFrame(rng.normal(size=(64, 6)), columns=list("ABCDEF"))
    gem["state"] = np.linspace(0, 1, len(gem))
    net = SimpleNamespace(
        gem=gem, gem_standerdized=gem * 1.7,
        TFdict={"A": ["D", "E"], "B": ["D", "E"], "C": ["D", "E"]},
        cellstate=gem[["state"]], all_genes=np.array(list("ABCDEF")),
        fitted_genes=[], failed_genes=[], stats_dict={}, coefs_dict={},
    )
    prepare = adapter._prepare_target

    def ordered(net, target, detected):
        reg, _ = prepare(net, target, detected)
        reg = sorted(reg, reverse=(target == "C"))
        return reg, reg + ["state"]

    monkeypatch.setattr(adapter, "_prepare_target", ordered)
    expected = {}
    frame = net.gem_standerdized if scaling else net.gem
    for target in "ABC":
        reg, columns = ordered(net, target, list(net.gem.columns))
        coefficients = core.bagging_ridge_cpu(
            frame[columns].values, net.gem[target].values, feature_names=columns,
            n_estimators=11, n_jobs=1,
        )
        selected = adapter._celloracle_intersect(reg, coefficients.columns.values)
        expected[target] = coefficients[selected]
    fit = adapter.bagging_ridge_cpu_many
    seen = []

    def observed(matrices, ys, *, feature_names, **kwargs):
        for i in range(len(matrices)):
            for j in range(i):
                assert (matrices[i] is matrices[j]) == (feature_names[i] == feature_names[j])
        seen.append(feature_names)
        return fit(matrices, ys, feature_names=feature_names, **kwargs)

    monkeypatch.setattr(adapter, "bagging_ridge_cpu_many", observed)
    target_order = adapter._celloracle_intersect(["A", "B", "C"], net.TFdict.keys())
    target_order = adapter._celloracle_intersect(target_order, net.all_genes)
    adapter.fit_genes_fast(
        net, target_genes=["A", "B", "C"], scaling=scaling, bagging_number=11,
        backend="cpu", n_jobs=1, target_batch_size=8, save_coefs=True, verbose=False,
    )
    assert len(seen) == 1
    assert net.fitted_genes == target_order
    for target in target_order:
        pd.testing.assert_frame_equal(net.coefs_dict[target], expected[target],
                                      check_exact=False, atol=1e-12, rtol=1e-12)


def test_duplicate_predictor_names_keep_independent_sklearn_path(monkeypatch):
    rng = np.random.default_rng(2)
    x = rng.normal(size=(30, 2))
    ys = [rng.normal(size=30), rng.normal(size=30)]
    fallback_calls = []

    def sklearn_fallback(X, y, *, feature_names, **kwargs):
        fallback_calls.append(feature_names.tolist())
        return pd.DataFrame([[1.0, 2.0]], columns=feature_names)

    monkeypatch.setattr(core, "bagging_ridge_cpu", sklearn_fallback)
    result = core.bagging_ridge_cpu_many(
        [x, x], ys, feature_names=[["same", "same"]] * 2, n_jobs=1,
    )
    assert fallback_calls == [["same", "same"]] * 2
    assert [list(frame.columns) for frame in result] == [["same", "same"]] * 2


def test_schedule_cache_reuses_exact_draws_across_target_batches(monkeypatch):
    rng = np.random.default_rng(23)
    x = rng.normal(size=(31, 6))
    ys = [rng.normal(size=31), rng.normal(size=31)]
    expected = [core.bagging_ridge_cpu_batched(x, y, n_estimators=9) for y in ys]
    generate = core.generate_bagging_schedule
    calls = []

    def observed(*args, **kwargs):
        calls.append(args)
        return generate(*args, **kwargs)

    monkeypatch.setattr(core, "generate_bagging_schedule", observed)
    cache = {}
    actual = [core.bagging_ridge_cpu_many(
        [x], [y], n_estimators=9, n_jobs=1, schedule_cache=cache,
    )[0] for y in ys]
    assert calls == [(31, 6, 9)]
    for left, right in zip(actual, expected, strict=True):
        pd.testing.assert_frame_equal(left, right)
    fixed = generate(31, 6, 9, random_state=75)
    override = core.bagging_ridge_cpu_many(
        [x], [ys[0]], n_estimators=9, n_jobs=1, schedule=fixed,
        schedule_cache=cache,
    )[0]
    reference = core.bagging_ridge_cpu_batched(x, ys[0], n_estimators=9, schedule=fixed)
    pd.testing.assert_frame_equal(override, reference)
    assert calls == [(31, 6, 9)]
