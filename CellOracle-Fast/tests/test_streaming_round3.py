from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

import celloraclefast.adapter as adapter
import celloraclefast.core as core
from celloraclefast.sampling import BaggingSchedule, generate_bagging_schedule


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('block', [1, 7, 16, 128])
def test_block_summary_matches_missing_and_degenerate_columns(dtype, block):
    rng = np.random.default_rng(45)
    values = rng.normal(size=(201, 10)).astype(dtype)
    values[:, 0] = np.nan  # zero observations
    values[:, 1] = np.nan
    values[37, 1] = 2  # one observation
    values[:, 2] = 0
    values[:, 3] = 0.125
    values[:, 4] = dtype(1e5) + np.arange(201, dtype=dtype) % 7 / 8
    values[:, 5] = dtype(0.125) + (np.arange(201) % 2) * np.spacing(dtype(0.125))
    values[::3, 6] = np.nan
    values[::2, 7] = np.nan
    values[:, 8] = np.nan
    values[0, 8] = np.inf
    values[:, 9] = np.nan
    values[:2, 9] = [-np.inf, np.inf]
    names = np.asarray([str(i) for i in range(10)])
    # Coefficient frames select columns before statistics; columns are contiguous.
    frame = pd.DataFrame(np.asfortranarray(values), columns=names)
    with np.errstate(all='ignore'), pytest.warns(RuntimeWarning):
        expected = core.stats_from_coefficients(frame)
    summary = core._CoefficientSummary(1, 10, dtype, len(values))
    for start in range(0, len(values), block):
        summary.update(0, 1, values[None, start:start + block])
    actual = summary.frames([names], np.arange(10))[0]
    assert actual['coef_mean'].dtype == dtype
    np.testing.assert_array_equal(summary.count[0], np.isfinite(values).sum(axis=0))
    np.testing.assert_array_equal(np.isnan(actual), np.isnan(expected))
    np.testing.assert_array_equal(np.isposinf(actual), np.isposinf(expected))
    np.testing.assert_array_equal(np.isneginf(actual), np.isneginf(expected))
    np.testing.assert_allclose(actual, expected, rtol=2e-6 if dtype == np.float32 else 3e-13,
                               atol=2e-7 if dtype == np.float32 else 3e-13, equal_nan=True)


@pytest.mark.parametrize('dtype,tol', [(np.float32, 3e-6), (np.float64, 2e-12)])
@pytest.mark.parametrize('summary_only', [False, True])
def test_shared_targets_across_tiles_keep_draws_and_results(monkeypatch, dtype, tol, summary_only):
    rng = np.random.default_rng(26)
    x = rng.normal(size=(61, 7)).astype(dtype)
    ys = [rng.normal(size=61).astype(dtype) for _ in range(9)]
    names = [f'TF{i}' for i in range(7)]
    schedule = generate_bagging_schedule(61, 7, 31)
    features_before = schedule.features.copy()
    samples_before = schedule.samples.copy()
    expected = core.bagging_ridge_cpu_many([x] * 9, ys, feature_names=[names] * 9,
        n_estimators=31, n_jobs=1, schedule=schedule, target_batch_size=2)
    observed_sizes = []
    observed_factors = []
    update = core._CoefficientSummary.update
    cholesky = np.linalg.cholesky
    def count_factor(gram):
        observed_factors.append(gram.shape[0])
        return cholesky(gram)
    def count_block(self, start, stop, block):
        observed_sizes.append(block.shape)
        return update(self, start, stop, block)
    monkeypatch.setattr(np.linalg, 'cholesky', count_factor)
    monkeypatch.setattr(core._CoefficientSummary, 'update', count_block)
    actual = core.bagging_ridge_cpu_many([x] * 9, ys, feature_names=[names] * 9,
        n_estimators=31, n_jobs=1, schedule=schedule, target_batch_size=2,
        bag_batch_size=6, summary_only=summary_only)
    assert sum(observed_factors) == 31  # not 9 × 31 or 5 target tiles × 31
    assert max(observed_factors) <= 6
    if summary_only:
        assert max(s[0] for s in observed_sizes) <= 2
        assert max(s[1] for s in observed_sizes) <= 6
    np.testing.assert_array_equal(schedule.samples, samples_before)
    np.testing.assert_array_equal(schedule.features, features_before)
    for left, right in zip(actual, expected, strict=True):
        if summary_only:
            right = core.stats_from_coefficients(right)
        assert list(left.index) == list(right.index)
        assert list(left.columns) == list(right.columns)
        np.testing.assert_allclose(left, right, rtol=tol, atol=tol, equal_nan=True)


def test_summary_singular_fallback_and_features_never_selected():
    x = np.zeros((17, 5))
    y = np.arange(17.)
    schedule = BaggingSchedule(features=np.array([[2], [2], [3]]),
                              samples=np.tile(np.arange(17), (3, 1)), seeds=np.arange(3))
    full = core.bagging_ridge_cpu_many([x, x], [y, y], alpha=0, n_estimators=3,
        schedule=schedule, n_jobs=1)
    summary = core.bagging_ridge_cpu_many([x, x], [y, y], alpha=0, n_estimators=3,
        schedule=schedule, n_jobs=1, summary_only=True, bag_batch_size=1)
    for left, right in zip(summary, full, strict=True):
        pd.testing.assert_frame_equal(left, core.stats_from_coefficients(right))
        assert list(left.index) == ['x2', 'x3']


@pytest.mark.parametrize('solver,names', [('svd', ['a', 'b']), ('auto', ['a', 'a'])])
def test_summary_reference_fallback(solver, names):
    rng = np.random.default_rng(28)
    x = rng.normal(size=(29, 2))
    y = rng.normal(size=29)
    expected = core.bagging_ridge_cpu_many([x], [y], feature_names=[names],
        n_estimators=7, solver=solver, n_jobs=1)[0]
    actual = core.bagging_ridge_cpu_many([x], [y], feature_names=[names],
        n_estimators=7, solver=solver, n_jobs=1, summary_only=True)[0]
    pd.testing.assert_frame_equal(actual, core.stats_from_coefficients(expected))


@pytest.mark.parametrize('save_coefs', [False, True])
def test_adapter_groups_full_ordered_design_across_previous_batches(monkeypatch, save_coefs):
    rng = np.random.default_rng(29)
    names = list('ABCDEFGH') + ['state']
    gem = pd.DataFrame(rng.normal(size=(73, 9)), columns=names)
    def make_net():
        return SimpleNamespace(gem=gem, gem_standerdized=gem * 1.5,
            TFdict={name: ['F', 'G', 'H'] for name in 'ABCDE'}, cellstate=gem[['state']],
            all_genes=names, fitted_genes=[], failed_genes=[], stats_dict={}, coefs_dict={})
    original_prepare = adapter._prepare_target
    def prepare(net, target, detected):
        regs, _ = original_prepare(net, target, detected)
        regs = sorted(regs, reverse=target in 'DE')
        return regs, regs + ['state']
    monkeypatch.setattr(adapter, '_prepare_target', prepare)
    net = make_net()
    expected = {}
    for target in 'ABCDE':
        regs, columns = prepare(net, target, names)
        coef = core.bagging_ridge_cpu_batched(gem[columns].values * 1.5,
            gem[target].values, feature_names=columns, n_estimators=19)
        selected = adapter._celloracle_intersect(regs, coef.columns)
        expected[target] = coef[selected]
    cholesky = np.linalg.cholesky
    factors = []
    def observed(gram):
        factors.append(gram.shape[0])
        return cholesky(gram)
    monkeypatch.setattr(np.linalg, 'cholesky', observed)
    report = adapter.fit_genes_fast(net, bagging_number=19, target_batch_size=1,
        bag_batch_size=5, save_coefs=save_coefs, backend='cpu', n_jobs=1, verbose=False)
    assert sum(factors) == 2 * 19
    assert report.cpu_genes == 5
    order = adapter._celloracle_intersect(adapter._celloracle_intersect(names, net.TFdict), names)
    assert net.fitted_genes == order
    assert list(net.stats_dict) == order
    assert list(net.coefs_dict) == (order if save_coefs else [])
    for target in order:
        pd.testing.assert_frame_equal(net.stats_dict[target], core.stats_from_coefficients(expected[target]),
                                      check_exact=False, atol=2e-12, rtol=2e-12)
        if save_coefs:
            pd.testing.assert_frame_equal(net.coefs_dict[target], expected[target],
                                          check_exact=False, atol=2e-12, rtol=2e-12)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('n_bags', [1, 3, 7, 8, 9, 17, 127, 128, 129, 200, 257, 513])
def test_native_mean_constant_near_constant_and_pairwise_boundaries(dtype, n_bags):
    rng = np.random.default_rng(90)
    values = rng.normal(size=(n_bags, 5)).astype(dtype)
    values[:, 0] = dtype(0.1)
    values[:, 1] = dtype(0.1) + (np.arange(n_bags) % 2) * np.spacing(dtype(0.1))
    values[::3, 2] = np.nan
    values[:, 3] = dtype(1e4) + (np.arange(n_bags) % 3) * np.spacing(dtype(1e4))
    values[::7, 4] = np.nan
    names = np.asarray(list('abcde'))
    expected = core.stats_from_coefficients(pd.DataFrame(np.asfortranarray(values), columns=names))
    for block in (1, 7, 16, 64):
        summary = core._CoefficientSummary(1, 5, dtype, n_bags)
        for start in range(0, n_bags, block):
            summary.update(0, 1, values[None, start:start + block])
        actual = summary.frames([names], np.arange(5))[0]
        np.testing.assert_array_equal(actual['coef_mean'], expected['coef_mean'])
        np.testing.assert_array_equal(np.isinf(actual), np.isinf(expected))
        np.testing.assert_allclose(actual, expected, rtol=3e-13, atol=3e-13, equal_nan=True)



def test_summary_default_bounds_bags_and_duplicate_state_keeps_reference(monkeypatch):
    rng = np.random.default_rng(42)
    x = rng.normal(size=(31, 3))
    observed = []
    update = core._CoefficientSummary.update
    def count(self, start, stop, values):
        observed.append(values.shape[1])
        return update(self, start, stop, values)
    monkeypatch.setattr(core._CoefficientSummary, "update", count)
    core.bagging_ridge_cpu_many([x], [x[:, 0]], n_estimators=39, n_jobs=1, summary_only=True)
    assert max(observed) <= 16
    gem = pd.DataFrame(rng.normal(size=(41, 3)), columns=list('ABC'))
    def make_net():
        return SimpleNamespace(gem=gem, gem_standerdized=gem * 1.5,
            TFdict={'A': ['B']}, cellstate=gem[['B']], all_genes=list('ABC'),
            fitted_genes=[], failed_genes=[], stats_dict={}, coefs_dict={})
    saved, summary = make_net(), make_net()
    for net, save in ((saved, True), (summary, False)):
        adapter.fit_genes_fast(net, backend='cpu', n_jobs=1, bagging_number=17,
                              save_coefs=save, verbose=False)
    pd.testing.assert_frame_equal(saved.stats_dict['A'], summary.stats_dict['A'])
    assert list(saved.stats_dict['A'].index) == list(summary.stats_dict['A'].index)


@pytest.mark.parametrize('save_coefs', [True, False])
def test_duplicate_label_reindex_failure_is_preserved(save_coefs):
    # Some duplicate-name draws make pandas reject reference table assembly.
    # The optimized adapter must not silently coalesce or rename those columns.
    rng = np.random.default_rng(72)
    gem = pd.DataFrame(rng.normal(size=(41, 3)), columns=list('ABC'))
    net = SimpleNamespace(gem=gem, gem_standerdized=gem * 1.5,
        TFdict={'A': ['B', 'C']}, cellstate=gem[['B']], all_genes=list('ABC'),
        fitted_genes=[], failed_genes=[], stats_dict={}, coefs_dict={})
    with pytest.raises(ValueError, match='duplicate labels'):
        adapter.fit_genes_fast(net, backend='cpu', n_jobs=1, bagging_number=17,
                              save_coefs=save_coefs, verbose=False)
    assert net.fitted_genes == []
    assert net.stats_dict == {}
    assert net.coefs_dict == {}



def test_finite_large_coefficients_require_replay_instead_of_false_p_one():
    names = np.asarray(['TF'])
    values = np.array([1e154, 1e154, 0., 0.])[:, None]
    reference = core.stats_from_coefficients(pd.DataFrame(values, columns=names))
    assert reference.loc['TF', 'p'] == pytest.approx(0.18169011381620936, abs=1e-15)
    summary = core._CoefficientSummary(1, 1, np.float64, 4)
    summary.update(0, 1, values[None])
    with pytest.raises(FloatingPointError, match=r'replay targets \[0\]'):
        summary.frames([names], np.array([0]))
    calls = []
    def replay(index):
        calls.append(index)
        return reference
    observed = summary.frames([names], np.array([0]), overflow_fallback=replay)[0]
    assert calls == [0]
    pd.testing.assert_frame_equal(observed, reference)


@pytest.mark.parametrize('scale', [1e154, 1e155])
@pytest.mark.parametrize('bag_block', [1, 3, 4])
def test_public_summary_replays_only_extreme_target_and_matches_old_statistics(monkeypatch, scale, bag_block):
    # Real finite X/y and explicit legal bootstrap draws yield coefficients
    # [scale, scale, 0, 0]. No mocked ridge solver is involved.
    x = np.array([-1., 1., -1., 1.])[:, None]
    extreme = np.array([-scale, scale, 0., 0.])
    ordinary = np.array([-1., 1., -1., 1.])
    schedule = BaggingSchedule(features=np.zeros((4, 1), dtype=np.int64),
        samples=np.array([[0, 1, 0, 1], [0, 1, 0, 1], [2, 3, 2, 3], [2, 3, 2, 3]]),
        seeds=np.arange(4))
    kwargs = dict(feature_names=[['TF'], ['TF']], n_estimators=4, alpha=0.,
                  n_jobs=1, schedule=schedule, target_batch_size=2, bag_batch_size=bag_block)
    full = core.bagging_ridge_cpu_many([x, x], [extreme, ordinary], **kwargs)
    np.testing.assert_array_equal(full[0].to_numpy()[:, 0], [scale, scale, 0., 0.])
    replay = core._replay_summary_target
    calls = []
    def observed(X, y, names, **kw):
        calls.append(y.copy())
        return replay(X, y, names, **kw)
    monkeypatch.setattr(core, '_replay_summary_target', observed)
    with np.errstate(all='ignore'):
        actual = core.bagging_ridge_cpu_many([x, x], [extreme, ordinary],
                                            summary_only=True, **kwargs)
        expected = [core.stats_from_coefficients(frame) for frame in full]
    assert len(calls) == 1
    np.testing.assert_array_equal(calls[0], extreme)
    for left, right in zip(actual, expected, strict=True):
        pd.testing.assert_frame_equal(left, right, check_exact=True)
    if scale == 1e154:
        assert actual[0].loc['TF', 'p'] == pytest.approx(0.18169011381620936, abs=1e-15)
        assert actual[0].loc['TF', '-logp'] == pytest.approx(0.7406687030269978, abs=1e-15)
    else:
        # The old centered sum itself overflows in this case: retain p=1.
        assert actual[0].loc['TF', 'p'] == 1.0


def test_public_summary_preserves_overflow_of_old_native_mean(monkeypatch):
    x = np.array([-1., 1., -1., 1.])[:, None]
    y = 1e307 * x[:, 0]
    schedule = BaggingSchedule(features=np.zeros((24, 1), dtype=np.int64),
        samples=np.tile(np.arange(4), (24, 1)), seeds=np.arange(24))
    kwargs = dict(n_estimators=24, alpha=0., n_jobs=1, schedule=schedule, bag_batch_size=3)
    full = core.bagging_ridge_cpu_many([x], [y], **kwargs)[0]
    assert np.isfinite(full.to_numpy()).all()
    replay = core._replay_summary_target
    calls = []
    def observed(*args, **kw):
        calls.append(True)
        return replay(*args, **kw)
    monkeypatch.setattr(core, '_replay_summary_target', observed)
    with np.errstate(all='ignore'):
        expected = core.stats_from_coefficients(full)
        actual = core.bagging_ridge_cpu_many([x], [y], summary_only=True, **kwargs)[0]
    assert calls == [True]
    assert np.isposinf(expected.iloc[0]['coef_mean'])
    assert expected.iloc[0]['p'] == 1.0
    pd.testing.assert_frame_equal(actual, expected, check_exact=True)
