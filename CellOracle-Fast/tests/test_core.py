import numpy as np
import pandas as pd
import pytest
from scipy.stats import ttest_1samp
from sklearn.ensemble import BaggingRegressor
from sklearn.linear_model import Ridge

from celloraclefast import (
    bagging_ridge_cpu,
    bagging_ridge_cpu_batched,
    bagging_ridge_cpu_many,
    bagging_ridge_gpu,
    bagging_ridge_gpu_many,
    cuda_available,
    stats_from_coefficients,
)


@pytest.mark.skipif(not cuda_available(), reason="CUDA unavailable")
@pytest.mark.parametrize("dtype,tolerance", [(np.float32, 2e-5), (np.float64, 1e-10)])
def test_gpu_matches_sklearn(dtype, tolerance):
    rng = np.random.RandomState(4)
    X = rng.normal(size=(211, 13)).astype(dtype)
    y = rng.normal(size=211).astype(dtype)
    names = [f"tf{i}" for i in range(X.shape[1])]

    reference = bagging_ridge_cpu(
        X, y, feature_names=names, n_estimators=31, alpha=1, n_jobs=1
    )
    observed = bagging_ridge_gpu(
        X,
        y,
        feature_names=names,
        n_estimators=31,
        alpha=1,
        bag_batch_size=7,
    )

    assert list(observed.columns) == list(reference.columns)
    np.testing.assert_allclose(
        observed.to_numpy(),
        reference.to_numpy(),
        atol=tolerance,
        rtol=tolerance,
        equal_nan=True,
    )
    reference_stats = stats_from_coefficients(reference)
    observed_stats = stats_from_coefficients(observed)
    np.testing.assert_allclose(
        observed_stats.to_numpy(),
        reference_stats.to_numpy(),
        atol=tolerance * 10,
        rtol=tolerance * 10,
        equal_nan=True,
    )


@pytest.mark.skipif(not cuda_available(), reason="CUDA unavailable")
def test_gpu_result_is_chunk_invariant():
    rng = np.random.RandomState(7)
    X = rng.normal(size=(101, 9)).astype(np.float32)
    y = rng.normal(size=101).astype(np.float32)
    one = bagging_ridge_gpu(X, y, n_estimators=23, bag_batch_size=1)
    many = bagging_ridge_gpu(X, y, n_estimators=23, bag_batch_size=11)
    np.testing.assert_array_equal(np.isnan(one), np.isnan(many))
    np.testing.assert_allclose(one, many, atol=2e-6, rtol=2e-6, equal_nan=True)


@pytest.mark.skipif(not cuda_available(), reason="CUDA unavailable")
def test_multi_target_gpu_matches_individual_calls():
    rng = np.random.RandomState(18)
    matrices = [rng.normal(size=(151, 12)).astype(np.float32) for _ in range(3)]
    responses = [rng.normal(size=151).astype(np.float32) for _ in range(3)]
    names = [[f"tf{t}_{j}" for j in range(12)] for t in range(3)]
    expected = [
        bagging_ridge_gpu(
            X,
            y,
            feature_names=feature_names,
            n_estimators=19,
            bag_batch_size=5,
        )
        for X, y, feature_names in zip(matrices, responses, names, strict=True)
    ]
    observed = bagging_ridge_gpu_many(
        matrices,
        responses,
        feature_names=names,
        n_estimators=19,
        bag_batch_size=5,
        target_batch_size=2,
    )
    for left, right in zip(expected, observed, strict=True):
        assert list(left.columns) == list(right.columns)
        np.testing.assert_allclose(left, right, atol=2e-6, rtol=2e-6, equal_nan=True)


def test_cpu_many_matches_serial_cpu():
    rng = np.random.RandomState(11)
    matrices = [rng.normal(size=(71, 9)).astype(np.float32) for _ in range(6)]
    responses = [rng.normal(size=71).astype(np.float32) for _ in range(6)]
    names = [[f"tf{t}_{j}" for j in range(9)] for t in range(6)]
    serial = [
        bagging_ridge_cpu_batched(X, y, feature_names=nm, n_estimators=13)
        for X, y, nm in zip(matrices, responses, names, strict=True)
    ]
    for jobs in (-1, 4):
        observed = bagging_ridge_cpu_many(
            matrices, responses, feature_names=names, n_estimators=13, n_jobs=jobs
        )
        for left, right in zip(serial, observed, strict=True):
            assert list(left.columns) == list(right.columns)
            np.testing.assert_allclose(
                left.to_numpy(), right.to_numpy(), atol=2e-6, rtol=2e-6, equal_nan=True
            )


def test_cpu_batched_matches_sklearn(dtype=np.float64):
    rng = np.random.RandomState(19)
    X = rng.normal(size=(97, 11)).astype(dtype)
    y = rng.normal(size=97).astype(dtype)
    names = [f"tf{i}" for i in range(X.shape[1])]
    reference = bagging_ridge_cpu(
        X, y, feature_names=names, n_estimators=17, alpha=1, n_jobs=1
    )
    observed = bagging_ridge_cpu_batched(
        X, y, feature_names=names, n_estimators=17, alpha=1
    )
    assert list(observed.columns) == list(reference.columns)
    np.testing.assert_allclose(
        observed.to_numpy(),
        reference.to_numpy(),
        atol=1e-6,
        rtol=1e-6,
        equal_nan=True,
    )


def test_cpu_many_shared_X_matches_separate():
    rng = np.random.RandomState(3)
    X = rng.normal(size=(80, 10)).astype(np.float64)
    Y = rng.normal(size=(80, 5)).astype(np.float64)
    names = [f"tf{i}" for i in range(10)]
    Xs = [X] * 5
    ys = [Y[:, i] for i in range(5)]
    name_lists = [names] * 5
    shared = bagging_ridge_cpu_many(
        Xs, ys, feature_names=name_lists, n_estimators=11, n_jobs=1
    )
    separate = [
        bagging_ridge_cpu_batched(X.copy(), yi, feature_names=names, n_estimators=11)
        for yi in ys
    ]
    for left, right in zip(shared, separate, strict=True):
        np.testing.assert_allclose(
            left.to_numpy(), right.to_numpy(), atol=1e-10, rtol=1e-10, equal_nan=True
        )


def test_cpu_handles_single_predictor():
    rng = np.random.RandomState(8)
    X = rng.normal(size=(50, 1)).astype(np.float32)
    y = rng.normal(size=50).astype(np.float32)
    result = bagging_ridge_cpu(X, y, n_estimators=5, n_jobs=1)
    assert result.shape == (5, 1)
    assert np.isfinite(result.to_numpy()).all()


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
@pytest.mark.parametrize("n_features,n_estimators", [(1, 3), (9, 1), (9, 7)])
def test_cpu_matches_original_sklearn_series_assembly(dtype, n_features, n_estimators):
    rng = np.random.RandomState(67)
    X = rng.normal(size=(31, n_features)).astype(dtype)
    y = rng.normal(size=31).astype(dtype)
    names = np.asarray([f"tf{i}" for i in range(n_features)], dtype=object)
    kwargs = dict(n_estimators=n_estimators, bootstrap=True, max_features=0.8,
                  random_state=123, n_jobs=1)
    ridge = Ridge(alpha=1.0, solver="auto", random_state=123)
    try:
        model = BaggingRegressor(estimator=ridge, **kwargs)
    except TypeError:
        model = BaggingRegressor(base_estimator=ridge, **kwargs)
    model.fit(X, y)
    expected = pd.concat(
        [pd.Series(est.coef_, index=names[idx])
         for est, idx in zip(model.estimators_, model.estimators_features_, strict=True)],
        axis=1, sort=False,
    ).transpose()
    observed = bagging_ridge_cpu(
        X, y, feature_names=names, n_estimators=n_estimators, n_jobs=1
    )
    pd.testing.assert_frame_equal(observed, expected, check_exact=True)
    pd.testing.assert_frame_equal(
        stats_from_coefficients(observed), stats_from_coefficients(expected),
        check_exact=True,
    )


def test_duplicate_feature_names_keep_pandas_assembly_semantics():
    from types import SimpleNamespace
    from celloraclefast.core import _coefficient_frame

    model = SimpleNamespace(
        estimators_=[SimpleNamespace(coef_=np.array([1.0, 2.0]))],
        estimators_features_=[np.array([0, 1])],
    )
    names = np.array(["same", "same"], dtype=object)
    expected = pd.Series([1.0, 2.0], index=names).to_frame().transpose()
    pd.testing.assert_frame_equal(_coefficient_frame(model, names), expected)


@pytest.mark.parametrize("dtype,tolerance", [(np.float32, 2e-5), (np.float64, 1e-12)])
def test_vectorized_stats_matches_column_reference(dtype, tolerance):
    rng = np.random.RandomState(23)
    values = rng.normal(size=(200, 40)).astype(dtype)
    values[rng.random_sample(values.shape) < 0.2] = np.nan
    frame = pd.DataFrame(values, columns=[f"tf{i}" for i in range(values.shape[1])])
    observed = stats_from_coefficients(frame)
    mean = frame.mean()
    pvalue = frame.apply(lambda x: ttest_1samp(x.dropna(), 0)[1])
    expected = pd.DataFrame(
        {
            "coef_mean": mean,
            "coef_abs": mean.abs(),
            "p": pvalue,
            "-logp": -np.log10(pvalue.fillna(1)),
        }
    )
    np.testing.assert_allclose(
        observed.to_numpy(),
        expected.to_numpy(),
        atol=tolerance,
        rtol=tolerance,
    )


def test_vectorized_stats_degenerate_columns():
    frame = pd.DataFrame(
        {
            "single": [np.nan, 2.0, np.nan],
            "zeros": [0.0, 0.0, 0.0],
            "mixed": [1.0, -1.0, np.nan],
        }
    )
    observed = stats_from_coefficients(frame)
    assert observed.loc["single", "coef_mean"] == 2.0
    assert observed.loc["single", "p"] == 1.0
    assert observed.loc["zeros", "p"] == 1.0
    assert observed.loc["mixed", "p"] == 1.0
