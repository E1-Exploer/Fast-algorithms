import numpy as np
import pytest

from celloraclefast import (
    bagging_ridge_cpu,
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


def test_cpu_handles_single_predictor():
    rng = np.random.RandomState(8)
    X = rng.normal(size=(50, 1)).astype(np.float32)
    y = rng.normal(size=50).astype(np.float32)
    result = bagging_ridge_cpu(X, y, n_estimators=5, n_jobs=1)
    assert result.shape == (5, 1)
    assert np.isfinite(result.to_numpy()).all()
