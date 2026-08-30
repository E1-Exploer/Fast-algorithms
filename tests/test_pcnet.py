import numpy as np
import pytest

from sctenifoldfast import (
    cuda_available,
    pcnet,
    pcr_coefficients_direct,
    pcr_coefficients_gpu,
    pcr_coefficients_loo,
    pcr_coefficients_secular,
    standardize_like_r,
)


def _toy_counts(genes=40, cells=25, seed=4):
    rng = np.random.default_rng(seed)
    raw = rng.poisson(2.0, size=(genes, cells)).astype(np.float64) + 0.2
    return raw


def test_loo_and_secular_match_direct_pcr():
    X = standardize_like_r(_toy_counts())
    reference = pcr_coefficients_direct(X, 3)
    leave_one = pcr_coefficients_loo(X, 3)
    secular = pcr_coefficients_secular(X, 3)
    np.testing.assert_allclose(leave_one, reference, atol=1e-12, rtol=1e-10)
    np.testing.assert_allclose(secular, reference, atol=1e-8, rtol=1e-7)


def test_pcnet_postprocess_scale_and_quantile():
    counts = _toy_counts()
    network, backend = pcnet(counts, n_comp=3, scale_scores=True, q=0.8, backend="secular")
    assert backend == "secular" or backend in {"direct", "loo", "gpu"}
    assert network.shape == (counts.shape[0], counts.shape[0])
    np.testing.assert_allclose(np.diag(network), 0.0)
    assert float(np.max(np.abs(network))) <= 1.0 + 1e-12
    assert np.mean(network == 0) > 0.5


@pytest.mark.skipif(not cuda_available(), reason="CUDA unavailable")
def test_gpu_matches_direct():
    X = standardize_like_r(_toy_counts(genes=36, cells=20))
    reference = pcr_coefficients_direct(X, 3)
    observed = pcr_coefficients_gpu(X, 3, chunk=7)
    np.testing.assert_allclose(observed, reference, atol=1e-10, rtol=1e-9)
