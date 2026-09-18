"""Regression coverage for bounded workspaces and unchanged estimators."""
from __future__ import annotations

import numpy as np
import pytest
from scipy.stats import rankdata

from gsvafast import plage, scale_genes, ssgsea, zscore
from gsvafast import gsva as implementation


def _problem():
    rng = np.random.default_rng(104)
    # UMI-like ties, unequal and duplicate gene-set entries, and a read-only
    # noncontiguous view cover the data handling changed by this release.
    storage = rng.integers(0, 8, size=(47, 62)).astype(np.float64)
    X = storage[:, ::2]
    X.flags.writeable = False
    sets = [np.array([8, 2, 8]), np.arange(3, 44), np.array([0, 5, 19, 30, 46])]
    return X, sets


def _reference_ssgsea(X, sets, alpha, normalize):
    """Independent rankdata + stable sort reference to the GSVA walk."""
    ranks = rankdata(X, axis=0, method="average").astype(np.int64)
    order = np.argsort(-ranks, axis=0, kind="stable")
    position = np.empty_like(order)
    position[order, np.arange(X.shape[1])] = np.arange(X.shape[0])[:, None]
    n = X.shape[0]
    out = []
    for indices in sets:
        indices = np.unique(indices)
        w = np.abs(ranks[indices].astype(np.float64)) ** alpha
        term = n - position[indices]
        inside = (w * term).sum(axis=0) / np.maximum(w.sum(axis=0), 1e-300)
        outside = (n * (n + 1) / 2.0 - term.sum(axis=0)) / (n - len(indices))
        out.append(inside - outside)
    scores = np.stack(out)
    if normalize:
        scores /= scores.max() - scores.min()
    return scores


@pytest.mark.parametrize("chunk", [1, 7, 1000])
@pytest.mark.parametrize("normalize", [False, True])
@pytest.mark.parametrize("alpha", [0.0, 0.25, 1.7])
def test_ssgsea_chunked_matches_independent_ranks(chunk, normalize, alpha):
    X, sets = _problem()
    original = X.copy()
    expected = _reference_ssgsea(X, sets, alpha, normalize)
    actual = ssgsea(X, sets, alpha=alpha, normalize=normalize, sample_chunk=chunk)
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-12)
    np.testing.assert_array_equal(X, original)


def test_ssgsea_tiny_workspace_and_global_normalization(monkeypatch):
    X, sets = _problem()
    original = implementation._ssgsea_block
    observed_sizes = []

    def record_block(block, mapped_sets, alpha):
        observed_sizes.append(block.shape[1])
        return original(block, mapped_sets, alpha)

    monkeypatch.setattr(implementation, "_ssgsea_block", record_block)
    actual = ssgsea(X, sets, working_memory_mb=0.001)
    assert observed_sizes == [1] * X.shape[1]
    expected = _reference_ssgsea(X, sets, 0.25, True)
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-12)


def test_real_sized_sets_match_frozen_padded_contractions():
    X, sets = _problem()
    Z = scale_genes(X)
    mapped = implementation._as_sets(sets)
    idx, mask, sizes = implementation._pad_sets(mapped, Z.shape[0])
    padded = implementation._gather_sets(Z, idx, mask)
    expected_zscore = padded.sum(axis=1) / np.sqrt(sizes)[:, None]
    np.testing.assert_allclose(zscore(X, sets), expected_zscore, rtol=0, atol=1e-14)
    # Frozen 0.2.1 PLAGE contraction/eigensolver, including padding.
    gram = np.einsum("sgi,ski->sgk", padded, padded, optimize=True)
    u = np.zeros((len(sets), idx.shape[1]))
    for i, size in enumerate(sizes):
        _, vec = np.linalg.eigh(gram[i, :size, :size])
        u[i, :size] = vec[:, -1]
    expected = np.einsum("sgn,sg->sn", padded, u, optimize=True)
    expected /= np.linalg.norm(expected, axis=1, keepdims=True)
    actual = plage(X, sets)
    actual[np.sum(actual * expected, axis=1) < 0] *= -1
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-12)


@pytest.mark.parametrize("kwargs", [
    {"sample_chunk": 0}, {"sample_chunk": -1},
    {"working_memory_mb": 0}, {"working_memory_mb": float("inf")},
])
def test_ssgsea_rejects_invalid_workspace(kwargs):
    X, sets = _problem()
    with pytest.raises(ValueError):
        ssgsea(X, sets, **kwargs)


@pytest.mark.parametrize("function", [plage, zscore, ssgsea])
def test_set_bounds_remain_checked(function):
    X, _ = _problem()
    with pytest.raises(ValueError, match="exceeds"):
        function(X, [np.array([X.shape[0]])])
