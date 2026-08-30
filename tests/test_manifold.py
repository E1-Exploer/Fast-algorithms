import numpy as np

from sctenifoldfast import (
    correspondence_weight,
    d_regulation,
    joint_laplacian_dense,
    joint_laplacian_matvec,
    manifold_alignment,
)


def _named_networks(n=16, seed=3):
    rng = np.random.default_rng(seed)
    names = np.array([f"g{i}" for i in range(n)], dtype=object)
    x = rng.normal(scale=0.2, size=(n, n))
    y = x + rng.normal(scale=0.05, size=(n, n))
    np.fill_diagonal(x, 0.0)
    np.fill_diagonal(y, 0.0)
    return x, y, names


def test_structured_matvec_matches_dense_laplacian():
    x, y, _names = _named_networks(20)
    laplacian, mu = joint_laplacian_dense(x, y)
    rng = np.random.default_rng(1)
    z = rng.normal(size=40)
    dense = laplacian @ z
    structured = joint_laplacian_matvec(z, x, y, mu)
    np.testing.assert_allclose(structured, dense, atol=1e-12, rtol=1e-12)
    expected_mu = correspondence_weight(x, y)
    np.testing.assert_allclose(mu, expected_mu)


def test_structured_and_dense_backends_match_on_symmetric_networks():
    x, y, names = _named_networks(18)
    x = 0.5 * (x + x.T)
    y = 0.5 * (y + y.T)
    dense, info_d = manifold_alignment(
        x, y, d=4, x_genes=names, y_genes=names, backend="dense"
    )
    structured, info_s = manifold_alignment(
        x, y, d=4, x_genes=names, y_genes=names, backend="structured"
    )
    assert info_d["n_shared"] == 18
    assert list(info_s["row_names"][:3]) == ["X_g0", "X_g1", "X_g2"]
    np.testing.assert_allclose(info_d["eigenvalues"], info_s["eigenvalues"], atol=1e-8)
    for k in range(4):
        u = dense[:, k]
        v = structured[:, k]
        sign = 1.0 if np.dot(u, v) >= 0 else -1.0
        np.testing.assert_allclose(u, sign * v, atol=1e-7, rtol=1e-6)


def test_cached_scale_matvec_matches_uncached():
    x, y, _names = _named_networks(24)
    laplacian, mu = joint_laplacian_dense(x, y)
    n = x.shape[0]
    scale_x = x.sum(axis=0) + n + mu
    scale_y = y.sum(axis=0) + n + mu
    rng = np.random.default_rng(9)
    z = rng.normal(size=2 * n)
    uncached = joint_laplacian_matvec(z, x, y, mu)
    cached = joint_laplacian_matvec(z, x, y, mu, scale_x=scale_x, scale_y=scale_y)
    np.testing.assert_array_equal(uncached, cached)
    np.testing.assert_allclose(cached, laplacian @ z, atol=1e-12, rtol=1e-12)


def test_auto_prefers_structured_for_midsize_networks():
    x, y, names = _named_networks(80)
    _coords, info = manifold_alignment(
        x, y, d=2, x_genes=names, y_genes=names, backend="auto"
    )
    assert info["backend"] == "structured"
