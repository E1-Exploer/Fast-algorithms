"""Bound secular workspace and check the explicitly optional CP reassociation."""
import importlib

import numpy as np
import pytest
from scipy import sparse

from sctenifoldfast import cp_als_sparse, standardize_like_r
from sctenifoldfast.secular import secular_topr_batch

pcnet_module = importlib.import_module("sctenifoldfast.pcnet")


def _full_secular(x, components):
    values, basis = np.linalg.eigh(x @ x.T)
    values = values[::-1].copy()
    basis = np.ascontiguousarray(basis[:, ::-1])
    coordinates = basis.T @ x
    mus, vecs = secular_topr_batch(values, coordinates, components, n_jobs=1)
    alpha = np.einsum("nrk,nk->rk", vecs, coordinates) / mus
    reduced = np.einsum("nrk,rk->nk", vecs, alpha)
    result = (basis @ reduced).T @ x
    np.fill_diagonal(result, 0)
    return result


@pytest.mark.parametrize("chunk", [1, 7, 32, 300])
def test_secular_consumes_bounded_vectors_without_changing_coefficients(monkeypatch, chunk):
    rng = np.random.default_rng(21)
    x = standardize_like_r(rng.poisson(2, (79, 32)).astype(float) + .1)
    reference = _full_secular(x, 3)
    seen = []
    original = pcnet_module.secular_topr_batch

    def observe(values, coordinates, components, **kwargs):
        seen.append(coordinates.shape[1])
        return original(values, coordinates, components, **kwargs)

    monkeypatch.setattr(pcnet_module, "secular_topr_batch", observe)
    actual = pcnet_module.pcr_coefficients_secular(x, 3, n_jobs=1, gene_chunk=chunk)
    assert max(seen) <= chunk
    assert sum(seen) == x.shape[1]
    np.testing.assert_allclose(actual, reference, rtol=2e-13, atol=2e-13)


def test_optional_cp_reuses_sparse_products_without_skipping_updates(monkeypatch):
    rng = np.random.default_rng(21)
    genes, copies, rank, iterations = 31, 3, 2, 12
    networks = [sparse.random(genes, genes, density=.25, random_state=rng,
                              data_rvs=lambda size: rng.normal(size=size), format="csr")
                for _ in range(copies)]
    counts = []
    original = sparse.csr_matrix.__matmul__

    def observe(self, other):
        if getattr(other, "shape", None) == (genes, rank):
            counts.append(1)
        return original(self, other)

    monkeypatch.setattr(sparse.csr_matrix, "__matmul__", observe)
    reference = cp_als_sparse(networks, rank=rank, max_iter=iterations, tol=0, seed=21)
    assert len(counts) == copies * iterations * 3
    counts.clear()
    cached = cp_als_sparse(networks, rank=rank, max_iter=iterations, tol=0,
                           seed=21, reuse_products=True)
    assert len(counts) == copies * (iterations * 2 + 1)
    assert reference.iterations == cached.iterations == iterations
    np.testing.assert_allclose(cached.network, reference.network, rtol=1e-10, atol=1e-10)
    # The default remains the historical arithmetic, including rounding.
    default_again = cp_als_sparse(networks, rank=rank, max_iter=iterations, tol=0, seed=21)
    np.testing.assert_array_equal(default_again.network, reference.network)
