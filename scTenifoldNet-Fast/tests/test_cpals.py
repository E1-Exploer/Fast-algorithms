import numpy as np
from scipy import sparse

from sctenifoldfast import cp_als_sparse


def test_mean_reconstruction_matches_slice_average():
    rng = np.random.default_rng(2)
    genes, n_net, rank = 16, 4, 3
    networks = []
    for _ in range(n_net):
        dense = rng.normal(size=(genes, genes))
        dense[np.abs(dense) < 0.8] = 0.0
        networks.append(sparse.csr_matrix(dense))
    init = (
        rng.standard_normal((genes, rank)),
        rng.standard_normal((genes, rank)),
        rng.standard_normal((n_net, rank)),
    )
    mean = cp_als_sparse(
        networks, rank=rank, max_iter=8, tol=1e-8, init=init, reconstruct="mean"
    )
    full = cp_als_sparse(
        networks, rank=rank, max_iter=8, tol=1e-8, init=init, reconstruct="full_mean"
    )
    np.testing.assert_allclose(mean.network, full.network, atol=1e-12, rtol=1e-12)
    assert mean.iterations == full.iterations
