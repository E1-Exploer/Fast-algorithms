import numpy as np
from numpy.linalg import eigh, norm

from sctenifoldfast.secular import secular_topr


def test_secular_matches_dense_downdate():
    rng = np.random.default_rng(0)
    cells, genes = 12, 20
    data = rng.normal(size=(cells, genes))
    gram = data @ data.T
    values, basis = eigh(gram)
    values = values[::-1]
    basis = basis[:, ::-1]
    x = data[:, 3]
    z = basis.T @ x
    truth_w, truth_u = eigh(gram - np.outer(x, x))
    truth_w = truth_w[::-1]
    truth_u = truth_u[:, ::-1]

    mus, vecs = secular_topr(values, z, 4)
    recovered = basis @ vecs
    np.testing.assert_allclose(mus, truth_w[:4], atol=1e-10, rtol=1e-10)
    for i in range(4):
        err = min(norm(recovered[:, i] - truth_u[:, i]), norm(recovered[:, i] + truth_u[:, i]))
        assert err < 1e-8
