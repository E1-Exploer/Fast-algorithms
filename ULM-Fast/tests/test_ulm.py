from __future__ import annotations

import numpy as np
from scipy import stats as sts

from ulmfast import ulm
from ulmfast.ulm import _cor, _cov, _tval


def test_matches_decoupler_algebra():
    rng = np.random.default_rng(0)
    n_obs, n_var, n_src = 11, 40, 5
    mat = rng.normal(size=(n_obs, n_var))
    adj = rng.normal(size=(n_var, n_src))
    out = ulm(mat, adj)
    r = _cor(adj, mat.T)
    df = n_var - 2
    t = _tval(r, df)
    pv = sts.t.sf(np.abs(t), df) * 2
    np.testing.assert_allclose(out.correlation, r)
    np.testing.assert_allclose(out.tvalue, t)
    np.testing.assert_allclose(out.pvalue, pv)
    assert out.df == df


def test_single_source_matches_linregress():
    rng = np.random.default_rng(1)
    n_var = 50
    x = rng.normal(size=n_var)
    y = 0.4 * x + rng.normal(size=n_var, scale=0.2)
    mat = y.reshape(1, -1)
    adj = x.reshape(-1, 1)
    out = ulm(mat, adj)
    lr = sts.linregress(x, y)
    # t of slope
    t_ref = lr.slope / lr.stderr
    np.testing.assert_allclose(out.tvalue[0, 0], t_ref, rtol=1e-10, atol=1e-10)


def test_cov_formula():
    rng = np.random.default_rng(2)
    A = rng.normal(size=(20, 3))
    b = rng.normal(size=(20, 4))
    got = _cov(A, b)
    want = np.dot(b.T - b.mean(), A - A.mean(axis=0)) / (20 - 1)
    np.testing.assert_allclose(got, want)
