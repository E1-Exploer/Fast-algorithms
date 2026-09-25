"""GENIE3 and GRNBoost2 return finite importances aligned with arboreto."""

from __future__ import annotations

import numpy as np
from scipy.stats import spearmanr

from arboretofast import genie3_importance, grnboost2_importance, infer_grn


def _forbid_all(n_genes: int) -> np.ndarray:
    """Every gene is a TF; drop self-predictors."""
    return np.arange(n_genes, dtype=int)


def test_genie3_and_grnboost2_are_finite():
    rng = np.random.default_rng(3)
    expr = rng.normal(size=(36, 8))
    names = np.array([f"g{i}" for i in range(8)])
    forbid = _forbid_all(8)
    genie = genie3_importance(expr, n_estimators=8, max_features="sqrt", seed=1, forbid=forbid)
    assert genie.shape == (8, 8)
    assert np.all(np.isfinite(genie))
    assert np.all(np.abs(np.diag(genie)) < 1e-15)
    assert np.all(np.sum(genie, axis=1) > 0)
    boost, used = grnboost2_importance(
        expr,
        n_estimators=30,
        learning_rate=0.05,
        max_features=0.5,
        subsample=0.9,
        max_depth=3,
        early_stop_window_length=10,
        seed=1,
        forbid=forbid,
    )
    assert boost.shape == (8, 8)
    assert np.all(used >= 1)
    assert np.all(np.abs(np.diag(boost)) < 1e-15)
    links = infer_grn(expr, names, backend="genie3", n_estimators=5, seed=2)
    assert links.backend == "genie3"
    assert links.importance.size > 0
    boost_links = infer_grn(expr, names, backend="grnboost2", n_estimators=15, seed=2)
    assert boost_links.backend == "grnboost2"


def test_genie3_spearman_vs_arboreto():
    from arboreto.core import RF_KWARGS, clean, fit_model, to_feature_importances

    rng = np.random.default_rng(11)
    expr = rng.normal(size=(48, 10))
    expr[:, 1] = 0.7 * expr[:, 0] + 0.3 * rng.normal(size=48)
    forbid = _forbid_all(10)
    fast = genie3_importance(expr, n_estimators=80, max_features="sqrt", seed=666, forbid=forbid)
    # Compare one target against arboreto/sklearn RF
    target = 1
    tf_matrix = expr
    tf_names = [f"g{i}" for i in range(10)]
    X, names = clean(tf_matrix, tf_names, "g1")
    model = fit_model("RF", {**RF_KWARGS, "n_estimators": 80}, X, expr[:, target], seed=666)
    off = to_feature_importances("RF", RF_KWARGS, model)
    # Map official importances onto full 10-predictor vector (self=0)
    official = np.zeros(10)
    for name, val in zip(names, off):
        official[int(name[1:])] = val
    rho, _ = spearmanr(fast[target], official)
    assert rho > 0.5, rho
    # Top predictor of gene1 should include gene0 for both
    assert 0 in np.argsort(-fast[target])[:3]
    assert 0 in np.argsort(-official)[:3]


def test_grnboost2_spearman_vs_arboreto():
    from arboreto.core import SGBM_KWARGS, EarlyStopMonitor, clean, fit_model, to_feature_importances

    rng = np.random.default_rng(12)
    expr = rng.normal(size=(48, 10))
    expr[:, 1] = 0.7 * expr[:, 0] + 0.2 * expr[:, 2] + 0.1 * rng.normal(size=48)
    forbid = _forbid_all(10)
    fast, used = grnboost2_importance(
        expr,
        n_estimators=200,
        learning_rate=0.01,
        max_features=0.5,
        subsample=0.9,
        max_depth=3,
        early_stop_window_length=25,
        seed=666,
        forbid=forbid,
    )
    assert np.all(used >= 1)
    target = 1
    tf_names = [f"g{i}" for i in range(10)]
    X, names = clean(expr, tf_names, "g1")
    kwargs = {**SGBM_KWARGS, "n_estimators": 200, "max_features": 0.5}
    model = fit_model("GBM", kwargs, X, expr[:, target], early_stop_window_length=25, seed=666)
    off = to_feature_importances("GBM", kwargs, model)
    official = np.zeros(10)
    for name, val in zip(names, off):
        official[int(name[1:])] = val
    rho, _ = spearmanr(fast[target], official)
    assert rho > 0.4, (rho, used[target], len(model.estimators_))
    top_fast = set(np.argsort(-fast[target])[:3].tolist())
    top_off = set(np.argsort(-official)[:3].tolist())
    assert len(top_fast & top_off) >= 1
