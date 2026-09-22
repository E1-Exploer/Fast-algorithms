"""No per-knockout G² network when only regulation scores are requested."""
import numpy as np
import pytest
import importlib

import sctenifoldknkfast.pipeline as pipeline

manifold_module = importlib.import_module("sctenifoldknkfast.manifold_knk")


def _compare_scores(left, right):
    np.testing.assert_array_equal(left.regulation.gene, right.regulation.gene)
    for key in ("distance", "z", "fc", "p_value", "p_adj"):
        np.testing.assert_allclose(getattr(left.regulation, key),
                                   getattr(right.regulation, key), rtol=1e-10, atol=2e-11)


def test_structured_scores_only_never_constructs_a_knockout_matrix(monkeypatch):
    # ARPACK's unspecified random start differs between repeated calls. Hold
    # it fixed in both arms to isolate the row-KO representation change.
    for name in ("eigs", "eigsh"):
        original = getattr(manifold_module, name)

        def fixed_start(operator, *args, _original=original, **kwargs):
            kwargs["v0"] = np.random.default_rng(21).standard_normal(operator.shape[0])
            return _original(operator, *args, **kwargs)

        monkeypatch.setattr(manifold_module, name, fixed_start)
    rng = np.random.default_rng(21)
    raw = rng.normal(size=(72, 72)) * .1
    before = raw.copy()
    options = dict(ma_n_dim=2, manifold_backend="structured", n_jobs=1)
    full = pipeline.knockout_tensor_network(raw, ["g1", "g4", "g8"], **options)

    def forbidden(*args, **kwargs):
        raise AssertionError("a row index is enough for the structured knockout")

    monkeypatch.setattr(pipeline, "apply_knockout", forbidden)
    scores = pipeline.knockout_tensor_network(
        raw, ["g1", "g4", "g8"], scores_only=True, **options)
    for result, expected in zip(scores, full):
        assert result.wild_type is result.knockout is result.manifold is result.networks is None
        _compare_scores(result, expected)
    np.testing.assert_array_equal(raw, before)


@pytest.mark.parametrize("batch", [False, True])
def test_public_count_entrypoints_preserve_scores_and_dense_fallback(batch):
    rng = np.random.default_rng(4)
    counts = rng.poisson(2, (18, 32)).astype(float) + .1
    options = dict(nc_n_net=2, nc_n_cells=24, nc_n_comp=2, nc_q=.7,
                   td_k=2, td_max_iter=12, seed=21, ma_n_dim=2,
                   manifold_backend="dense", pcnet_backend="secular", n_jobs=1,
                   keep_networks=True)
    if batch:
        fn, ko = pipeline.sc_tenifold_knk_many, ["g1", "g4"]
    else:
        fn, ko = pipeline.sc_tenifold_knk, "g1"
    full = fn(counts, ko, **options)
    scores = fn(counts, ko, scores_only=True, **options)
    if not batch:
        full, scores = [full], [scores]
    for result, expected in zip(scores, full):
        assert result.wild_type is result.knockout is result.manifold is result.networks is None
        assert expected.wild_type is not None and expected.networks is not None
        _compare_scores(result, expected)
