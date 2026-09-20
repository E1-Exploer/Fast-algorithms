from unittest.mock import patch

import numpy as np
import pytest

import cellworkflow.moments as module
from gsvafast import prepare_gene_scaling, scale_genes


@pytest.mark.parametrize("shape", [(64, 33), (64, 513)])
@pytest.mark.parametrize("order", ["C", "F"])
def test_shared_statistics_match_separate_calls(shape, order):
    rng = np.random.default_rng(21)
    x = np.array(np.log1p(rng.poisson(2, size=shape)), order=order)
    x[0] = 0
    x[1] = .1
    sets = [np.arange(0, 12), np.arange(8, 28), np.arange(29, 60)]
    expected = module.run_moment_separate(x, sets, nbin=4, ctrl=4)
    original = x.copy()
    with patch.object(module, "prepare_gene_scaling", wraps=prepare_gene_scaling) as scaling:
        with patch.object(module, "vam_distance", wraps=module.vam_distance) as vam:
            with patch.object(module, "add_module_score", wraps=module.add_module_score) as ams:
                actual = module.run_moment_bundle(x, sets, nbin=4, ctrl=4)
    assert scaling.call_count == 1
    assert vam.call_args.kwargs["gene_means"] is ams.call_args.kwargs["gene_means"]
    assert vam.call_args.kwargs["gene_variances"][1] == 0
    for key in expected:
        np.testing.assert_allclose(actual[key], expected[key], rtol=2e-12, atol=2e-12)
    np.testing.assert_array_equal(x, original)


def test_scaling_preserves_original_formula():
    rng = np.random.default_rng(0)
    x = rng.normal(size=(13, 21))
    x[0] = .1
    centered = x - x.mean(axis=1, keepdims=True)
    std = np.sqrt((centered * centered).sum(axis=1, keepdims=True) / 20)
    expected = centered / np.where(std == 0, 1, std)
    np.testing.assert_array_equal(scale_genes(x), expected)
