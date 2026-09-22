"""Sparse edge restoration retains the dense incidence rules."""
import importlib

import numpy as np
import pytest

from sctenifoldfast import make_networks, pcnet, prior_mask_from_edges

pc = importlib.import_module("sctenifoldfast.pcnet")
networks_module = importlib.import_module("sctenifoldfast.networks")


@pytest.mark.parametrize("symmetric", [False, True])
@pytest.mark.parametrize("scale_scores", [False, True])
@pytest.mark.parametrize("q", [0, .35, .9, 1])
def test_indexed_edges_match_dense_duplicate_weights_and_zero_rules(symmetric, scale_scores, q):
    rng = np.random.default_rng(21)
    coefficients = rng.normal(size=(9, 9))
    coefficients[1, 3] = 0
    coefficients[3, 1] = -0.0
    names = np.array(["a", "b", "dup", "c", "d", "dup", "e", "f", "g"])
    edges = np.array([["a", "b"], ["a", "b"], ["b", "c"],
                      ["c", "b"], ["dup", "a"], ["d", "d"],
                      ["absent", "a"], ["a", "absent"]])
    dense = prior_mask_from_edges(edges, names, len(names))
    indexed = pc._index_prior(edges, names, len(names))
    assert isinstance(indexed, pc._IndexedPrior)
    assert len(indexed.weights) == 5
    options = dict(gene_names=names, symmetric=symmetric, scale_scores=scale_scores, q=q)
    expected = pc._assemble_network(coefficients.copy(), prior_mask=dense, **options)
    actual = pc._assemble_network(coefficients.copy(), prior_mask=indexed, **options)
    np.testing.assert_array_equal(actual, expected)
    np.testing.assert_array_equal(np.signbit(actual), np.signbit(expected))
    np.testing.assert_array_equal(np.diag(actual), 0)


def test_nonfinite_coefficients_keep_dense_zero_times_infinity_behavior():
    names = np.array(["a", "b", "c"])
    edges = np.array([["a", "b"], ["b", "a"]])
    coefficients = np.array([[0, np.inf, 1], [-np.inf, 0, np.nan], [1, 2, 0.]])
    options = dict(gene_names=names, symmetric=False, scale_scores=False, q=.9)
    with np.errstate(invalid="ignore"):
        expected = pc._assemble_network(coefficients.copy(),
            prior_mask=prior_mask_from_edges(edges, names, 3), **options)
        actual = pc._assemble_network(coefficients.copy(),
            prior_mask=pc._index_prior(edges, names, 3), **options)
    np.testing.assert_array_equal(actual, expected)


def test_dense_prior_contract_and_public_builder_are_unchanged():
    mask = np.array([[0, -2, 0], [.3, 0, 0], [0, 1, 0.]])
    names = np.array(["a", "b", "c"])
    assert pc._prepare_prior_edges(mask, 3) is mask
    assert pc._index_prior(mask, names, 3) is mask
    assert prior_mask_from_edges(mask, names, 3) is mask
    # Public builder still returns a dense mask and sums duplicate edges.
    edges = np.array([["a", "b"], ["a", "b"], ["missing", "b"]])
    expected = np.zeros((3, 3)); expected[0, 1] = 2
    np.testing.assert_array_equal(prior_mask_from_edges(edges, names, 3), expected)


def test_pcnet_does_not_build_dense_edge_incidence(monkeypatch):
    rng = np.random.default_rng(21)
    counts = rng.poisson(3, (18, 30)).astype(float)
    names = np.array([f"g{i}" for i in range(18)])
    edges = np.array([["g1", "g5"], ["g1", "g5"], ["g4", "g9"]])
    expected, _ = pcnet(counts, gene_names=names, q=.9, symmetric=True,
                         prior_network=prior_mask_from_edges(edges, names, 18), backend="secular")

    def forbidden(*args):
        raise AssertionError("edge-list pcnet must not build a dense incidence")

    monkeypatch.setattr(pc, "prior_mask_from_edges", forbidden)
    actual, _ = pcnet(counts, gene_names=names, q=.9, symmetric=True,
                       prior_network=edges, backend="secular")
    np.testing.assert_array_equal(actual, expected)


def test_resampled_networks_parse_edges_once_and_remap_duplicate_names(monkeypatch):
    rng = np.random.default_rng(21)
    counts = rng.poisson(3, (8, 12)).astype(float) + .1
    names = np.array(["a", "dup", "b", "c", "d", "dup", "e", "f"])
    counts[5, :6] = 0
    counts[1, 6:] = 0
    edges = np.array([["dup", "a"], ["dup", "a"], ["b", "dup"]])
    draws = [np.arange(6), np.arange(6, 12)]
    expected = []
    for draw in draws:
        subset = counts[:, draw]
        keep = subset.sum(axis=1) > 0
        mask = prior_mask_from_edges(edges, names[keep], int(keep.sum()))
        net, _ = pcnet(subset[keep], n_comp=2, q=.9, prior_network=mask,
                       gene_names=names[keep], backend="secular")
        embedded = np.zeros((8, 8))
        embedded[np.ix_(keep, keep)] = net
        expected.append(embedded)
    original = pc._prepare_prior_edges
    parsed = []

    def observe(prior, n_genes, **kwargs):
        if not isinstance(prior, pc._PriorEdges):
            parsed.append(1)
        return original(prior, n_genes, **kwargs)

    monkeypatch.setattr(pc, "_prepare_prior_edges", observe)
    monkeypatch.setattr(networks_module, "_prepare_prior_edges", observe)
    actual = make_networks(counts, names, n_net=2, n_cells=6, n_comp=2, q=.9,
                           prior_network=edges, cell_indices=draws, backend="secular", n_jobs=1)
    assert len(parsed) == 1
    for left, right in zip(actual, expected):
        np.testing.assert_array_equal(left, right)
