import unittest

import numpy as np
from scipy.stats import rankdata

import pytest
from visionfast import GearyGraph, geary_reference, weights_from_distances


@pytest.mark.parametrize("n", [3, 10])
def test_decimal_constant_raw_scores(n):
    indices = ((np.arange(n) + 1) % n)[:, None]
    graph = GearyGraph.from_neighbors(indices, np.ones((n, 1)))
    assert np.isnan(graph.geary_c(np.full((n, 1), .1))[0])
    assert np.isnan(graph.consistency(np.full((n, 1), .1))[0])


class GearyTests(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(21)
        self.indices = rng.integers(0, 37, size=(37, 8))
        self.weights = rng.uniform(0, 2, size=(37, 8))
        self.scores = rng.integers(0, 9, size=(37, 17)).astype(float)
        self.graph = GearyGraph.from_neighbors(self.indices, self.weights)

    def test_direct_edge_sum_with_ties_asymmetry_duplicates_and_self_edges(self):
        for rank in [False, True]:
            expected = geary_reference(self.scores, self.indices, self.weights, rank_scores=rank)
            for block in [1, 3, 17, 100]:
                np.testing.assert_allclose(
                    self.graph.geary_c(self.scores, rank_scores=rank, block_size=block),
                    expected, rtol=2e-14, atol=2e-14,
                )

    def test_upstream_rank_then_one_minus_c_contract(self):
        ranked = rankdata(self.scores, axis=0, method="average")
        expected = 1 - geary_reference(ranked, self.indices, self.weights)
        np.testing.assert_allclose(self.graph.consistency(self.scores), expected, atol=1e-14)
        np.testing.assert_allclose(
            self.graph.consistency(np.exp(self.scores)), expected, atol=1e-14
        )

    def test_hand_computable_directed_graph(self):
        indices = np.array([[1], [2], [1]])
        weights = np.array([[1.0], [2.0], [4.0]])
        scores = np.array([[0.0], [1.0], [3.0]])
        # Numerator = 1 + 2*4 + 4*4 = 25; variance sum = 14/3.
        expected = 25 * 2 / (2 * 7 * (14 / 3))
        np.testing.assert_allclose(GearyGraph.from_neighbors(indices, weights).geary_c(scores), [expected])

    def test_constant_signatures_and_large_offset(self):
        self.assertTrue(np.isnan(self.graph.consistency(np.ones((37, 2)))).all())
        np.testing.assert_allclose(
            self.graph.geary_c(self.scores + 1e12),
            self.graph.geary_c(self.scores), rtol=2e-8, atol=2e-8,
        )

    def test_empty_signature_library(self):
        self.assertEqual(self.graph.consistency(np.empty((37, 0))).shape, (0,))

    def test_weights_match_upstream_transform(self):
        distances = np.array([[0, 0, 0], [1, 2, 4]], dtype=float)
        weights = weights_from_distances(distances)
        expected = np.exp(-np.square(distances[1]) / 16)
        expected /= expected.sum()
        np.testing.assert_allclose(weights[0], np.ones(3) / 3)
        np.testing.assert_allclose(weights[1], expected)

    def test_reject_invalid_inputs(self):
        with self.assertRaises(ValueError):
            GearyGraph.from_neighbors(self.indices + 37, self.weights)
        with self.assertRaises(ValueError):
            GearyGraph.from_neighbors(self.indices, -self.weights)
        with self.assertRaises(ValueError):
            self.graph.consistency(np.full((37, 3), np.nan))
        with self.assertRaises(ValueError):
            self.graph.consistency(self.scores, block_size=0)


if __name__ == "__main__":
    unittest.main()
