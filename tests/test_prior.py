import numpy as np

from sctenifoldfast import (
    apply_prior_soft_constraint,
    pcnet,
    prior_mask_from_edges,
)


def _toy_counts(genes=24, cells=18, seed=5):
    rng = np.random.default_rng(seed)
    return rng.poisson(2.0, size=(genes, cells)).astype(np.float64) + 0.3


def test_prior_restore_keeps_subthreshold_edges():
    rng = np.random.default_rng(0)
    network = rng.normal(size=(12, 12))
    np.fill_diagonal(network, 0.0)
    network = network / np.max(np.abs(network))
    mask = np.zeros_like(network)
    mask[0, 3] = 1.0
    mask[4, 1] = 1.0
    q = 0.9
    threshold = np.quantile(np.abs(network), q)
    restored = apply_prior_soft_constraint(network, mask, q)
    # Non-prior weak edges disappear.
    weak = (np.abs(network) < threshold) & (mask == 0)
    assert np.all(restored[weak] == 0.0)
    # Prior edges keep the pre-filter PCR weight.
    np.testing.assert_allclose(restored[0, 3], network[0, 3])
    np.testing.assert_allclose(restored[4, 1], network[4, 1])
    np.testing.assert_allclose(np.diag(restored), 0.0)


def test_prior_has_no_effect_when_q_is_zero():
    network = np.arange(16, dtype=np.float64).reshape(4, 4)
    mask = np.ones((4, 4))
    out = apply_prior_soft_constraint(network, mask, 0.0)
    np.testing.assert_allclose(np.diag(out), 0.0)
    np.testing.assert_allclose(out[np.triu_indices(4, 1)], network[np.triu_indices(4, 1)])


def test_pcnet_prior_changes_only_prior_edges():
    genes = np.array([f"g{i}" for i in range(20)])
    counts = _toy_counts(genes=20)
    edges = np.array([["g0", "g7"], ["g3", "g11"], ["missing", "g1"]])
    none, _ = pcnet(counts, n_comp=3, q=0.85, backend="secular", gene_names=genes)
    with_prior, _ = pcnet(
        counts,
        n_comp=3,
        q=0.85,
        backend="secular",
        gene_names=genes,
        prior_network=edges,
    )
    mask = prior_mask_from_edges(edges, genes, 20)
    # Missing gene is ignored.
    assert mask[0, 7] == 1.0 and mask.sum() == 2.0
    changed = np.abs(with_prior - none) > 1e-15
    assert changed[0, 7] or none[0, 7] == with_prior[0, 7]
    # No new non-prior nonzeros beyond the unprioritized filter.
    extra = (with_prior != 0) & (none == 0)
    assert np.all(mask[extra] > 0)
