import numpy as np
import pytest

from cistargetfast import CisTargetPlan, cistarget_auc_nes


def separate(rankings, sets, weights, **settings):
    results = [cistarget_auc_nes(rankings[:, genes], values, **settings)
               for genes, values in zip(sets, weights)]
    return np.column_stack([r.auc for r in results]), np.column_stack([r.nes for r in results])


@pytest.mark.parametrize("block_size", [1, 7, 256])
@pytest.mark.parametrize("dtype", [np.int16, np.float64])
def test_weighted_repeated_members_match_separate(block_size, dtype):
    rankings = np.random.default_rng(21).integers(0, 1000, size=(37, 17)).astype(dtype)
    sets = [[12, 1, 12, 7, 3], [3], [7, 1, 12, 1]]
    # Keep duplicate terms and support the same positive-sum signed weights
    # accepted by the original single-signature entry point.
    weights = [[0.2, 2.0, 0.8, 1.7, 0.3], [1.0], [0.5, -0.1, 2.3, 1.1]]
    settings = dict(total_genes=1000, auc_threshold=0.4, rank_threshold=500)
    expected_auc, expected_nes = separate(rankings, sets, weights, **settings)
    original = rankings.copy()
    plan = CisTargetPlan(sets, weights, **settings)
    actual = plan.score(rankings, block_size=block_size)
    preselected = plan.score(rankings[:, plan.targets], block_size=block_size, preselected=True)
    for result in (actual, preselected):
        np.testing.assert_allclose(result.auc, expected_auc, atol=1e-14, rtol=1e-13)
        np.testing.assert_allclose(result.nes, expected_nes, atol=1e-13, rtol=1e-13)
        assert result.rank_cutoff == 399
    np.testing.assert_array_equal(rankings, original)
    assert len(plan.members) == sum(map(len, sets))
    assert len(plan.targets) == 4


def test_nes_uses_full_motif_axis_not_blocks():
    ranks = np.array([[0, 1, 2], [1, 2, 3], [20, 21, 22], [30, 31, 32]])
    sets = [[0, 1], [1, 2]]
    plan = CisTargetPlan(sets, total_genes=1000)
    actual = plan.score(ranks, block_size=2)
    expected_auc, expected_nes = separate(ranks, sets, [np.ones(2), np.ones(2)], total_genes=1000)
    np.testing.assert_allclose(actual.auc, expected_auc)
    np.testing.assert_allclose(actual.nes, expected_nes)
    assert not np.allclose(actual.nes[:2].mean(axis=0), 0)
    # A preselected matrix's width must not replace the original database size.
    assert actual.rank_cutoff == 49


def test_constant_and_nan_columns_keep_single_signature_behavior():
    ranks = np.array([[100., 2., np.nan], [100., 3., 4.], [100., 5., 7.]])
    sets = [[0], [1], [2]]
    settings = dict(total_genes=1000)
    actual = CisTargetPlan(sets, **settings).score(ranks, block_size=1)
    expected_auc, expected_nes = separate(ranks, sets, [np.ones(1)] * 3, **settings)
    np.testing.assert_allclose(actual.auc, expected_auc, equal_nan=True)
    np.testing.assert_allclose(actual.nes, expected_nes, equal_nan=True)
    np.testing.assert_array_equal(actual.nes[:, 0], 0)


@pytest.mark.parametrize("near_constant", [False, True])
@pytest.mark.parametrize("block_size", [1, 7, 256])
def test_nonzero_constant_and_near_constant_nes_match_contiguous_reference(near_constant, block_size):
    ranks = np.full((32, 2), 44., dtype=np.float64)
    if near_constant:
        ranks[0, 0] = np.nextafter(44., 0.)
        ranks[-1, 1] = np.nextafter(44., np.inf)
    sets = [[0], [1]]
    expected_auc, expected_nes = separate(ranks, sets, [np.ones(1)] * 2, total_genes=1000)
    actual = CisTargetPlan(sets, total_genes=1000).score(ranks, block_size=block_size)
    np.testing.assert_array_equal(actual.auc, expected_auc)
    np.testing.assert_array_equal(actual.nes, expected_nes)
    if not near_constant:
        np.testing.assert_array_equal(actual.nes, 0.)


def test_unsigned_index_overflow_is_rejected_before_conversion():
    invalid = np.array([np.iinfo(np.uint64).max], dtype=np.uint64)
    with pytest.raises(ValueError, match="native index range"):
        CisTargetPlan([invalid], total_genes=1000)


def test_preparation_owns_member_and_weight_arrays():
    genes = np.array([2, 0, 2])
    weights = np.array([0.5, 2., 0.3])
    plan = CisTargetPlan([genes], [weights], total_genes=1000)
    ranks = np.array([[3, 12, 8], [1, 0, 19]])
    expected = plan.score(ranks)
    genes[:] = 1
    weights[:] = 99
    np.testing.assert_array_equal(plan.score(ranks).auc, expected.auc)


def test_memmap_preselected_does_not_mutate_source(tmp_path):
    path = tmp_path / "ranks.npy"
    raw = np.arange(90, dtype=np.int16).reshape(30, 3)
    np.save(path, raw)
    mapping = np.load(path, mmap_mode="r")
    plan = CisTargetPlan([[0, 2], [1, 2]], total_genes=1000)
    actual = plan.score(mapping, block_size=7, preselected=True)
    expected = plan.score(raw, block_size=30)
    np.testing.assert_array_equal(actual.auc, expected.auc)
    np.testing.assert_array_equal(actual.nes, expected.nes)
    np.testing.assert_array_equal(mapping, raw)


@pytest.mark.parametrize("sets, weights", [([], None), ([[]], None), ([[1.5]], None),
                                            ([[-1]], None), ([[0]], []), ([[0]], [[0.]]),
                                            ([[0, 1]], [[1.]])])
def test_invalid_preparation(sets, weights):
    with pytest.raises(ValueError):
        CisTargetPlan(sets, weights, total_genes=1000)


def test_invalid_scoring():
    plan = CisTargetPlan([[0, 3]], total_genes=1000)
    for ranks, kwargs in [(np.ones(4), {}), (np.ones((2, 3)), {}),
                          (np.ones((2, 4)), {"block_size": 0}),
                          (np.ones((2, 4)), {"block_size": 1.5}),
                          (np.ones((2, 4)), {"preselected": True})]:
        with pytest.raises(ValueError):
            plan.score(ranks, **kwargs)
