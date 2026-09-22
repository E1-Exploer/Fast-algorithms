import numpy as np
import pytest

from aucellfast import AUCellPlan
from aucellfast.auc import _HAS_NUMBA


@pytest.mark.parametrize("backend", ["numpy", pytest.param("numba", marks=pytest.mark.skipif(not _HAS_NUMBA, reason="Numba unavailable"))])
def test_ragged_duplicates_empty_and_overlap(backend):
    rng = np.random.default_rng(9)
    ranks = np.vstack([rng.permutation(80) for _ in range(23)])
    sets = [np.array([], dtype=int), np.array([3, 3, 5]), np.arange(70), np.array([1])]
    weights = [np.array([]), np.array([.2, .8, 2]), np.linspace(.1, 1, 70), np.array([0.])]
    plan = AUCellPlan(sets, 80, weights, auc_threshold=.3,
                      n_signature_genes=[0, 10, 70, 1], min_overlap=.8)
    assert plan.indices.size == sum(x.size for x in sets)
    assert plan.indices.ndim == plan.weights.ndim == 1
    expected = np.zeros((23, 4))
    for j, indices in enumerate(sets):
        if weights[j].sum() > 0:
            expected[:, j] = (np.maximum(plan.cutoff - ranks[:, indices], 0) * weights[j]).sum(1) / ((plan.cutoff + 1) * weights[j].sum())
    expected[:, 1] = 0
    actual = plan.score(ranks, backend=backend, cell_chunk=5, n_jobs=1)
    np.testing.assert_allclose(actual, expected, atol=1e-15, rtol=0)
    split = np.concatenate([plan.score(ranks[:7], backend=backend), plan.score(ranks[7:], backend=backend)])
    np.testing.assert_array_equal(actual, split)


def test_plan_owns_members_and_weights():
    members = np.array([0, 2, 4])
    weights = np.ones(3)
    plan = AUCellPlan([members], 40, [weights])
    members[:] = 7
    weights[:] = 2
    np.testing.assert_array_equal(plan.indices, [0, 2, 4])
    np.testing.assert_array_equal(plan.weights, [1, 1, 1])
