"""Shared sorting must preserve each method's distinct tie semantics."""
import numpy as np
import pytest
from scipy import sparse
from scipy.stats import rankdata

from aucellfast import rank_expression
from cellworkflow.ranking import (
    run_rank_bundle, run_rank_separate, shared_expression_ranks,
)
from gsvafast import ssgsea, ssgsea_from_ranks
from viperfast import AreaPlan, Regulon


def _problem():
    rng = np.random.default_rng(21)
    expression = rng.integers(0, 6, (47, 19)).astype(float)
    expression[:, 0] = 0  # complete tie, including both extrema
    expression[:20, 1] = 0
    expression[20:, 1] = 1
    expression[:, 2] = np.arange(47)  # unique global extrema
    sets = [np.array([0, 5, 6]), np.arange(20), np.array([4, 7, 29, 46])]
    genes = tuple(map(str, range(47)))
    regs = {
        "mixed": Regulon([genes[i] for i in sets[1]],
                          np.linspace(-1, 1, 20), np.linspace(.1, 1, 20)),
        "unsigned": Regulon([genes[i] for i in sets[2]], [0] * 4, [.1, .3, 1, .8]),
    }
    return expression, sets, AreaPlan(genes, regs, minsize=1)


@pytest.mark.parametrize("seed", [None, 0, 21, 789])
def test_three_rank_conventions_exact(seed):
    expression, _, _ = _problem()
    original = expression.copy()
    work = {}
    shared = shared_expression_ranks(expression, seed=seed, work=work)
    np.testing.assert_array_equal(shared.average, rankdata(expression, axis=0))
    np.testing.assert_array_equal(
        shared.descending_positions.T,
        rank_expression(expression.T, seed=None, n_jobs=1))
    np.testing.assert_array_equal(
        shared.aucell.T, rank_expression(expression.T, seed=seed, n_jobs=1))
    np.testing.assert_array_equal(expression, original)
    assert work == {"sort_calls": 1, "expression_vectors_sorted": expression.shape[1]}


@pytest.mark.parametrize("method", ["matrix", "loop", "auto"])
@pytest.mark.parametrize("chunk", [1, 7, 100])
@pytest.mark.parametrize("as_sparse", [False, True])
def test_fused_matches_existing_independent_fast_methods(method, chunk, as_sparse):
    expression, sets, area = _problem()
    if as_sparse:
        expression = sparse.csc_matrix(expression)
    options = dict(aucell_seed=21, auc_threshold=.4, area_method=method,
                   sample_chunk=chunk, aucell_backend="numpy", n_jobs=1,
                   aucell_weights=[np.array([.2, .7, 1]), np.ones(20), np.ones(4)])
    expected = run_rank_separate(expression, sets, area, **options)
    actual = run_rank_bundle(expression, sets, area, **options)
    for name in ("auc", "ssgsea", "viper_es", "viper_nes"):
        np.testing.assert_allclose(actual[name], expected[name], atol=2e-13, rtol=0)
    assert actual["area_method"] == expected["area_method"]
    assert actual["work"]["expression_vectors_sorted"] == expression.shape[1]
    assert actual["work"]["sort_calls"] == (expression.shape[1] + chunk - 1) // chunk


@pytest.mark.parametrize("method", ["matrix", "loop"])
def test_viper_precomputed_rank_entrypoint(method):
    expression, _, area = _problem()
    ranks = rankdata(expression, axis=0)
    actual = area.score_from_ranks(ranks, method=method, block_size=3)
    expected = area.score(expression, method=method, block_size=5)
    np.testing.assert_allclose(actual.es, expected.es, atol=2e-14, rtol=0)
    np.testing.assert_allclose(actual.nes, expected.nes, atol=2e-14, rtol=0)


@pytest.mark.parametrize("normalize", [False, True])
def test_ssgsea_precomputed_rank_entrypoint(normalize):
    expression, sets, _ = _problem()
    ranks = shared_expression_ranks(expression)
    actual = ssgsea_from_ranks(ranks.average, ranks.descending_positions, sets,
                               alpha=1.7, normalize=normalize)
    expected = ssgsea(expression, sets, alpha=1.7, normalize=normalize)
    np.testing.assert_allclose(actual, expected, atol=2e-13, rtol=0)


def test_bundle_preserves_overlap_and_normalization_options():
    expression, sets, area = _problem()
    options = dict(aucell_seed=None, auc_threshold=.4, min_overlap=.8,
                   n_signature_genes=np.array([5, 20, 10]), normalize=False,
                   aucell_backend="numpy", sample_chunk=6)
    expected = run_rank_separate(expression, sets, area, **options)
    actual = run_rank_bundle(expression, sets, area, **options)
    for name in ("auc", "ssgsea", "viper_es", "viper_nes"):
        np.testing.assert_allclose(actual[name], expected[name], atol=2e-13, rtol=0)
    assert np.all(actual["auc"][:, [0, 2]] == 0)


def test_rank_consumers_do_not_sort_again(monkeypatch):
    expression, sets, area = _problem()
    shared = shared_expression_ranks(expression)

    def forbidden(*args, **kwargs):
        raise AssertionError("precomputed ranks must not trigger another sort")

    monkeypatch.setattr(np, "argsort", forbidden)
    import viperfast.area as area_impl
    monkeypatch.setattr(area_impl, "rankdata", forbidden)
    area.score_from_ranks(shared.average)
    ssgsea_from_ranks(shared.average, shared.descending_positions, sets)


def test_only_one_expression_sort_per_block(monkeypatch):
    expression, sets, area = _problem()
    original = np.argsort
    sorted_vectors = []

    def count_sort(a, *args, **kwargs):
        sorted_vectors.append(a.shape[1])
        return original(a, *args, **kwargs)

    monkeypatch.setattr(np, "argsort", count_sort)
    run_rank_bundle(expression, sets, area, sample_chunk=7,
                    auc_threshold=.4, aucell_backend="numpy")
    assert sorted_vectors == [7, 7, 5]


def test_numpy_tie_grouping_needs_no_hidden_sparse_index_sort(monkeypatch):
    from cellworkflow.ranking import _derive_from_order_numpy
    from scipy.sparse import csr_matrix

    expression, _, _ = _problem()
    order = np.argsort(-expression, axis=0, kind="stable")
    permutation = np.random.RandomState(21).permutation(expression.shape[0])

    sort_indices = csr_matrix.sort_indices

    def check_sorted(matrix):
        assert matrix.has_sorted_indices, "tie groups must already be ordered by priority"
        return sort_indices(matrix)

    # SciPy's constructor checks canonical order before considering an
    # actual CSR index sort. Already increasing priorities skip that sort.
    monkeypatch.setattr(csr_matrix, "sort_indices", check_sorted)
    average, positions, auc = _derive_from_order_numpy(expression, order, permutation)
    np.testing.assert_array_equal(average, rankdata(expression, axis=0))
    np.testing.assert_array_equal(auc.T, rank_expression(expression.T, seed=21, n_jobs=1))


def test_reject_nonfinite_expression():
    with pytest.raises(ValueError, match="finite"):
        shared_expression_ranks(np.array([[0., np.nan], [1., 2.]]))
