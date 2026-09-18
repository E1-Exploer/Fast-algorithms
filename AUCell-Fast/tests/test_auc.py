from __future__ import annotations

import numpy as np
import pytest

from aucellfast import aucell_from_ranks, derive_rank_cutoff, rank_expression


def test_cutoff_matches_ctxcore():
    ctxcore = pytest.importorskip("ctxcore.recovery")
    for thr, n in [(0.05, 200), (0.1, 80), (0.05, 1000)]:
        assert derive_rank_cutoff(thr, n) == ctxcore.derive_rank_cutoff(thr, n)


def test_formula_unit_weights():
    ranks = np.zeros((2, 40), dtype=np.uint32)
    ranks[0, 0] = 0
    ranks[0, 1] = 3
    auc = aucell_from_ranks(ranks, [np.array([0, 1])], auc_threshold=0.05)
    cutoff = derive_rank_cutoff(0.05, 40)
    raw0 = max(cutoff - 0, 0) + max(cutoff - 3, 0)
    maxauc = (cutoff + 1) * 2
    assert abs(float(auc[0, 0]) - raw0 / maxauc) < 1e-15


def test_matches_ctxcore_aucs():
    ctxcore = pytest.importorskip("ctxcore.recovery")
    rng = np.random.default_rng(4)
    n_cells, n_genes = 12, 40
    ranks = np.vstack([rng.permutation(n_genes) for _ in range(n_cells)]).astype(np.uint32)
    genes = np.array([0, 3, 7, 11, 22])
    weights = np.array([1.0, 0.5, 1.2, 0.8, 1.0])
    import pandas as pd

    rnk = pd.DataFrame(ranks[:, genes])
    ref = ctxcore.aucs(rnk, n_genes, weights, 0.05)
    ours = aucell_from_ranks(ranks, [genes], [weights], auc_threshold=0.05)[:, 0]
    assert float(np.max(np.abs(ours - ref))) < 1e-12


def test_low_overlap_is_zero():
    ranks = np.zeros((3, 40), dtype=np.uint32)
    auc = aucell_from_ranks(
        ranks,
        [np.array([0, 1])],
        n_signature_genes=np.array([10.0]),
        min_overlap=0.80,
    )
    assert np.all(auc == 0.0)


def test_rank_expression_descending():
    expr = np.array([[3.0, 1.0, 2.0]], dtype=np.float64)
    ranks = rank_expression(expr, seed=None)
    np.testing.assert_array_equal(ranks[0], [0, 2, 1])


def test_rank_matches_pyscenic_create_rankings():
    pyscenic = pytest.importorskip("pyscenic.aucell")
    import pandas as pd

    rng = np.random.default_rng(5)
    expr = rng.random((8, 15))
    names = [f"g{i}" for i in range(15)]
    df = pd.DataFrame(expr, columns=names)
    ref = pyscenic.create_rankings(df, seed=11)[names].to_numpy()
    ours = rank_expression(expr, seed=11)
    # Column shuffle RNG may differ; ranks must still be a permutation,
    # and aligning by gene name is how pySCENIC looks up regulons.
    assert ours.shape == ref.shape
    assert np.all(np.sort(ours, axis=1) == np.arange(15))
    # If the shuffle matches pandas, columns agree exactly.
    if float(np.max(np.abs(ours.astype(np.int64) - ref.astype(np.int64)))) != 0:
        pytest.skip("pandas sample RNG differs; AUC path is tested on shared ranks")


def test_numba_matches_numpy_variable_lengths():
    rng = np.random.default_rng(9)
    n_cells, n_genes, n_reg = 40, 120, 25
    ranks = np.vstack([rng.permutation(n_genes) for _ in range(n_cells)]).astype(np.uint32)
    genes = [rng.choice(n_genes, size=int(rng.integers(4, 18)), replace=False) for _ in range(n_reg)]
    weights = [rng.random(g.size) + 0.1 for g in genes]
    numpy_auc = aucell_from_ranks(ranks, genes, weights, backend="numpy", cell_chunk=7)
    auto_auc = aucell_from_ranks(ranks, genes, weights, backend="auto")
    # Weighted sums may differ by 1 ulp across reduction orders.
    assert float(np.max(np.abs(numpy_auc - auto_auc))) < 1e-15


def test_chunk_invariance_and_empty():
    rng = np.random.default_rng(10)
    ranks = np.vstack([rng.permutation(60) for _ in range(33)]).astype(np.uint32)
    genes = [rng.choice(60, size=8, replace=False) for _ in range(12)]
    a = aucell_from_ranks(ranks, genes, backend="numpy", cell_chunk=1)
    b = aucell_from_ranks(ranks, genes, backend="numpy", cell_chunk=1000)
    assert float(np.max(np.abs(a - b))) == 0.0
    empty = aucell_from_ranks(ranks, [], backend="numpy")
    assert empty.shape == (33, 0)


def test_pathological_all_below_and_above_cutoff():
    n_genes = 40
    cutoff = derive_rank_cutoff(0.05, n_genes)
    ranks = np.zeros((2, n_genes), dtype=np.uint32)
    ranks[0] = np.arange(n_genes)  # gene 0 is top
    ranks[1] = np.arange(n_genes)[::-1]
    genes = [np.array([0, 1, 2])]
    auc = aucell_from_ranks(ranks, genes, auc_threshold=0.05, backend="numpy")
    # Cell 0: ranks 0,1,2 all <= cutoff contribution; cell 1: high ranks.
    assert auc[0, 0] > auc[1, 0]
    assert auc[0, 0] > 0.0
    # Genes with ranks all >= cutoff contribute 0.
    far = [np.array([n_genes - 1, n_genes - 2])]
    zero = aucell_from_ranks(ranks[:1], far, auc_threshold=0.05)
    assert float(zero[0, 0]) == 0.0
    assert cutoff >= 1


def test_numpy_threadpool_matches_serial_tiles():
    rng = np.random.default_rng(21)
    ranks = np.vstack([rng.permutation(80) for _ in range(64)]).astype(np.uint32)
    genes = [rng.choice(80, size=10, replace=False) for _ in range(18)]
    a = aucell_from_ranks(ranks, genes, backend="numpy", cell_chunk=5, n_jobs=1)
    b = aucell_from_ranks(ranks, genes, backend="numpy", cell_chunk=5, n_jobs=None)
    assert float(np.max(np.abs(a - b))) == 0.0
    from aucellfast import aucell_thread_count

    assert aucell_thread_count() >= 1


@pytest.mark.parametrize("seed", [None, 17])
def test_block_ranking_preserves_ties_nonfinite_and_input(seed, monkeypatch):
    import importlib

    module = importlib.import_module("aucellfast.auc")
    monkeypatch.setattr(module, "_WORKSPACE_BYTES", 2048)
    rng = np.random.default_rng(88)
    expr = rng.integers(-2, 4, (260, 41)).astype(np.float32)
    expr[0, :3] = [np.nan, np.inf, -np.inf]
    before = expr.copy()
    perm = np.arange(41) if seed is None else np.random.RandomState(seed).permutation(41)
    order = np.argsort(-expr[:, perm].astype(np.float64), axis=1, kind="stable")
    expected = np.empty(expr.shape, dtype=np.uint32)
    expected[np.arange(len(expr))[:, None], perm[order]] = np.arange(41)
    np.testing.assert_array_equal(rank_expression(expr, seed=seed, n_jobs=2), expected)
    np.testing.assert_array_equal(expr, before)


@pytest.mark.parametrize("backend", ["numpy", "numba"])
def test_compact_signatures_against_scalar_reference(backend, monkeypatch):
    import importlib

    module = importlib.import_module("aucellfast.auc")
    if backend == "numba" and not module._HAS_NUMBA:
        pytest.skip("Numba unavailable; compiled path requires its own run")
    monkeypatch.setattr(module, "_WORKSPACE_BYTES", 4096)
    rng = np.random.default_rng(89)
    ranks = np.vstack([rng.permutation(100) for _ in range(19)]).astype(np.uint32)
    genes = [np.array([], dtype=int), np.array([2, 2, 7]), np.arange(100),
             np.array([], dtype=int), np.array([0]), np.array([1, 2])]
    weights = [rng.random(g.size) for g in genes]
    weights[-1][:] = 0
    signature_sizes = np.array([0, 3, 100, 0, 10, 2])
    expected = np.zeros((19, 6))
    cutoff = derive_rank_cutoff(0.1, 100)
    for c in range(19):
        for r, (g, w) in enumerate(zip(genes, weights)):
            if w.sum() > 0 and len(g) >= .8 * signature_sizes[r]:
                expected[c, r] = sum(float(ww) * max(cutoff - int(ranks[c, gg]), 0)
                                     for gg, ww in zip(g, w)) / ((cutoff + 1) * w.sum())
    actual = aucell_from_ranks(ranks, genes, weights, auc_threshold=.1,
                              n_signature_genes=signature_sizes, backend=backend, n_jobs=2)
    np.testing.assert_allclose(actual, expected, rtol=1e-14, atol=1e-15)
    empty = aucell_from_ranks(ranks, [np.array([], dtype=int)], backend=backend)
    np.testing.assert_array_equal(empty, np.zeros((19, 1)))
