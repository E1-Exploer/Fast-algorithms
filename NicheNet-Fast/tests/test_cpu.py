"""Small CPU regressions independent of the optimized reduction formulas."""
from pathlib import Path
import sys

import numpy as np
import pytest
from scipy import sparse
from scipy.stats import rankdata

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "inst" / "python"))
from nichenetfast import activity
from nichenetfast.ppr import ppr_batch


def reference(x, y, ties=True):
    n, ligands = x.shape
    positives = y.sum()
    result = {key: np.empty(ligands) for key in ("auroc", "aupr", "pearson")}
    for j in range(ligands):
        ranks = rankdata(x[:, j], method="average")
        with np.errstate(divide="ignore", invalid="ignore"):
            result["auroc"][j] = (ranks[y.astype(bool)].sum() - positives * (positives + 1) / 2) / (positives * (n - positives))
            result["pearson"][j] = np.corrcoef(x[:, j], y)[0, 1]
        order = np.argsort(-x[:, j], kind="stable")
        scores = x[order, j]
        ends = np.flatnonzero(np.r_[scores[:-1] != scores[1:], True]) if ties else np.arange(n)
        tp = np.cumsum(y[order])[ends]
        with np.errstate(divide="ignore", invalid="ignore"):
            recall = np.r_[0.0, tp / positives]
        precision = np.r_[1.0, tp / (ends + 1)]
        result["aupr"][j] = np.sum((recall[1:] - recall[:-1]) * (precision[1:] + precision[:-1]) / 2)
    return result


@pytest.mark.parametrize("ties", [True, False])
@pytest.mark.parametrize("ligands", [1, 7, 70])
def test_scores_match_reference(ties, ligands):
    rng = np.random.default_rng(123)
    x = np.round(rng.normal(size=(103, ligands)), 1)
    x[rng.random(x.shape) < .65] = 0
    x[:, 0] = 1.0
    ys = (rng.random((5, 103)) < .12).astype(float)
    ys[0] = 0
    ys[1] = 1
    batched = activity.score_cells(x, ys, aupr_ties=ties)
    for i, y in enumerate(ys):
        expected = reference(x, y, ties)
        for key in expected:
            np.testing.assert_allclose(batched[key][i], expected[key], rtol=1e-12, atol=2e-14, equal_nan=True)
        if 0 < y.sum() < len(y):
            single = activity.score_ligand_matrix(x, y, aupr_ties=ties)
            for key in expected:
                np.testing.assert_allclose(single[key], expected[key], rtol=1e-12, atol=2e-14, equal_nan=True)
            np.testing.assert_allclose(single["aupr_corrected"], single["aupr"] - y.mean())


def test_small_workspace_and_empty_cells(monkeypatch):
    rng = np.random.default_rng(124)
    x = rng.integers(0, 5, size=(61, 35)).astype(float)
    ys = (rng.random((7, 61)) < .3).astype(float)
    order, _, ends = activity._descending_order_ranks_and_ends(x)
    monkeypatch.setattr(activity, "host_thread_count", lambda: 2)
    tiny = activity._aupr_cells_preordered(ys, order, ends, collapse_ties=True, max_elements=100)
    roomy = activity._aupr_cells_preordered(ys, order, ends, collapse_ties=True, max_elements=100_000)
    np.testing.assert_allclose(tiny, roomy, rtol=1e-14, atol=1e-15)
    assert activity.score_cells(x, np.empty((0, 61)))["aupr"].shape == (0, 35)


@pytest.mark.parametrize("dangling", [False, True])
@pytest.mark.parametrize("damping", [0.0, .5, .9])
def test_ppr_against_dense_linear_system(dangling, damping):
    rng = np.random.default_rng(125)
    adj = rng.random((17, 17))
    adj[adj < .75] = 0
    adj += np.eye(17)
    if dangling:
        adj[[2, 9]] = 0
    seeds = rng.random((17, 4))
    seeds /= seeds.sum(axis=0)
    before = seeds.copy()
    row_sum = adj.sum(axis=1)
    normalized = adj / np.where(row_sum > 0, row_sum, 1)[:, None]
    expected = []
    for v in seeds.T:
        transition = normalized.copy()
        transition[row_sum == 0] = v
        expected.append(np.linalg.solve(np.eye(17) - damping * transition.T, (1 - damping) * v))
    actual = ppr_batch(sparse.csr_matrix(adj), seeds, damping=damping, tol=1e-14, max_iter=500)
    np.testing.assert_allclose(actual, expected, rtol=1e-11, atol=1e-13)
    np.testing.assert_allclose(actual.sum(axis=1), 1, atol=1e-12)
    np.testing.assert_array_equal(seeds, before)
