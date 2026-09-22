import numpy as np
from scipy.stats import rankdata
from gsvafast import SSGSEAPlan, ssgsea
from gsvafast import gsva as implementation


def test_prepared_ssgsea_union_reuses_overlapping_gene_transforms(monkeypatch):
    rng = np.random.default_rng(7)
    x = rng.integers(0, 5, size=(80, 23)).astype(float)
    sets = [np.arange(20), np.arange(5, 45), np.array([7, 7, 8, 12])]
    plan = SSGSEAPlan(sets, 80)
    assert plan.targets.size == 45
    assert sum(m.size for m in plan.members) == 63
    ranks = rankdata(x, axis=0).astype(int)
    order = np.argsort(-ranks, axis=0, kind="stable")
    pos = np.empty_like(order)
    pos[order, np.arange(x.shape[1])] = np.arange(80)[:, None]
    expected = []
    for members in sets:
        members = np.unique(members)
        weight = ranks[members].astype(float) ** .25
        term = 80 - pos[members]
        expected.append((weight * term).sum(0) / weight.sum(0) - (80 * 81 / 2 - term.sum(0)) / (80 - len(members)))
    observed = []
    old_abs = np.abs

    def record(a, *args, **kwargs):
        if a.ndim == 2:
            observed.append(a.shape)
        return old_abs(a, *args, **kwargs)

    monkeypatch.setattr(np, "abs", record)
    np.testing.assert_allclose(plan.score(ranks, pos, normalize=False), expected, atol=1e-13, rtol=0)
    assert observed == [(45, 23)]


def test_standalone_prepares_sets_only_once_across_cell_blocks(monkeypatch):
    rng = np.random.default_rng(17)
    x = rng.random((80, 23))
    calls = []
    original = implementation._validate_sets

    def record(*args):
        calls.append(1)
        return original(*args)

    monkeypatch.setattr(implementation, "_validate_sets", record)
    ssgsea(x, [np.arange(20), np.arange(10, 50)], sample_chunk=3)
    assert len(calls) == 1
