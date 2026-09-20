import numpy as np
import pytest
from scipy import sparse
from scipy.special import ndtri
from scipy.stats import rankdata
from viperfast import AreaPlan, Regulon


def literal_reference(x, genes, regs, method):
    """Whole-array, per-regulon formula independent of the sparse plan."""
    q = rankdata(x, axis=0) / (len(genes) + 1)
    t = abs(q - .5) * 2
    t += (1 - (t.max() if method == "matrix" else t.max(axis=0))) / 2
    one, two = ndtri(t), ndtri(q)
    out, nes = [], []
    for reg in regs.values():
        pairs = [(i, genes.index(g)) for i, g in enumerate(reg.targets) if g in genes]
        i, pos = np.asarray(pairs).T
        w = np.asarray(reg.likelihood)[i]
        m = np.asarray(reg.mode)[i]
        s1 = (m * w) @ two[pos] / w.sum()
        s2 = ((1 - abs(m)) * w) @ one[pos] / w.sum()
        result = (abs(s1) + np.maximum(s2, 0)) * np.where(s1 == 0, 1, np.sign(s1))
        out.append(result)
        nes.append(result * np.sqrt(np.sum((w / w.max()) ** 2)))
    return np.array(out), np.array(nes)


@pytest.mark.parametrize("method", ["matrix", "loop"])
@pytest.mark.parametrize("block", [1, 3, 100])
@pytest.mark.parametrize("as_sparse", [False, True])
def test_ties_signed_partial_and_sparse(method, block, as_sparse):
    genes = list("abcdef")
    x = np.array([[0, 2, 0, 3], [0, 2, 0, 3], [0, 2, 0, 3],
                  [0, 2, 1, 3], [1, 2, 1, 3], [1, 2, 1, 0]], dtype=float)
    regs = {"TF": Regulon(["a", "b", "e", "f", "missing"],
                          [1, -.3, 0, .7, -1], [1, .5, .3, .8, 1]),
            "unsigned": Regulon(["b", "d", "f"], [0, 0, 0], [.5, 1, .6])}
    plan = AreaPlan(genes, regs, minsize=1)
    result = plan.score(sparse.csc_matrix(x) if as_sparse else x,
                        method=method, block_size=block)
    es, nes = literal_reference(x, genes, regs, method)
    np.testing.assert_allclose(result.es, es, atol=2e-14)
    np.testing.assert_allclose(result.nes, nes, atol=2e-14)
    assert result.names == tuple(regs)


def test_background_genes_still_affect_rank_and_input_unchanged():
    x = np.arange(24.).reshape(6, 4)
    before = x.copy()
    regs = {"TF": Regulon(["b", "d"], [1, -1], [1, .5])}
    plan = AreaPlan(list("abcdef"), regs, minsize=2)
    got = plan.score(x)
    es, nes = literal_reference(x, list("abcdef"), regs, "matrix")
    np.testing.assert_allclose(got.nes, nes)
    np.testing.assert_array_equal(x, before)
    assert got.method == "matrix"


def test_auto_and_validation():
    genes = [str(i) for i in range(1002)]
    plan = AreaPlan(genes, {"TF": Regulon(genes, np.ones(1002), np.ones(1002))})
    assert plan.score(np.ones((1002, 2))).method == "loop"
    with pytest.raises(ValueError, match="finite"):
        plan.score(np.full((1002, 1), np.nan))
    with pytest.raises(ValueError, match="aligned"):
        AreaPlan(["a"], {"TF": Regulon(["a", "a"], [1, 1], [1, 1])}, 1)


def test_extreme_likelihood_rescaling_and_single_cell():
    regs = {"TF": Regulon(["a", "b"], [.1, -1], [1e300, 1e299])}
    plan = AreaPlan(list("abc"), regs, 1)
    assert np.isfinite(plan.score(np.array([[1.], [2.], [3.]])).nes).all()


def test_auto_large_target_union_with_mixed_modes():
    rng = np.random.default_rng(4)
    genes = [str(i) for i in range(1002)]
    x = rng.integers(0, 5, size=(1002, 3)).astype(float)
    regs = {"TF": Regulon(genes, rng.uniform(-1, 1, len(genes)),
                          rng.uniform(.1, 1, len(genes)))}
    result = AreaPlan(genes, regs).score(x, block_size=1)
    _, expected = literal_reference(x, genes, regs, "loop")
    assert result.method == "loop"
    np.testing.assert_allclose(result.nes, expected, atol=1e-13)


def test_pure_directional_path_independent_of_method_and_block():
    genes = list("abcdef")
    x = np.array([[0, 1], [0, 1], [0, 1], [1, 1], [1, 1], [1, 0.]])
    regs = {"TF": Regulon(["a", "d", "f"], [1, -1, 1], [.2, 1, .7])}
    plan = AreaPlan(genes, regs, 1)
    assert plan.unsigned.nnz == 0
    for method in ("matrix", "loop"):
        for block in (1, 64):
            np.testing.assert_allclose(plan.score(x, method=method, block_size=block).nes,
                                       literal_reference(x, genes, regs, method)[1], atol=1e-14)


@pytest.mark.parametrize("method", ["matrix", "loop"])
def test_unmodified_r_fixture(method):
    import json
    from pathlib import Path
    fixture = json.loads((Path(__file__).parent / "official_edges.json").read_text())
    regs = {"TF": Regulon(["a", "b", "e", "f", "missing"],
                          [1, -.3, 0, .7, -1], [1, .5, .3, .8, 1]),
            "unsigned": Regulon(["b", "d", "f"], [0, 0, 0], [.5, 1, .6])}
    actual = AreaPlan(list("abcdef"), regs, 1).score(np.array(fixture["expression"]), method=method)
    np.testing.assert_allclose(actual.es, fixture[method]["es"], atol=2e-14)
    np.testing.assert_allclose(actual.nes, fixture[method]["nes"], atol=2e-14)
