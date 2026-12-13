"""End-to-end tests for unified sclazy.Session with AnnData and exact equivalence."""

from __future__ import annotations

import anndata as ad
import numpy as np
import pytest
from scipy import sparse

import sclazy
from gsvafast import zscore, zscore_sparse
from sclazy.jasmine import jasmine_reference
from viperfast import AreaPlan, Regulon


def test_session_anndata_shared_families_and_exact_equivalence():
    rng = np.random.RandomState(2026)
    n_cells, n_genes = 60, 150
    X = rng.exponential(scale=1.2, size=(n_cells, n_genes))
    X[rng.rand(n_cells, n_genes) < 0.6] = 0.0
    X = np.round(X, 2)

    adata = ad.AnnData(X=X)
    adata.obs_names = [f"cell_{i}" for i in range(n_cells)]
    adata.var_names = [f"gene_{j}" for j in range(n_genes)]

    valid = np.flatnonzero((X.mean(axis=0) > 0) & (X.var(axis=0, ddof=1) > 0))
    gene_sets_idx = [rng.choice(valid, size=12, replace=False).tolist() for _ in range(5)]
    gene_sets_names = [[adata.var_names[i] for i in gs] for gs in gene_sets_idx]

    # Build a fixed KNN graph
    k = 8
    indices = np.empty((n_cells, k), dtype=np.int64)
    for i in range(n_cells):
        pool = np.delete(np.arange(n_cells), i)
        indices[i] = rng.choice(pool, size=k, replace=False)
    dists = rng.uniform(0.2, 2.0, size=(n_cells, k))

    sess = sclazy.Session(adata)
    sess.set_graph(indices=indices, distances=dists)

    # Family A: 4 moment consumers -> should compute moments ONCE and reuse 3+ times
    z = sess.gsva_zscore(gene_sets_names)
    p = sess.gsva_plage(gene_sets_names)
    ams = sess.add_module_score(gene_sets_names, nbin=10, ctrl=5, seed=1)
    vam_res = sess.vam(gene_sets_names, gamma=True, seed=21)

    assert sess.stats["moment_computes"] == 1
    assert sess.stats["moment_reuses"] == 3
    assert z.shape == (n_cells, 5)
    assert p.shape == (n_cells, 5)
    assert ams.shape == (n_cells, 5)
    assert vam_res["cdf"].shape == (n_cells, 5)
    assert np.all((vam_res["cdf"] >= 0.0) & (vam_res["cdf"] <= 1.0))

    # Family B: AUCell + ssGSEA + JASMINE -> should sort ONCE and reuse twice
    auc = sess.aucell(gene_sets_names, seed=21)
    ss = sess.ssgsea(gene_sets_names, seed=21)
    jas = sess.jasmine(gene_sets_names, method="oddsratio", seed=21)

    assert sess.stats["rank_computes"] == 1
    assert sess.stats["rank_reuses"] == 2
    assert auc.shape == (n_cells, 5)
    assert ss.shape == (n_cells, 5)
    assert jas["scores"].shape == (n_cells, 5)

    # Family C: VISION + Hotspot + Moran's I -> graph built ONCE, reused 3 times,
    # and Hotspot/Moran's I also reuse the already-computed gene moments!
    vis = sess.vision_consistency(z)
    hs = sess.hotspot()
    mi = sess.morans_i()

    assert sess.stats["graph_builds"] == 1
    assert sess.stats["graph_reuses"] == 3
    assert sess.stats["moment_computes"] == 1
    assert sess.stats["moment_reuses"] == 5
    assert vis.shape == (5,)
    assert hs["C"].shape == (n_genes,)
    assert mi["I"].shape == (n_genes,)

    # Verify standalone vs shared exactness for JASMINE
    jas_standalone = sclazy.jasmine(X.T, gene_sets_idx, method="oddsratio")
    np.testing.assert_allclose(jas["scores"], jas_standalone["scores"].T, rtol=0, atol=1e-13)

    # Verify streaming run_rank_family (single-threaded & multi-threaded) matches Session cached outputs
    sess_stream = sclazy.Session(adata)
    streamed = sess_stream.run_rank_family(gene_sets_names, seed=21, sample_chunk=17, n_jobs=1)
    streamed_mt = sess_stream.run_rank_family(gene_sets_names, seed=21, sample_chunk=17, n_jobs=4)
    for res_s in (streamed, streamed_mt):
        np.testing.assert_allclose(res_s["aucell"], auc, rtol=0, atol=1e-14)
        np.testing.assert_allclose(res_s["ssgsea"], ss, rtol=0, atol=1e-13)
        np.testing.assert_allclose(res_s["jasmine"], jas["scores"], rtol=0, atol=1e-13)


def test_signed_rank_family_matches_positive_only_reference():
    x = np.random.default_rng(6).integers(-2, 4, (31, 43))
    x[0] = -2
    x[1] = 0
    sets = [[0, 1, 2], [3, 4, 4, 8]]
    sess = sclazy.Session(sparse.csr_matrix(x))
    for method in ("oddsratio", "likelihood"):
        ref = jasmine_reference(x.T, sets, method=method)
        result = sess.run_rank_family(sets, jasmine_method=method, sample_chunk=5)
        np.testing.assert_allclose(result["jasmine"], ref["scores"].T, atol=1e-13, rtol=0)
    assert sess.stats["expression_vectors_sorted"] == 2 * len(x)


def test_sparse_moment_family_matches_dense_without_densifying(monkeypatch):
    rng = np.random.default_rng(17)
    x = rng.integers(0, 15, (1111, 48), dtype=np.int32)
    x[rng.random(x.shape) < .65] = 0
    x[:, 0] = 0
    x[:, 1] = 80000
    x[:, 2] += 90000
    sets = [[0, 1, 2, 2], [5, 2, 16], [7, 1, 13]]
    controls = [[8, 9, 8], [], [7]]
    dense = sclazy.Session(x)
    expected = dense.add_module_score(sets, nbin=4, ctrl=3, seed=7)
    expected_fixed = dense.add_module_score(sets, control_indices=controls)
    expected_z = zscore(x.T, sets).T

    mat = sparse.csr_matrix(x)
    sess = sclazy.Session(mat)
    toarray = sparse.csr_matrix.toarray

    def score_matrices_only(block, *args, **kwargs):
        assert block.shape[1] <= 2 * len(sets), "densified expression"
        return toarray(block, *args, **kwargs)

    with monkeypatch.context() as guard:
        guard.setattr(sparse.csr_matrix, "toarray", score_matrices_only)
        actual = sess.add_module_score(sets, nbin=4, ctrl=3, seed=7)
        fixed = sess.add_module_score(sets, control_indices=controls)
        np.testing.assert_allclose(actual, expected, atol=1e-13, rtol=0)
        np.testing.assert_allclose(fixed, expected_fixed, atol=1e-13, rtol=0)
        np.testing.assert_allclose(sess.gsva_zscore(sets), expected_z, atol=1e-13, rtol=0)
        for fmt in (mat, mat.tocsc()):
            got = zscore_sparse(fmt, sets, block_size=73)
            np.testing.assert_allclose(got, expected_z, atol=1e-13, rtol=0)
        assert sess._scaled_gxc is None and sess._genes_x_cells is None
        assert sess.stats["moment_computes"] == 1
    sess.gsva_plage(sets)
    assert sess._scaled_gxc is not None
    monkeypatch.setattr("gsvafast.zscore_sparse", lambda *a, **kw: pytest.fail("ignored cache"))
    np.testing.assert_allclose(sess.gsva_zscore(sets), expected_z, atol=1e-13, rtol=0)


def test_fixed_controls_skip_binning_on_tied_genes():
    x = np.array([[1, 3, 2], [3, 1, 2], [2, 2, 2]])
    sess = sclazy.Session(sparse.csr_matrix(x))
    scores = sess.add_module_score([[0, 0, 2]], control_indices=[[1]])
    expected = x[:, [0, 0, 2]].mean(axis=1) - x[:, 1]
    np.testing.assert_array_equal(scores[:, 0], expected)
    with pytest.raises(ValueError, match="Insufficient"):
        sess.add_module_score([[0]], nbin=2, ctrl=1)


def _area_case(n_genes=48):
    # The unique maximum is in the last chunk. All earlier cells have tied
    # extrema, so chunk-local shifts would give incorrect matrix scores.
    x = np.tile(np.arange(n_genes) % 4, (59, 1)).astype(np.float64)
    x[1::2] = x[1::2, ::-1]
    x[-1, 0] = 7
    adata = ad.AnnData(X=x)
    genes = list(adata.var_names)
    plan = AreaPlan(genes, {
        "unsigned": Regulon(genes[::4], np.zeros(len(genes[::4])), np.ones(len(genes[::4]))),
        "mixed": Regulon(genes, np.resize([1., -.4, 0.], n_genes), np.ones(n_genes)),
    }, minsize=1)
    return adata, [[0, 4, 5, 7], [2, 3, 9]], plan


@pytest.mark.parametrize("method", ["matrix", "loop"])
@pytest.mark.parametrize("workers", [1, 4])
def test_rank_family_area_equivalence(method, workers):
    adata, sets, plan = _area_case()
    ref = plan.score(adata.X.T, method=method)
    sess = sclazy.Session(adata)
    result = sess.run_rank_family(sets, area_plan=plan, area_method=method,
                                  sample_chunk=23, n_jobs=workers)
    np.testing.assert_allclose(result["viper_es"], ref.es.T, atol=1e-13, rtol=0)
    np.testing.assert_allclose(result["viper_nes"], ref.nes.T, atol=1e-13, rtol=0)
    assert sess.stats["expression_vectors_sorted"] == adata.n_obs
    assert sess.stats["rank_reuses"] == 3
    assert sess._genes_x_cells is None and not sess._ranks_cache


@pytest.mark.parametrize(("n_genes", "method"), [(48, "matrix"), (1001, "loop")])
def test_area_auto_and_gene_axis_validation(n_genes, method):
    adata, sets, plan = _area_case(n_genes)
    ref = plan.score(adata.X.T, method=method)
    sess = sclazy.Session(adata)
    result = sess.run_rank_family(sets, area_plan=plan, sample_chunk=13)
    np.testing.assert_allclose(result["viper_nes"], ref.nes.T, atol=1e-13, rtol=0)
    for invalid in (adata[:, ::-1], adata[:, :-1]):
        with pytest.raises(ValueError, match="gene axis"):
            sclazy.Session(invalid).run_rank_family(sets, area_plan=plan)
    with pytest.raises(ValueError, match="area_method"):
        sess.run_rank_family(sets, area_plan=plan, area_method="other")


@pytest.mark.parametrize("storage", ["dense", "csr", "csc"])
def test_backed_h5ad_rank_family_and_memmaps(tmp_path, storage):
    adata, sets, plan = _area_case()
    memory = sclazy.Session(adata)
    expected = memory.run_rank_family(sets, area_plan=plan)
    controls = [[2, 3], [3, 7]]
    expected_ams = memory.add_module_score(sets, control_indices=controls)
    expected_z = memory.gsva_zscore(sets)
    if storage != "dense":
        adata.X = sparse.csr_matrix(adata.X).asformat(storage)
    path = tmp_path / "expression.h5ad"
    adata.write_h5ad(path)
    backed = ad.read_h5ad(path, backed="r")
    directory = tmp_path / "scores"
    try:
        assert backed.isbacked
        sess = sclazy.Session(backed)
        result = sess.run_rank_family(sets, area_plan=plan, sample_chunk=23, n_jobs=4,
                                      memmap_dir=directory)
        assert set(result) == set(expected)
        for key, score in result.items():
            assert isinstance(score, np.memmap)
            assert score.filename.parent == directory
            np.testing.assert_allclose(score, expected[key], atol=1e-13, rtol=0)
            reopened = np.memmap(score.filename, dtype=score.dtype, mode="r", shape=score.shape)
            np.testing.assert_array_equal(reopened, score)
        # A second call in the same directory preserves previously returned maps.
        second = sess.run_rank_family(sets, area_plan=plan, sample_chunk=17,
                                      memmap_dir=directory, out_dtype=np.float32)
        for key, score in second.items():
            assert score.dtype == np.float32 and score.filename != result[key].filename
            np.testing.assert_array_equal(score, expected[key].astype(np.float32))
        assert len(list(directory.iterdir())) == 2 * len(expected)
        np.testing.assert_allclose(sess.gsva_zscore(sets), expected_z, atol=1e-13, rtol=0)
        ams = sess.add_module_score(sets, control_indices=controls)
        np.testing.assert_allclose(ams, expected_ams, atol=1e-13, rtol=0)
        assert sess._genes_x_cells is None and sess._scaled_gxc is None
    finally:
        backed.file.close()


def test_matrix_protocol_bounds_every_read():
    x = np.random.default_rng(13).integers(0, 5, (1031, 48))

    class SliceOnly:
        shape = x.shape
        limit = 1024

        def __array__(self, *args, **kwargs):
            pytest.fail("converted the whole dataset")

        def __getitem__(self, rows):
            assert isinstance(rows, slice) and 0 < rows.stop - rows.start <= self.limit
            return x[rows]

    source = SliceOnly()
    sess = sclazy.Session(source)
    dense = sclazy.Session(x)
    sets = [[0, 2, 5], [9, 13, 40]]
    np.testing.assert_allclose(sess.gsva_zscore(sets), dense.gsva_zscore(sets), atol=1e-13, rtol=0)
    np.testing.assert_allclose(sess.add_module_score(sets, nbin=2, ctrl=3),
                               dense.add_module_score(sets, nbin=2, ctrl=3), atol=1e-13, rtol=0)
    source.limit = 23
    _, _, plan = _area_case()
    result = sess.run_rank_family(sets, area_plan=plan, sample_chunk=23)
    ref = plan.score(x.T)
    np.testing.assert_allclose(result["viper_nes"], ref.nes.T, atol=1e-13, rtol=0)


def test_memmap_raw_ssgsea_and_cleanup_after_failed_chunk(tmp_path):
    adata, sets, _ = _area_case()
    sess = sclazy.Session(adata)
    expected = sess.ssgsea(sets, normalize=False)
    result = sess.run_rank_family(sets, normalize_ssgsea=False, sample_chunk=11,
                                  out_dtype=np.float32, memmap_dir=tmp_path)
    np.testing.assert_array_equal(result["ssgsea"], expected.astype(np.float32))
    original_files = set(tmp_path.iterdir())
    bad = adata.X.copy()
    bad[-1, 0] = np.nan
    with pytest.raises(ValueError, match="finite"):
        sclazy.Session(bad).run_rank_family(sets, sample_chunk=11, n_jobs=4, memmap_dir=tmp_path)
    assert set(tmp_path.iterdir()) == original_files
