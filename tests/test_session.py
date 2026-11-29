"""End-to-end tests for unified sclazy.Session with AnnData and exact equivalence."""

from __future__ import annotations

import anndata as ad
import numpy as np
import pytest

import sclazy
from sclazy.graph_stats import weights_from_distances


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
