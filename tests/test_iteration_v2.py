"""Iteration-v2 regression for sparse networks and cached manifold."""

from __future__ import annotations

import numpy as np

from sctenifoldfast import manifold_alignment, tensor_decomposition_fast
from sctenifoldknkfast import (
    apply_knockout,
    cpm_normalization,
    make_networks,
    manifold_alignment_knk,
    sc_tenifold_knk,
    sc_tenifold_knk_many,
    strict_direction,
)


def _make_dense_v1(
    counts,
    gene_names,
    *,
    n_net,
    n_cells,
    n_comp,
    q,
    backend,
    seed,
    cell_indices=None,
):
    """Frozen 0.1.0 dense embedding for exact regression."""
    from sctenifoldfast import pcnet

    array = np.asarray(counts, dtype=np.float64)
    names = np.asarray(gene_names)
    n_genes, n_col = array.shape
    rng = np.random.default_rng(seed)
    index = {str(name): i for i, name in enumerate(names)}
    networks = []
    for k in range(int(n_net)):
        if cell_indices is None:
            drawn = rng.choice(n_col, size=int(n_cells), replace=True)
        else:
            drawn = np.asarray(cell_indices[k], dtype=int)
        subset = array[:, drawn]
        keep = subset.sum(axis=1) > 0
        net, _ = pcnet(
            subset[keep],
            n_comp=int(n_comp),
            scale_scores=True,
            symmetric=False,
            q=float(q),
            backend=backend,
            gene_names=names[keep],
        )
        full = np.zeros((n_genes, n_genes), dtype=np.float64)
        kept = [index[str(name)] for name in names[keep]]
        full[np.ix_(kept, kept)] = net
        networks.append(full)
    return networks


def test_sparse_networks_match_dense_embedding():
    rng = np.random.default_rng(11)
    counts = rng.poisson(2.0, size=(40, 35)).astype(np.float64) + 0.1
    # Force a few all-zero genes in some subsamples.
    counts[0, :] = 0.0
    names = np.array([f"g{i}" for i in range(40)])
    norm = cpm_normalization(counts)
    dense = _make_dense_v1(
        norm, names, n_net=3, n_cells=20, n_comp=3, q=0.75, backend="secular", seed=2
    )
    sparse = make_networks(
        norm, names, n_net=3, n_cells=20, n_comp=3, q=0.75, backend="secular", seed=2
    )
    for left, right in zip(dense, sparse):
        np.testing.assert_array_equal(left, right.toarray())
    t_dense = tensor_decomposition_fast(dense, rank=2, max_iter=20, n_decimal=3, seed=2)
    t_sparse = tensor_decomposition_fast(sparse, rank=2, max_iter=20, n_decimal=3, seed=2)
    np.testing.assert_array_equal(t_dense, t_sparse)


def test_cached_manifold_matches_net_dense():
    rng = np.random.default_rng(12)
    n = 48
    names = np.array([f"g{i}" for i in range(n)])
    wt = rng.normal(scale=0.2, size=(n, n))
    wt = 0.5 * (wt + wt.T)
    np.fill_diagonal(wt, 0.0)
    wt = strict_direction(wt, 1.0)
    np.fill_diagonal(wt, 0.0)
    wt = wt.T.copy()
    ko = apply_knockout(wt, "g5", names)
    dense, _ = manifold_alignment(
        wt, ko, d=2, x_genes=names, y_genes=names, backend="dense"
    )
    cached, info = manifold_alignment_knk(
        wt, ko, d=2, x_genes=names, y_genes=names, backend="structured"
    )
    assert info["backend"] == "structured_cached"
    flipped = cached.copy()
    for k in range(2):
        if np.dot(flipped[:, k], dense[:, k]) < 0:
            flipped[:, k] *= -1.0
    assert float(np.max(np.abs(flipped - dense))) < 1e-10


def test_multi_knockout_matches_single_calls():
    rng = np.random.default_rng(13)
    genes, cells = 24, 40
    counts = rng.poisson(2.0, size=(genes, cells)).astype(np.float64) + 0.2
    names = np.array([f"g{i}" for i in range(genes)])
    kos = ["g1", "g4", "g7"]
    kwargs = dict(
        gene_names=names,
        qc=False,
        nc_n_net=2,
        nc_n_cells=22,
        nc_n_comp=3,
        nc_q=0.7,
        td_k=2,
        td_max_iter=15,
        td_n_decimal=3,
        ma_n_dim=2,
        pcnet_backend="secular",
        manifold_backend="structured",
        seed=3,
    )
    batched = sc_tenifold_knk_many(counts, kos, **kwargs)
    for gene, batch in zip(kos, batched):
        single = sc_tenifold_knk(counts, gene, **kwargs)
        np.testing.assert_array_equal(batch.wild_type, single.wild_type)
        np.testing.assert_array_equal(batch.knockout, single.knockout)
        flipped = batch.manifold.copy()
        for k in range(flipped.shape[1]):
            if np.dot(flipped[:, k], single.manifold[:, k]) < 0:
                flipped[:, k] *= -1.0
        np.testing.assert_allclose(flipped, single.manifold, atol=1e-12)
        np.testing.assert_allclose(
            batch.regulation.distance, single.regulation.distance, atol=1e-12
        )
