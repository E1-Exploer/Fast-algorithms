"""Frozen-v1 versus scTenifoldKnk-Fast 0.2.0 benchmark helper."""

from __future__ import annotations

import argparse
import statistics
import time

import numpy as np

from sctenifoldfast import (
    d_regulation,
    manifold_alignment,
    pcnet,
    tensor_decomposition_fast,
)
from sctenifoldknkfast import (
    apply_knockout,
    cpm_normalization,
    sc_tenifold_knk,
    sc_tenifold_knk_many,
    strict_direction,
)


def make_networks_v1(counts, names, *, n_net, n_cells, n_comp, q, seed):
    array = np.asarray(counts, dtype=np.float64)
    n_genes, n_col = array.shape
    rng = np.random.default_rng(seed)
    index = {str(name): i for i, name in enumerate(names)}
    networks = []
    for _ in range(int(n_net)):
        drawn = rng.choice(n_col, size=int(n_cells), replace=True)
        subset = array[:, drawn]
        keep = subset.sum(axis=1) > 0
        net, _ = pcnet(
            subset[keep],
            n_comp=int(n_comp),
            scale_scores=True,
            symmetric=False,
            q=float(q),
            backend="secular",
            gene_names=names[keep],
        )
        full = np.zeros((n_genes, n_genes), dtype=np.float64)
        kept = [index[str(name)] for name in names[keep]]
        full[np.ix_(kept, kept)] = net
        networks.append(full)
    return networks


def pipeline_v1(counts, gene_ko, names, **kw):
    norm = cpm_normalization(counts)
    nets = make_networks_v1(norm, names, **kw)
    wild = tensor_decomposition_fast(
        nets, rank=kw["td_k"], max_iter=kw["td_iter"], tol=1e-5, n_decimal=3, seed=kw["seed"]
    )
    wild = strict_direction(wild, 0.0)
    np.fill_diagonal(wild, 0.0)
    wild = wild.T.copy()
    knocked = apply_knockout(wild, gene_ko, names)
    coords, info = manifold_alignment(
        wild, knocked, d=2, x_genes=names, y_genes=names, backend="auto"
    )
    regulation = d_regulation(coords, row_names=info["row_names"])
    return wild, knocked, coords, regulation


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--genes", type=int, default=200)
    parser.add_argument("--cells", type=int, default=100)
    parser.add_argument("--n-net", type=int, default=8)
    parser.add_argument("--n-cells", type=int, default=50)
    parser.add_argument("--runs", type=int, default=5)
    parser.add_argument("--multi", type=int, default=0)
    args = parser.parse_args()
    rng = np.random.default_rng(21)
    counts = rng.poisson(2.5, size=(args.genes, args.cells)).astype(np.float64) + 0.2
    names = np.array([f"g{i}" for i in range(args.genes)])
    kw = dict(
        n_net=args.n_net,
        n_cells=args.n_cells,
        n_comp=3,
        q=0.8,
        td_k=3,
        td_iter=40,
        seed=1,
    )

    def timed(fn):
        fn()
        runs = []
        for _ in range(args.runs):
            start = time.perf_counter()
            fn()
            runs.append(time.perf_counter() - start)
        return runs, statistics.median(runs)

    if args.multi > 0:
        kos = [f"g{i}" for i in range(2, 2 + args.multi)]
        v1_runs, v1_med = timed(
            lambda: [pipeline_v1(counts, gene, names, **kw) for gene in kos]
        )
        v2_runs, v2_med = timed(
            lambda: sc_tenifold_knk_many(
                counts,
                kos,
                gene_names=names,
                qc=False,
                nc_n_net=args.n_net,
                nc_n_cells=args.n_cells,
                nc_n_comp=3,
                nc_q=0.8,
                td_k=3,
                td_max_iter=40,
                td_n_decimal=3,
                ma_n_dim=2,
                pcnet_backend="secular",
                manifold_backend="auto",
                seed=1,
            )
        )
        print(f"multi={args.multi} v1={v1_med:.6f} v2={v2_med:.6f} speedup={v1_med/v2_med:.2f}x")
        print("v1_runs", v1_runs)
        print("v2_runs", v2_runs)
        return

    w1, k1, c1, r1 = pipeline_v1(counts, "g2", names, **kw)
    out = sc_tenifold_knk(
        counts,
        "g2",
        gene_names=names,
        qc=False,
        nc_n_net=args.n_net,
        nc_n_cells=args.n_cells,
        nc_n_comp=3,
        nc_q=0.8,
        td_k=3,
        td_max_iter=40,
        td_n_decimal=3,
        ma_n_dim=2,
        pcnet_backend="secular",
        manifold_backend="auto",
        seed=1,
    )
    c2 = out.manifold.copy()
    for dim in range(c2.shape[1]):
        if np.dot(c2[:, dim], c1[:, dim]) < 0:
            c2[:, dim] *= -1.0
    print(
        "errors",
        float(np.max(np.abs(w1 - out.wild_type))),
        float(np.max(np.abs(k1 - out.knockout))),
        float(np.max(np.abs(c1 - c2))),
        float(np.max(np.abs(r1.distance - out.regulation.distance))),
    )
    v1_runs, v1_med = timed(lambda: pipeline_v1(counts, "g2", names, **kw))
    v2_runs, v2_med = timed(
        lambda: sc_tenifold_knk(
            counts,
            "g2",
            gene_names=names,
            qc=False,
            nc_n_net=args.n_net,
            nc_n_cells=args.n_cells,
            nc_n_comp=3,
            nc_q=0.8,
            td_k=3,
            td_max_iter=40,
            td_n_decimal=3,
            ma_n_dim=2,
            pcnet_backend="secular",
            manifold_backend="auto",
            seed=1,
        )
    )
    print(f"v1={v1_med:.6f} v2={v2_med:.6f} speedup={v1_med/v2_med:.2f}x")
    print("v1_runs", v1_runs)
    print("v2_runs", v2_runs)


if __name__ == "__main__":
    main()
