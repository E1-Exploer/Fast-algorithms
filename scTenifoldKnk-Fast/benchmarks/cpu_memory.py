"""One CPU/memory measurement per fresh process; no large default workload.

Select old/new Knk with PYTHONPATH, always using the same Net-Fast source.
Outputs are written after the measured section. See ../实验计划.md.
"""

from __future__ import annotations

import argparse
import json
import platform
import resource
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy import sparse

import sctenifoldfast
import sctenifoldknkfast as knk
import sctenifoldknkfast.pipeline as pipeline


def _score_fixed_wt(wild, names, args):
    prepare = getattr(pipeline, "_prepare_knockout_reference", None)
    extra = {}
    if prepare is not None:
        extra["manifold_reference"] = prepare(wild, names, args.manifold_backend)

    def one(gene):
        ko, coords, info, regulation = pipeline._knockout_and_score(
            wild, str(gene), names, ma_n_dim=2,
            manifold_backend=args.manifold_backend, **extra,
        )
        return knk.KnkResult(wild, ko, coords, regulation, names, info, None)

    if args.jobs == 1:
        return [one(gene) for gene in names[:args.n_ko]]
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        return list(pool.map(one, names[:args.n_ko]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=["cpm", "direction", "networks", "alignment", "scoring", "pipeline", "many"], required=True)
    parser.add_argument("--genes", type=int, default=32)
    parser.add_argument("--cells", type=int, default=40)
    parser.add_argument("--n-net", type=int, default=3)
    parser.add_argument("--n-cells", type=int, default=20)
    parser.add_argument("--n-ko", type=int, default=3)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--td-iter", type=int, default=40)
    parser.add_argument("--lambda-mix", type=float, default=0.4)
    parser.add_argument("--manifold-backend", choices=["structured", "dense", "auto"], default="structured")
    parser.add_argument("--symmetric", action="store_true")
    parser.add_argument("--fixed-networks", action="store_true")
    parser.add_argument("--zero-gene-fraction", type=float, default=0.0)
    parser.add_argument("--seed", type=int, default=21)
    parser.add_argument("--counts", type=Path, help="NPZ with counts and gene_names (optional real input)")
    parser.add_argument("--wild", type=Path, help="Shared WT CSV for direction/alignment/scoring")
    parser.add_argument("--cell-indices", type=Path, help="CSV of shared one-based cell indices, one network per row")
    parser.add_argument("--output", type=Path, required=True, help="JSON metrics path")
    parser.add_argument("--save-arrays", action="store_true", help="Save sibling NPZ outside measured section")
    parser.add_argument("--export-official", type=Path, help="Save shared matrices as CSV for official R outside timing")
    args = parser.parse_args()
    rng = np.random.default_rng(args.seed)
    if args.counts:
        with np.load(args.counts, allow_pickle=False) as data:
            counts = np.asarray(data["counts"], dtype=np.float64)
            names = np.asarray(data["gene_names"], dtype=str)
    else:
        counts = rng.poisson(2.5, size=(args.genes, args.cells)).astype(float) + 0.2
        names = np.array([f"g{i}" for i in range(args.genes)])
    genes, cells = counts.shape
    if not 0 <= args.zero_gene_fraction < 1:
        parser.error("zero-gene-fraction must be in [0, 1)")
    zero_genes = int(genes * args.zero_gene_fraction)
    if zero_genes:
        counts[-zero_genes:] = 0
    if not 1 <= args.n_ko <= genes:
        parser.error("n-ko must be between 1 and the number of genes")
    wild = None
    if args.case in {"direction", "alignment", "scoring"}:
        wild = np.loadtxt(args.wild, delimiter=",") if args.wild else rng.normal(scale=0.2, size=(genes, genes))
        if args.symmetric:
            wild = (wild + wild.T) / 2
        np.fill_diagonal(wild, 0)
        if wild.shape != (genes, genes):
            parser.error("wild matrix shape must match counts/gene_names")
    nets = None
    if args.fixed_networks:
        nets = [
            sparse.random(genes, genes, density=0.02, format="csr", rng=rng,
                          data_rvs=lambda size: rng.normal(scale=0.2, size=size))
            for _ in range(args.n_net)
        ]
    # Replay identical subsamples in old/new; no reliance on RNG call order.
    if args.cell_indices:
        indices = list(np.loadtxt(args.cell_indices, delimiter=",", dtype=int, ndmin=2) - 1)
    else:
        indices = [rng.choice(cells, size=args.n_cells, replace=True) for _ in range(args.n_net)]
    options = dict(
        gene_names=names, nc_n_net=args.n_net, nc_n_cells=args.n_cells,
        nc_n_comp=3, nc_q=0.8, nc_lambda=args.lambda_mix, td_k=3,
        td_max_iter=args.td_iter, seed=1, n_jobs=args.jobs,
        pcnet_backend="secular", manifold_backend=args.manifold_backend,
        networks=nets, cell_indices=indices,
    )
    start_rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    cpu_start, wall_start = time.process_time(), time.perf_counter()
    if args.case == "cpm":
        result = knk.cpm_normalization(counts)
    elif args.case == "direction":
        result = knk.strict_direction(wild, args.lambda_mix)
    elif args.case == "networks":
        result = knk.make_networks(
            counts, names, n_net=args.n_net, n_cells=args.n_cells, n_comp=3,
            cell_indices=indices, n_jobs=args.jobs, backend="secular", q=0.8,
        )
    elif args.case == "alignment":
        knockout = knk.apply_knockout(wild, str(names[0]), names)
        result = knk.manifold_alignment_knk(
            wild, knockout, d=2, x_genes=names, y_genes=names,
            backend=args.manifold_backend,
        )
    elif args.case == "pipeline":
        result = knk.sc_tenifold_knk(counts, str(names[0]), **options)
    elif args.case == "scoring":
        result = _score_fixed_wt(wild, names, args)
    else:
        result = knk.sc_tenifold_knk_many(counts, names[:args.n_ko], **options)
    wall_s = time.perf_counter() - wall_start
    cpu_s = time.process_time() - cpu_start
    peak_rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    unit = 1 if platform.system() == "Darwin" else 1024
    metrics = {
        "case": args.case, "genes": genes, "cells": cells,
        "n_net": args.n_net, "n_ko": args.n_ko, "jobs": args.jobs,
        "fixed_networks": args.fixed_networks, "wall_s": wall_s, "cpu_s": cpu_s,
        "peak_rss_bytes": peak_rss * unit,
        "pre_stage_high_water_bytes": start_rss * unit,
        "knk_source": knk.__file__, "net_source": sctenifoldfast.__file__,
        "numpy": np.__version__, "python": platform.python_version(),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(metrics, indent=2) + "\n")
    print(json.dumps(metrics))
    if args.save_arrays:
        arrays = {}
        if args.case in {"cpm", "direction"}:
            arrays["result"] = result
        elif args.case == "networks":
            for i, matrix in enumerate(result):
                for key in ("data", "indices", "indptr"):
                    arrays[f"net_{i}_{key}"] = getattr(matrix, key)
        elif args.case == "alignment":
            arrays.update(manifold=result[0], eigenvalues=result[1]["eigenvalues"])
        else:
            results = result if isinstance(result, list) else [result]
            arrays["wild_type"] = results[0].wild_type
            for i, item in enumerate(results):
                arrays[f"knockout_{i}"] = item.knockout
                arrays[f"manifold_{i}"] = item.manifold
                for key in ("gene", "distance", "z", "fc", "p_value", "p_adj"):
                    values = getattr(item.regulation, key)
                    arrays[f"{key}_{i}"] = values.astype(str) if key == "gene" else values
                arrays[f"lambda_boxcox_{i}"] = np.nan if item.regulation.lambda_boxcox is None else item.regulation.lambda_boxcox
                arrays[f"eigenvalues_{i}"] = item.manifold_info["eigenvalues"]
        np.savez(args.output.with_suffix(".npz"), **arrays)
    if args.export_official:
        folder = args.export_official
        folder.mkdir(parents=True, exist_ok=True)
        np.savetxt(folder / "counts.csv", counts, delimiter=",")
        np.savetxt(folder / "names.txt", names, fmt="%s")
        np.savetxt(folder / "cell_indices.csv", np.stack(indices) + 1, delimiter=",", fmt="%d")
        if wild is not None:
            np.savetxt(folder / "wild.csv", wild, delimiter=",")
        elif args.case in {"pipeline", "many"}:
            item = result[0] if isinstance(result, list) else result
            np.savetxt(folder / "wild.csv", item.wild_type, delimiter=",")


if __name__ == "__main__":
    main()
