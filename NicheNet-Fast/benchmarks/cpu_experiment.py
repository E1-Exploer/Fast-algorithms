"""Opt-in CPU runs, with explicit real-input or synthetic selection."""
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path
import resource
import statistics
import sys
import time

import numpy as np
from scipy import sparse


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["geneset", "cells", "ppr"], default="geneset")
    parser.add_argument("--module-path", type=Path, help="activity.py or ppr.py from the chosen implementation")
    parser.add_argument("--input", type=Path, help="NPZ containing x and y (geneset), or x and y_cells (cells)")
    parser.add_argument("--adjacency", type=Path, help="PPR adjacency from scipy.sparse.save_npz")
    parser.add_argument("--seeds-file", type=Path, help="PPR personalization matrix from np.save")
    parser.add_argument("--synthetic", action="store_true")
    parser.add_argument("--genes", type=int, default=300)
    parser.add_argument("--ligands", type=int, default=40)
    parser.add_argument("--cells", type=int, default=12)
    parser.add_argument("--positive-rate", type=float, default=.025)
    parser.add_argument("--zero-rate", type=float, default=.8)
    parser.add_argument("--nodes", type=int, default=100)
    parser.add_argument("--edges-per-node", type=int, default=5)
    parser.add_argument("--seeds", type=int, default=8)
    parser.add_argument("--dangling-rate", type=float, default=.05)
    parser.add_argument("--damping", type=float, default=.5)
    parser.add_argument("--tol", type=float, default=1e-12)
    parser.add_argument("--max-iter", type=int, default=200)
    parser.add_argument("--threads", type=int, default=1, help="Activity worker count; also set BLAS environment before launch")
    parser.add_argument("--runs", type=int, default=4)
    parser.add_argument("--seed", type=int, default=41)
    parser.add_argument("--save-result", type=Path)
    args = parser.parse_args()
    if args.runs < 1:
        parser.error("--runs must be positive")
    if args.mode == "ppr":
        real = bool(args.adjacency and args.seeds_file)
        if args.synthetic and (args.adjacency or args.seeds_file or args.input):
            parser.error("synthetic and real input cannot be mixed")
        if not args.synthetic and not real:
            parser.error("PPR needs --synthetic or both --adjacency and --seeds-file")
    elif bool(args.input) == args.synthetic:
        parser.error("choose exactly one of --input and --synthetic")
    module_path = args.module_path or Path(__file__).resolve().parents[1] / "inst/python/nichenetfast" / ("ppr.py" if args.mode == "ppr" else "activity.py")
    spec = importlib.util.spec_from_file_location("nichenet_experiment_impl", module_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    if args.mode != "ppr":
        # The same override applies to the saved implementation for fair runs.
        module.host_thread_count = lambda: max(1, args.threads)
    rng = np.random.default_rng(args.seed)
    if args.mode == "ppr":
        if args.synthetic:
            rows = np.repeat(np.arange(args.nodes), args.edges_per_node)
            cols = rng.integers(0, args.nodes, size=rows.size)
            vals = rng.random(rows.size)
            vals[rows < int(args.nodes * args.dangling_rate)] = 0
            adj = sparse.csr_matrix((vals, (rows, cols)), shape=(args.nodes, args.nodes))
            adj.eliminate_zeros()
            seeds = np.zeros((args.nodes, args.seeds))
            seeds[rng.integers(0, args.nodes, args.seeds), np.arange(args.seeds)] = 1
        else:
            adj = sparse.load_npz(args.adjacency)
            seeds = np.load(args.seeds_file, allow_pickle=False)
        call = lambda: {"ppr": module.ppr_batch(adj, seeds, damping=args.damping, tol=args.tol, max_iter=args.max_iter, backend="cpu")}
        shape = [*adj.shape, seeds.shape[-1]]
    else:
        if args.synthetic:
            x = rng.random((args.genes, args.ligands))
            x[x < args.zero_rate] = 0
            y = (rng.random(args.genes if args.mode == "geneset" else (args.cells, args.genes)) < args.positive_rate).astype(float)
            y[..., 0] = 1
            y[..., -1] = 0
        else:
            with np.load(args.input, allow_pickle=False) as data:
                x, y = data["x"], data["y" if args.mode == "geneset" else "y_cells"]
        fn = module.score_ligand_matrix if args.mode == "geneset" else module.score_cells
        call = lambda: fn(x, y, backend="cpu", aupr_ties=True)
        shape = [*x.shape, *y.shape]
    timings, cpu_timings, result = [], [], None
    for _ in range(args.runs):
        result = None
        cpu_start = time.process_time()
        start = time.perf_counter()
        result = call()
        timings.append(time.perf_counter() - start)
        cpu_timings.append(time.process_time() - cpu_start)
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    report = dict(module=str(module_path.resolve()), source="synthetic" if args.synthetic else str(args.input or args.adjacency),
                  mode=args.mode, threads=args.threads, shape=shape, first_call_s=timings[0],
                  warm_median_s=statistics.median(timings[1:]) if len(timings) > 1 else None,
                  all_seconds=timings, all_cpu_seconds=cpu_timings, first_call_cpu_s=cpu_timings[0],
                  warm_median_cpu_s=statistics.median(cpu_timings[1:]) if len(cpu_timings) > 1 else None,
                  process_peak_rss_bytes=peak)
    if args.mode == "ppr":
        normalized, dangling = module._row_normalize(adj)
        v = seeds / np.where(seeds.sum(axis=0) == 0, 1, seeds.sum(axis=0))
        p = result["ppr"].T
        fixed = args.damping * (normalized.T @ p + v * (dangling @ p)) + (1 - args.damping) * v
        report["fixed_point_max_abs"] = float(np.max(np.abs(p - fixed)))
        report["row_sum_max_abs_error"] = float(np.max(np.abs(p.sum(axis=0) - 1)))
    print(json.dumps(report, indent=2))
    if args.save_result:
        args.save_result.parent.mkdir(parents=True, exist_ok=True)
        np.savez(args.save_result, **result)


if __name__ == "__main__":
    main()
