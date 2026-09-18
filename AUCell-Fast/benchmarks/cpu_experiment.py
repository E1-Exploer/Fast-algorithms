"""Opt-in CPU experiment; one implementation per process for honest peak RSS."""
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--module-path", type=Path, default=Path(__file__).resolve().parents[1] / "src/aucellfast/auc.py")
    parser.add_argument("--mode", choices=["rank", "auc", "end-to-end"], default="auc")
    parser.add_argument("--input", type=Path, help="NPZ with expression, indices, offsets, weights; auc mode may supply ranks")
    parser.add_argument("--synthetic", action="store_true", help="Explicit synthetic workload, never an official-data comparison")
    parser.add_argument("--cells", type=int, default=128)
    parser.add_argument("--genes", type=int, default=1000)
    parser.add_argument("--regulons", type=int, default=40)
    parser.add_argument("--members", type=int, default=20)
    parser.add_argument("--long-members", type=int, default=0, help="Length of the first signature; others use --members")
    parser.add_argument("--backend", choices=["numpy", "numba", "auto"], default="numpy")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--runs", type=int, default=4, help="First call and subsequent warm calls")
    parser.add_argument("--seed", type=int, default=41)
    parser.add_argument("--auc-threshold", type=float, default=.05)
    parser.add_argument("--save-result", type=Path, help="NPZ: full AUC and up to 32 rank rows for later comparison")
    args = parser.parse_args()
    if args.runs < 1 or bool(args.input) == args.synthetic:
        parser.error("choose exactly one of --input and --synthetic; --runs must be positive")
    spec = importlib.util.spec_from_file_location("aucell_experiment_impl", args.module_path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    if args.synthetic:
        rng = np.random.default_rng(args.seed)
        expression = rng.integers(0, 16, (args.cells, args.genes), dtype=np.int16)
        gene_indices = [rng.choice(args.genes, size=args.long_members if i == 0 and args.long_members else args.members, replace=False)
                        for i in range(args.regulons)]
        weights = [rng.random(len(g)) + .1 for g in gene_indices]
        ranks = None
    else:
        with np.load(args.input, allow_pickle=False) as data:
            expression = data["expression"] if "expression" in data else None
            ranks = data["ranks"] if "ranks" in data else None
            offsets, indices, packed_weights = data["offsets"], data["indices"], data["weights"]
            gene_indices = [indices[a:b] for a, b in zip(offsets[:-1], offsets[1:])]
            weights = [packed_weights[a:b] for a, b in zip(offsets[:-1], offsets[1:])]
    if args.mode == "auc" and ranks is None:
        ranks = module.rank_expression(expression, seed=args.seed, n_jobs=args.threads)
    if args.mode != "auc" and expression is None:
        parser.error("rank/end-to-end mode requires expression")
    common = dict(auc_threshold=args.auc_threshold, backend=args.backend, n_jobs=args.threads)
    timings, cpu_timings = [], []
    result = None
    for _ in range(args.runs):
        result = None
        cpu_start = time.process_time()
        start = time.perf_counter()
        if args.mode == "rank":
            result = module.rank_expression(expression, seed=args.seed, n_jobs=args.threads)
        elif args.mode == "auc":
            result = module.aucell_from_ranks(ranks, gene_indices, weights, **common)
        else:
            result = module.aucell(expression, gene_indices, weights, seed=args.seed, **common)
        timings.append(time.perf_counter() - start)
        cpu_timings.append(time.process_time() - cpu_start)
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    print(json.dumps(dict(module=str(args.module_path.resolve()), source=str(args.input) if args.input else "synthetic",
                          mode=args.mode, backend=args.backend, threads=args.threads, first_call_s=timings[0],
                          warm_median_s=statistics.median(timings[1:]) if len(timings) > 1 else None,
                          all_seconds=timings, all_cpu_seconds=cpu_timings,
                          first_call_cpu_s=cpu_timings[0],
                          warm_median_cpu_s=statistics.median(cpu_timings[1:]) if len(cpu_timings) > 1 else None,
                          process_peak_rss_bytes=peak,
                          shape=list((ranks if expression is None else expression).shape),
                          regulons=len(gene_indices), total_members=sum(map(len, gene_indices))), indent=2))
    if args.save_result:
        args.save_result.parent.mkdir(parents=True, exist_ok=True)
        if args.mode == "rank":
            payload = {"ranks_sample": result[:32]}
        elif args.mode == "auc":
            payload = {"auc": result}
        else:
            payload = {"ranks_sample": result[0][:32], "auc": result[1]}
        np.savez(args.save_result, **payload)


if __name__ == "__main__":
    main()
