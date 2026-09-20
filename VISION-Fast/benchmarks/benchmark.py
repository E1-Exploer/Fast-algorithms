"""Small warmed benchmark, optionally against the actual upstream Rcpp source.

Input NPZ contract: scores (cells × signatures), indices (zero based, cells ×
neighbors), weights (same shape). The graph must already be fixed for both arms.
Without --input the workload is explicitly synthetic, NOT GSE131907.
"""

import argparse
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
from time import perf_counter

import numpy as np
import scipy
from scipy.stats import rankdata

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from visionfast import GearyGraph, geary_reference, weights_from_distances


def measure(function, repeats, inner):
    function()
    timings = []
    for _ in range(repeats):
        started = perf_counter()
        for _ in range(inner):
            function()
        timings.append((perf_counter() - started) / inner)
    return {"median_seconds": float(np.median(timings)), "all_seconds": timings}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path)
    parser.add_argument("--cells", type=int, default=800)
    parser.add_argument("--signatures", type=int, default=300)
    parser.add_argument("--neighbors", type=int, default=28)
    parser.add_argument("--block-size", type=int, default=64)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--inner", type=int, default=10)
    parser.add_argument("--rscript", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.input:
        with np.load(args.input) as data:
            scores, indices, weights = (data[key] for key in ("scores", "indices", "weights"))
        dataset = str(args.input.resolve())
    else:
        rng = np.random.default_rng(21)
        scores = rng.integers(0, 100, size=(args.cells, args.signatures)).astype(float)
        # A directed graph including occasional duplicate/self edges exercises
        # the edge-sum contract. This is not a claim to generate VISION's KNN.
        indices = rng.integers(0, args.cells, size=(args.cells, args.neighbors))
        weights = weights_from_distances(rng.uniform(0, 5, size=indices.shape))
        dataset = "synthetic, seed 21; not biological benchmark"
    graph = GearyGraph.from_neighbors(indices, weights)
    ranked = rankdata(scores, axis=0, method="average")
    fast_kernel = lambda: graph.geary_c(ranked, block_size=args.block_size)
    fast_full = lambda: graph.consistency(scores, block_size=args.block_size)
    reference = geary_reference(ranked, indices, weights)
    np.testing.assert_allclose(fast_kernel(), reference, rtol=1e-11, atol=1e-12, equal_nan=True)
    result = {
        "dataset": dataset,
        "upstream_commit": "0de1c08ec06100a6831684ba62ec4202772e7b90",
        "scope": "Geary C kernel and rank+kernel; excludes signature scoring, graph search, null p-values",
        "shape": {"cells": scores.shape[0], "signatures": scores.shape[1], "neighbors": indices.shape[1]},
        "block_size": args.block_size,
        "repeats": args.repeats,
        "inner": args.inner,
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
        "machine": platform.platform(),
        "optimized_kernel": measure(fast_kernel, args.repeats, args.inner),
        "optimized_rank_and_kernel": measure(fast_full, args.repeats, args.inner),
        "graph_prepare": measure(lambda: GearyGraph.from_neighbors(indices, weights), args.repeats, args.inner),
        "max_absolute_error_direct_formula": float(np.nanmax(np.abs(fast_kernel() - reference))),
        "memory_note": "No peak RSS claim. CSR and O(cells*block_size) temporary storage; upstream already uses a sparse graph.",
    }
    if args.rscript:
        package = Path(__file__).resolve().parents[1]
        with tempfile.TemporaryDirectory(prefix="vision-fast-") as temp:
            temp = Path(temp)
            np.savetxt(temp / "scores.tsv", scores, delimiter="\t", fmt="%.17g")
            np.savetxt(temp / "indices.tsv", indices + 1, delimiter="\t", fmt="%d")
            np.savetxt(temp / "weights.tsv", weights, delimiter="\t", fmt="%.17g")
            env = os.environ.copy()
            env["PATH"] = str(args.rscript.resolve().parent) + os.pathsep + env.get("PATH", "")
            subprocess.run([
                str(args.rscript.resolve()), str(package / "benchmarks" / "upstream.R"),
                str(temp), str(package / "vendor" / "Geary.cpp"),
                str(args.repeats), str(args.inner),
            ], check=True, env=env)
            official = np.loadtxt(temp / "official_c.tsv", ndmin=1)
            official_consistency = np.loadtxt(temp / "official_consistency.tsv", ndmin=1)
            np.testing.assert_allclose(fast_kernel(), official, rtol=1e-11, atol=1e-12, equal_nan=True)
            np.testing.assert_allclose(fast_full(), official_consistency, rtol=1e-11, atol=1e-12, equal_nan=True)
            times = np.loadtxt(temp / "official_times.tsv", skiprows=1, ndmin=2)
            for i, metric in enumerate(["kernel", "rank_and_kernel"]):
                median = float(np.median(times[:, i]))
                result["upstream_" + metric] = {"median_seconds": median, "all_seconds": times[:, i].tolist()}
                result[metric + "_speedup_vs_upstream"] = median / result["optimized_" + metric]["median_seconds"]
            result["max_absolute_error_upstream"] = float(np.nanmax(np.abs(fast_kernel() - official)))
            result["max_absolute_error_upstream_consistency"] = float(np.nanmax(np.abs(fast_full() - official_consistency)))
            result["upstream_session"] = (temp / "official_session.txt").read_text()
    encoded = json.dumps(result, indent=2, ensure_ascii=False)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(encoded + "\n")
    print(encoded)


if __name__ == "__main__":
    main()
