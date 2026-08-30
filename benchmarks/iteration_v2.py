"""Frozen-v1 versus memory-bounded WGCNA TOM benchmark."""

from __future__ import annotations

import argparse
import statistics
import time

import numpy as np

from wgcnafast import tom_similarity


def tom_v1_unsigned(adj: np.ndarray) -> np.ndarray:
    """Frozen 0.1.0 default unsigned/min implementation."""
    adjacency = np.array(adj, dtype=np.float64, copy=True, order="C")
    adjacency[np.isnan(adjacency)] = 0.0
    np.fill_diagonal(adjacency, 1.0)
    connectivity = np.abs(adjacency).sum(axis=0)
    gram = adjacency @ adjacency.T
    denom_base = np.minimum.outer(connectivity, connectivity)
    denom = denom_base - adjacency
    tom = np.divide(
        gram - adjacency,
        denom,
        out=np.zeros_like(gram),
        where=denom != 0.0,
    )
    np.fill_diagonal(tom, 1.0)
    return tom


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--size", type=int, default=4000)
    parser.add_argument("--runs", type=int, default=5)
    parser.add_argument("--implementation", choices=("both", "v1", "v2"), default="both")
    args = parser.parse_args()
    rng = np.random.default_rng(21)
    adjacency = rng.random((args.size, args.size))
    adjacency = 0.5 * (adjacency + adjacency.T)
    np.fill_diagonal(adjacency, 1.0)

    functions = []
    if args.implementation in {"both", "v1"}:
        functions.append(("v1", tom_v1_unsigned))
    if args.implementation in {"both", "v2"}:
        functions.append(("v2", tom_similarity))
    outputs = {}
    for name, function in functions:
        function(adjacency)
        timings = []
        for _ in range(args.runs):
            start = time.perf_counter()
            outputs[name] = function(adjacency)
            timings.append(time.perf_counter() - start)
        print(f"{name}: runs={timings}; median={statistics.median(timings):.9f}s")
    if len(outputs) == 2:
        print("max_abs", float(np.max(np.abs(outputs["v1"] - outputs["v2"]))))
        print("identical", np.array_equal(outputs["v1"], outputs["v2"]))


if __name__ == "__main__":
    main()
