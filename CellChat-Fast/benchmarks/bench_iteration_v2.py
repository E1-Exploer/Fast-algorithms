"""Reproducible v1 full-cube versus v2 chunked bootstrap benchmark."""

from __future__ import annotations

import argparse
import os
import statistics
import time

_n = str(os.cpu_count() or 1)
for _k in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[_k] = _n

import numpy as np

from cellchatfast import bootstrap_pvalues, communication_prob, hill


def bootstrap_v1(ligand, receptor, ligand_boot, receptor_boot):
    """Frozen CellChat-Fast 0.2.0 implementation."""
    observed = communication_prob(ligand, receptor)
    product = ligand_boot[..., :, None] * receptor_boot[..., None, :]
    boot_p = hill(product)
    n_reject = np.sum(boot_p - observed > 0.0, axis=0)
    pval = np.where(observed == 0.0, 1.0, n_reject / float(boot_p.shape[0]))
    return observed, pval


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--implementation", choices=("both", "v1", "v2"), default="both")
    parser.add_argument("--runs", type=int, default=3)
    parser.add_argument("--boot", type=int, default=100)
    parser.add_argument("--lr", type=int, default=500)
    parser.add_argument("--clusters", type=int, default=20)
    args = parser.parse_args()

    rng = np.random.default_rng(21)
    shape = (args.lr, args.clusters)
    ligand = rng.random(shape)
    receptor = rng.random(shape)
    ligand_boot = rng.random((args.boot, *shape))
    receptor_boot = rng.random((args.boot, *shape))
    implementations = []
    if args.implementation in {"both", "v1"}:
        implementations.append(("v1_full_cube", bootstrap_v1))
    if args.implementation in {"both", "v2"}:
        implementations.append(("v2_chunked", bootstrap_pvalues))

    outputs = {}
    for name, function in implementations:
        function(ligand, receptor, ligand_boot, receptor_boot)
        timings = []
        for _ in range(args.runs):
            start = time.perf_counter()
            outputs[name] = function(ligand, receptor, ligand_boot, receptor_boot)
            timings.append(time.perf_counter() - start)
        print(f"{name}: runs={timings}; median={statistics.median(timings):.9f}s")
    if len(outputs) == 2:
        print(
            "max_abs:",
            max(
                float(np.max(np.abs(a - b)))
                for a, b in zip(outputs["v1_full_cube"], outputs["v2_chunked"])
            ),
        )


if __name__ == "__main__":
    main()
