"""Reproducible pcNet backend comparison."""

from __future__ import annotations

import argparse
import time

import numpy as np

from sctenifoldfast import (
    cuda_available,
    cuda_device_info,
    pcr_coefficients_direct,
    pcr_coefficients_gpu,
    pcr_coefficients_loo,
    pcr_coefficients_secular,
    standardize_like_r,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--genes", type=int, default=400)
    parser.add_argument("--cells", type=int, default=200)
    parser.add_argument("--comp", type=int, default=3)
    parser.add_argument("--seed", type=int, default=7)
    args = parser.parse_args()

    rng = np.random.default_rng(args.seed)
    counts = rng.poisson(2.0, size=(args.genes, args.cells)).astype(np.float64) + 0.1
    X = standardize_like_r(counts)

    rows = []
    t0 = time.perf_counter()
    reference = pcr_coefficients_direct(X, args.comp)
    rows.append(("direct_full_svd", time.perf_counter() - t0, 0.0))

    t0 = time.perf_counter()
    leave_one = pcr_coefficients_loo(X, args.comp)
    rows.append(
        (
            "loo_eigh",
            time.perf_counter() - t0,
            float(np.max(np.abs(leave_one - reference))),
        )
    )

    t0 = time.perf_counter()
    secular = pcr_coefficients_secular(X, args.comp)
    rows.append(
        (
            "secular",
            time.perf_counter() - t0,
            float(np.max(np.abs(secular - reference))),
        )
    )

    if cuda_available():
        import torch

        torch.cuda.synchronize()
        t0 = time.perf_counter()
        gpu = pcr_coefficients_gpu(X, args.comp)
        torch.cuda.synchronize()
        rows.append(
            (
                "gpu_loo",
                time.perf_counter() - t0,
                float(np.max(np.abs(gpu - reference))),
            )
        )

    print({"shape": (args.genes, args.cells), "device": cuda_device_info()})
    for name, seconds, err in rows:
        print(
            {
                "backend": name,
                "seconds": seconds,
                "speedup_vs_direct": rows[0][1] / seconds,
                "max_abs_error": err,
            }
        )


if __name__ == "__main__":
    main()
