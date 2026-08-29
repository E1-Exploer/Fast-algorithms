"""Reproducible sklearn versus CellOracle-Fast benchmark."""

from __future__ import annotations

import argparse
import time

import numpy as np

from celloraclefast import (
    bagging_ridge_cpu,
    bagging_ridge_gpu_many,
    cuda_device_info,
    generate_bagging_schedule,
    stats_from_coefficients,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--targets", type=int, default=16)
    parser.add_argument("--cells", type=int, default=1000)
    parser.add_argument("--predictors", type=int, default=50)
    parser.add_argument("--bags", type=int, default=200)
    parser.add_argument("--seed", type=int, default=21)
    parser.add_argument("--bag-batch-size", type=int, default=16)
    parser.add_argument("--target-batch-size", type=int, default=8)
    args = parser.parse_args()

    rng = np.random.RandomState(args.seed)
    matrices = [
        rng.normal(size=(args.cells, args.predictors)).astype(np.float32)
        for _ in range(args.targets)
    ]
    responses = [
        rng.normal(size=args.cells).astype(np.float32) for _ in range(args.targets)
    ]

    started = time.perf_counter()
    reference = [
        bagging_ridge_cpu(X, y, n_estimators=args.bags, n_jobs=-1)
        for X, y in zip(matrices, responses, strict=True)
    ]
    cpu_seconds = time.perf_counter() - started

    import torch

    started = time.perf_counter()
    schedule = generate_bagging_schedule(args.cells, args.predictors, args.bags)
    schedule_seconds = time.perf_counter() - started

    torch.cuda.synchronize()
    started = time.perf_counter()
    observed = bagging_ridge_gpu_many(
        matrices,
        responses,
        n_estimators=args.bags,
        bag_batch_size=args.bag_batch_size,
        target_batch_size=args.target_batch_size,
        schedule=schedule,
    )
    torch.cuda.synchronize()
    first_gpu_seconds = time.perf_counter() - started

    torch.cuda.synchronize()
    started = time.perf_counter()
    bagging_ridge_gpu_many(
        matrices,
        responses,
        n_estimators=args.bags,
        bag_batch_size=args.bag_batch_size,
        target_batch_size=args.target_batch_size,
        schedule=schedule,
    )
    torch.cuda.synchronize()
    warm_gpu_seconds = time.perf_counter() - started
    first_total_seconds = schedule_seconds + first_gpu_seconds

    max_coef = max(
        float(np.nanmax(np.abs(left.to_numpy() - right.to_numpy())))
        for left, right in zip(reference, observed, strict=True)
    )
    max_p = max(
        float(
            np.nanmax(
                np.abs(
                    stats_from_coefficients(left)["p"].to_numpy()
                    - stats_from_coefficients(right)["p"].to_numpy()
                )
            )
        )
        for left, right in zip(reference, observed, strict=True)
    )
    print(cuda_device_info())
    print(
        {
            "targets": args.targets,
            "cells": args.cells,
            "predictors": args.predictors,
            "bags": args.bags,
            "cpu_seconds": cpu_seconds,
            "schedule_seconds": schedule_seconds,
            "first_gpu_seconds": first_gpu_seconds,
            "first_total_seconds": first_total_seconds,
            "first_run_speedup": cpu_seconds / first_total_seconds,
            "warm_gpu_seconds": warm_gpu_seconds,
            "warm_speedup": cpu_seconds / warm_gpu_seconds,
            "max_abs_coefficient_difference": max_coef,
            "max_abs_pvalue_difference": max_p,
        }
    )


if __name__ == "__main__":
    main()
