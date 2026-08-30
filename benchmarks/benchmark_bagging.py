"""Reproducible sklearn versus CellOracle-Fast benchmark."""

from __future__ import annotations

import argparse
import statistics
import time

import numpy as np
import pandas as pd
from scipy.stats import ttest_1samp

from celloraclefast import (
    bagging_ridge_cpu,
    bagging_ridge_gpu_many,
    cuda_device_info,
    generate_bagging_schedule,
    stats_from_coefficients,
)


def stats_v1(coefficients: pd.DataFrame) -> pd.DataFrame:
    """Frozen 0.1.0 pandas/SciPy column-loop summary."""
    mean = coefficients.mean()
    pvalue = coefficients.apply(lambda x: ttest_1samp(x.dropna(), 0)[1])
    neg_log_p = -np.log10(pvalue.fillna(1))
    result = pd.concat([mean, mean.abs(), pvalue, neg_log_p], axis=1, sort=False)
    result.columns = ["coef_mean", "coef_abs", "p", "-logp"]
    return result


def timed(function, repeats: int = 3) -> tuple[list[float], object]:
    times = []
    result = None
    for _ in range(repeats):
        started = time.perf_counter()
        result = function()
        times.append(time.perf_counter() - started)
    return times, result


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

    cpu_times, reference = timed(
        lambda: [
            bagging_ridge_cpu(X, y, n_estimators=args.bags, n_jobs=-1)
            for X, y in zip(matrices, responses, strict=True)
        ]
    )
    cpu_seconds = statistics.median(cpu_times)

    schedule_times, schedule = timed(
        lambda: generate_bagging_schedule(
            args.cells, args.predictors, args.bags
        )
    )
    schedule_seconds = statistics.median(schedule_times)

    import torch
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

    warm_gpu_times = []
    observed = None
    for _ in range(3):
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
        warm_gpu_times.append(time.perf_counter() - started)
    warm_gpu_seconds = statistics.median(warm_gpu_times)
    first_total_seconds = schedule_seconds + first_gpu_seconds

    old_stats_times, old_stats = timed(
        lambda: [stats_v1(frame) for frame in observed]
    )
    new_stats_times, new_stats = timed(
        lambda: [stats_from_coefficients(frame) for frame in observed]
    )
    old_stats_seconds = statistics.median(old_stats_times)
    new_stats_seconds = statistics.median(new_stats_times)
    old_pipeline_seconds = warm_gpu_seconds + old_stats_seconds
    new_pipeline_seconds = warm_gpu_seconds + new_stats_seconds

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
            "cpu_runs": cpu_times,
            "cpu_seconds": cpu_seconds,
            "schedule_runs": schedule_times,
            "schedule_seconds": schedule_seconds,
            "first_gpu_seconds": first_gpu_seconds,
            "first_total_seconds": first_total_seconds,
            "first_run_speedup": cpu_seconds / first_total_seconds,
            "warm_gpu_runs": warm_gpu_times,
            "warm_gpu_seconds": warm_gpu_seconds,
            "warm_speedup": cpu_seconds / warm_gpu_seconds,
            "v1_stats_runs": old_stats_times,
            "v1_stats_seconds": old_stats_seconds,
            "v2_stats_runs": new_stats_times,
            "v2_stats_seconds": new_stats_seconds,
            "stats_speedup": old_stats_seconds / new_stats_seconds,
            "v1_gpu_stats_seconds": old_pipeline_seconds,
            "v2_gpu_stats_seconds": new_pipeline_seconds,
            "end_to_end_v1_to_v2": old_pipeline_seconds / new_pipeline_seconds,
            "max_abs_coefficient_difference": max_coef,
            "max_abs_pvalue_difference": max_p,
            "max_abs_v1_v2_pvalue_difference": max(
                float(np.nanmax(np.abs(left["p"] - right["p"])))
                for left, right in zip(old_stats, new_stats, strict=True)
            ),
            "max_abs_v1_v2_summary_difference": max(
                float(np.nanmax(np.abs(left.to_numpy() - right.to_numpy())))
                for left, right in zip(old_stats, new_stats, strict=True)
            ),
        }
    )


if __name__ == "__main__":
    main()
