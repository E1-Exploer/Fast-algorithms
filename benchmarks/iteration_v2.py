"""Exact shared-plan batched versus scalar stump benchmark."""

from __future__ import annotations

import statistics
import time

import numpy as np

from arboretofast import batched_stump_importance, make_stump_plan


def scalar_plan_reference(x, y, plan):
    n, p = x.shape
    out = np.zeros((y.shape[1], p), dtype=np.float64)
    for target in range(y.shape[1]):
        parent = np.var(y[:, target])
        for features, thresholds in zip(plan.features, plan.thresholds):
            best_decrease = -np.inf
            best_feature = -1
            for feature, threshold in zip(features, thresholds):
                left = x[:, feature] <= threshold
                n_left = int(left.sum())
                if n_left == 0 or n_left == n:
                    continue
                decrease = (
                    parent
                    - (n_left / n) * np.var(y[left, target])
                    - ((n - n_left) / n) * np.var(y[~left, target])
                )
                if decrease > best_decrease:
                    best_decrease = decrease
                    best_feature = int(feature)
            if best_decrease > 0.0:
                out[target, best_feature] += best_decrease
        total = out[target].sum()
        if total > 0.0:
            out[target] /= total
    return out


def timed(function, runs=3):
    function()
    values = []
    for _ in range(runs):
        start = time.perf_counter()
        function()
        values.append(time.perf_counter() - start)
    return values, statistics.median(values)


def main():
    rng = np.random.default_rng(21)
    n, p, n_targets, n_trees = 200, 25, 60, 80
    x = rng.normal(size=(n, p))
    y = rng.normal(size=(n, n_targets)) + x[:, :1]
    plan = make_stump_plan(
        x, n_estimators=n_trees, max_features="sqrt", seed=1
    )
    batched = batched_stump_importance(x, y, plan=plan)
    scalar = scalar_plan_reference(x, y, plan)
    error = float(np.max(np.abs(batched - scalar)))
    batched_runs, batched_median = timed(
        lambda: batched_stump_importance(x, y, plan=plan)
    )
    scalar_runs, scalar_median = timed(
        lambda: scalar_plan_reference(x, y, plan)
    )
    print("shape", n, p, n_targets, n_trees)
    print("max_abs", error)
    print("batched", batched_runs, "median", batched_median)
    print("scalar", scalar_runs, "median", scalar_median)
    print("speedup", scalar_median / batched_median)


if __name__ == "__main__":
    main()
