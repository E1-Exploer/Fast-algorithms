"""Frozen scalar reference functions retained from the first GSE131907 run.

The original np.var scalar is the sole accuracy reference. The sum/sumsq
scalar is diagnostic only. Function bodies are copied unchanged from the
first-run source snapshot; neither imports the optimized production kernel.
Self-feature exclusion is the existing shared-plan forbid rule.
"""
from __future__ import annotations

import numpy as np


def scalar_variance_reference(x, y, plan, forbid=None):
    """Original scalar np.var reference, retained to expose rounding ties."""
    n, p = x.shape
    if forbid is None:
        forbid = np.full(y.shape[1], -1, dtype=int)
    else:
        forbid = np.asarray(forbid, dtype=int)
        if forbid.shape != (y.shape[1],):
            raise ValueError("forbid must have shape (n_targets,)")
    usable = x.max(axis=0) > x.min(axis=0)
    out = np.zeros((y.shape[1], p), dtype=np.float64)
    for target in range(y.shape[1]):
        parent = np.var(y[:, target])
        for features, thresholds in zip(plan.features, plan.thresholds):
            best_decrease = -np.inf
            best_feature = -1
            for feature, threshold in zip(features, thresholds):
                if not usable[feature] or feature == forbid[target]:
                    continue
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


def scalar_plan_reference(x, y, plan, forbid=None):
    """Scalar stump loops using Fast's sum/sumsq MSE arithmetic definition.

    This is not GENIE3 or GRNBoost2. The original ``np.var`` reference above
    is mathematically equivalent but can choose a different feature when
    complementary partitions tie within rounding error. Both references
    must be reported in validation, along with the frozen Fast baseline.
    """
    n, p = x.shape
    if forbid is None:
        forbid = np.full(y.shape[1], -1, dtype=int)
    else:
        forbid = np.asarray(forbid, dtype=int)
        if forbid.shape != (y.shape[1],):
            raise ValueError("forbid must have shape (n_targets,)")
    usable = x.max(axis=0) > x.min(axis=0)
    total = y.sum(axis=0)
    total_squared = np.einsum("ij,ij->j", y, y)
    parent = total_squared / float(n) - (total / float(n)) ** 2
    out = np.zeros((y.shape[1], p), dtype=np.float64)
    for target in range(y.shape[1]):
        response = y[:, target]
        squared_response = response * response
        for features, thresholds in zip(plan.features, plan.thresholds):
            best_decrease = -np.inf
            best_feature = -1
            for feature, threshold in zip(features, thresholds):
                if not usable[feature] or feature == forbid[target]:
                    continue
                left = x[:, feature] <= threshold
                n_left = float(left.sum())
                n_right = float(n) - n_left
                if n_left == 0 or n_right == 0:
                    continue
                left_sum = left @ response
                left_squared_sum = left @ squared_response
                right_sum = total[target] - left_sum
                right_squared_sum = total_squared[target] - left_squared_sum
                impurity_left = left_squared_sum / n_left - (left_sum / n_left) ** 2
                impurity_right = right_squared_sum / n_right - (right_sum / n_right) ** 2
                decrease = (
                    parent[target]
                    - (n_left / float(n)) * impurity_left
                    - (n_right / float(n)) * impurity_right
                )
                if decrease > best_decrease:
                    best_decrease = decrease
                    best_feature = int(feature)
            if best_decrease > 0.0:
                out[target, best_feature] += best_decrease
        row_sum = out[target].sum()
        if row_sum > 0:
            out[target] /= row_sum
    return out
