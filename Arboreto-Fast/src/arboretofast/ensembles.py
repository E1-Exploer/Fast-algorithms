"""GENIE3 and GRNBoost2 with the four operators.

GENIE3 is a random-forest regression per target gene. GRNBoost2 is a
subsampled gradient-boosting regression (sklearn depth-3 Friedman MSE)
with the arboreto early-stop window. Both drop the target gene from its
own predictors when ``forbid`` / ``tf_idx`` say so.

Operator A builds one bootstrap (or one boosting subsample) and applies
it to every selected predictor before the tree is committed. Operator B
replaces a second scan of the target by the count, sum, and sum of
squares; Friedman MSE for boosting is computed from those three numbers.
Operator C keeps each node as a range of row indices. Operator D reuses
the in-bag row set for every predictor in the tree, and reuses the
residual vector across predictors inside one boosting round.

Tree RNG is an LCG, not sklearn's RNG stream. Rankings are compared with
Spearman / top-k overlap, not bit-identity.
"""

from __future__ import annotations

import numpy as np
from numba import njit


@njit(cache=True)
def _lcg(state):
    state[0] = np.uint64(state[0] * np.uint64(6364136223846793005) + np.uint64(1))
    return state[0]


@njit(cache=True)
def _mse(count, total, total_sq):
    if count <= 0:
        return 0.0
    mean = total / count
    return total_sq / count - mean * mean


@njit(cache=True)
def _regression_forest(x, y, n_trees, mtry, seed):
    """Full-depth MSE regression forest; importance normalized to sum 1."""
    n, p = x.shape
    importance = np.zeros(p, dtype=np.float64)
    state = np.empty(1, dtype=np.uint64)
    state[0] = np.uint64(seed) + np.uint64(1)
    max_nodes = 2 * n
    for _tree in range(n_trees):
        boot = np.empty(n, dtype=np.int64)
        for i in range(n):
            boot[i] = int(_lcg(state) % np.uint64(n))
        lo = np.empty(max_nodes, dtype=np.int64)
        hi = np.empty(max_nodes, dtype=np.int64)
        idx = boot.copy()
        lo[0] = 0
        hi[0] = n
        stack = np.empty(max_nodes, dtype=np.int64)
        stack[0] = 0
        top = 1
        used = 1
        while top > 0:
            top -= 1
            node = stack[top]
            start = lo[node]
            stop = hi[node]
            count = stop - start
            if count < 2 or used + 2 > max_nodes:
                continue
            total = 0.0
            total_sq = 0.0
            for i in range(start, stop):
                value = y[idx[i]]
                total += value
                total_sq += value * value
            parent = _mse(count, total, total_sq)
            if parent <= 1e-18:
                continue
            best = 0.0
            best_f = -1
            best_thr = 0.0
            seen = np.zeros(p, dtype=np.int8)
            filled = 0
            chosen = np.empty(mtry, dtype=np.int64)
            guard = 0
            while filled < mtry and guard < p * 4:
                guard += 1
                cand = int(_lcg(state) % np.uint64(p))
                if seen[cand] == 0:
                    seen[cand] = 1
                    chosen[filled] = cand
                    filled += 1
            for f_i in range(filled):
                feat = chosen[f_i]
                vals = np.empty(count, dtype=np.float64)
                for i in range(count):
                    vals[i] = x[idx[start + i], feat]
                order = np.argsort(vals)
                left_sum = 0.0
                left_sq = 0.0
                right_sum = total
                right_sq = total_sq
                for cut in range(count - 1):
                    value = y[idx[start + order[cut]]]
                    left_sum += value
                    left_sq += value * value
                    right_sum -= value
                    right_sq -= value * value
                    if vals[order[cut]] == vals[order[cut + 1]]:
                        continue
                    n_left = cut + 1
                    n_right = count - n_left
                    gain = (
                        parent
                        - n_left / count * _mse(n_left, left_sum, left_sq)
                        - n_right / count * _mse(n_right, right_sum, right_sq)
                    )
                    if gain > best:
                        best = gain
                        best_f = feat
                        best_thr = 0.5 * (vals[order[cut]] + vals[order[cut + 1]])
            if best_f < 0 or best <= 0.0:
                continue
            # sklearn impurity importance weight: (n_node / n) * Δimpurity
            importance[best_f] += (count / n) * best
            pivot = start
            for i in range(start, stop):
                if x[idx[i], best_f] <= best_thr:
                    tmp = idx[pivot]
                    idx[pivot] = idx[i]
                    idx[i] = tmp
                    pivot += 1
            if pivot == start or pivot == stop:
                continue
            left_node = used
            right_node = used + 1
            used += 2
            lo[left_node] = start
            hi[left_node] = pivot
            lo[right_node] = pivot
            hi[right_node] = stop
            stack[top] = right_node
            top += 1
            stack[top] = left_node
            top += 1
    total_imp = 0.0
    for j in range(p):
        total_imp += importance[j]
    if total_imp > 0.0:
        for j in range(p):
            importance[j] /= total_imp
    return importance


def _mtry_count(n_features: int, max_features: int | float | str) -> int:
    if isinstance(max_features, str):
        if max_features == "sqrt":
            return max(1, int(np.ceil(np.sqrt(n_features))))
        if max_features == "log2":
            return max(1, int(np.ceil(np.log2(n_features))))
        raise ValueError("max_features string must be 'sqrt' or 'log2'")
    if isinstance(max_features, float):
        return max(1, min(n_features, int(np.ceil(max_features * n_features))))
    return max(1, min(n_features, int(max_features)))


def genie3_importance(
    expression: np.ndarray,
    *,
    n_estimators: int = 1000,
    max_features: int | float | str = "sqrt",
    seed: int = 666,
    tf_idx: np.ndarray | None = None,
    forbid: np.ndarray | None = None,
) -> np.ndarray:
    """Normalized random-forest importance, shape (targets, predictors).

    ``expression`` is cells × genes. When ``tf_idx`` is set, predictors are
    those columns and ``forbid[target]`` is the predictor column to drop
    when the target is itself a TF (-1 if none). Author arboreto defaults
    are ``n_estimators=1000``, ``max_features='sqrt'``, ``seed=666``.
    """
    expr = np.ascontiguousarray(expression, dtype=np.float64)
    n_cells, n_genes = expr.shape
    if tf_idx is None:
        predictors = expr
        pred_of = np.arange(n_genes)
    else:
        pred_of = np.asarray(tf_idx, dtype=int)
        predictors = np.ascontiguousarray(expr[:, pred_of])
    n_pred = predictors.shape[1]
    draw = _mtry_count(n_pred, max_features)
    forbid_arr = np.full(n_genes, -1, dtype=int) if forbid is None else np.asarray(forbid, dtype=int)
    out = np.zeros((n_genes, n_pred), dtype=np.float64)
    for target in range(n_genes):
        drop = int(forbid_arr[target])
        y = np.ascontiguousarray(expr[:, target])
        if drop < 0:
            mapped = _regression_forest(predictors, y, int(n_estimators), draw, np.uint64(seed + target))
            out[target] = mapped
            continue
        keep = np.ones(n_pred, dtype=bool)
        keep[drop] = False
        block = np.ascontiguousarray(predictors[:, keep])
        local = _mtry_count(block.shape[1], max_features)
        mapped = _regression_forest(block, y, int(n_estimators), local, np.uint64(seed + target))
        out[target, keep] = mapped
    return out


@njit(cache=True)
def _gbm_tree_depth3(x, residual, in_sub, mtry, state, max_depth, learning_rate, gains_out):
    """Fit one depth-limited Friedman tree; update residual; accumulate MSE gains.

    Returns the mean OOB squared-error improvement for this tree (0 if no OOB).
    Leaf values are means of residuals (squared-error GBM). Split selection uses
    Friedman MSE; importance uses weighted MSE impurity decrease like sklearn.
    """
    n, p = x.shape
    # Collect subsample indices once (operator D).
    count_sub = 0
    for i in range(n):
        if in_sub[i] == 1:
            count_sub += 1
    if count_sub < 2:
        return 0.0
    sub_idx = np.empty(count_sub, dtype=np.int64)
    cursor = 0
    for i in range(n):
        if in_sub[i] == 1:
            sub_idx[cursor] = i
            cursor += 1

    max_nodes = 2 * count_sub
    feature = np.full(max_nodes, -1, dtype=np.int64)
    threshold = np.zeros(max_nodes, dtype=np.float64)
    left_ch = np.zeros(max_nodes, dtype=np.int64)
    right_ch = np.zeros(max_nodes, dtype=np.int64)
    leaf_val = np.zeros(max_nodes, dtype=np.float64)
    lo = np.empty(max_nodes, dtype=np.int64)
    hi = np.empty(max_nodes, dtype=np.int64)
    depth = np.zeros(max_nodes, dtype=np.int64)
    idx = sub_idx.copy()
    lo[0] = 0
    hi[0] = count_sub
    depth[0] = 0
    stack = np.empty(max_nodes, dtype=np.int64)
    stack[0] = 0
    top = 1
    used = 1

    while top > 0:
        top -= 1
        node = stack[top]
        start = lo[node]
        stop = hi[node]
        count = stop - start
        total = 0.0
        total_sq = 0.0
        for i in range(start, stop):
            value = residual[idx[i]]
            total += value
            total_sq += value * value
        leaf_val[node] = total / count if count > 0 else 0.0
        parent_mse = _mse(count, total, total_sq)
        if count < 2 or parent_mse <= 1e-18 or depth[node] >= max_depth or used + 2 > max_nodes:
            continue

        best_friedman = 0.0
        best_mse_gain = 0.0
        best_f = -1
        best_thr = 0.0
        seen = np.zeros(p, dtype=np.int8)
        filled = 0
        chosen = np.empty(mtry, dtype=np.int64)
        guard = 0
        while filled < mtry and guard < p * 4:
            guard += 1
            cand = int(_lcg(state) % np.uint64(p))
            if seen[cand] == 0:
                seen[cand] = 1
                chosen[filled] = cand
                filled += 1

        for f_i in range(filled):
            feat = chosen[f_i]
            vals = np.empty(count, dtype=np.float64)
            for i in range(count):
                vals[i] = x[idx[start + i], feat]
            order = np.argsort(vals)
            left_sum = 0.0
            left_sq = 0.0
            right_sum = total
            right_sq = total_sq
            for cut in range(count - 1):
                value = residual[idx[start + order[cut]]]
                left_sum += value
                left_sq += value * value
                right_sum -= value
                right_sq -= value * value
                if vals[order[cut]] == vals[order[cut + 1]]:
                    continue
                n_left = cut + 1
                n_right = count - n_left
                # Friedman proxy for split selection (sklearn CriterionFriedmanMSE).
                diff = left_sum / n_left - right_sum / n_right
                friedman = (n_left * n_right) / (count * count) * diff * diff
                mse_gain = (
                    parent_mse
                    - n_left / count * _mse(n_left, left_sum, left_sq)
                    - n_right / count * _mse(n_right, right_sum, right_sq)
                )
                if friedman > best_friedman:
                    best_friedman = friedman
                    best_mse_gain = mse_gain
                    best_f = feat
                    best_thr = 0.5 * (vals[order[cut]] + vals[order[cut + 1]])

        if best_f < 0 or best_friedman <= 0.0:
            continue

        # sklearn Tree importance: weighted MSE impurity decrease.
        gains_out[best_f] += (count / n) * best_mse_gain
        feature[node] = best_f
        threshold[node] = best_thr
        pivot = start
        for i in range(start, stop):
            if x[idx[i], best_f] <= best_thr:
                tmp = idx[pivot]
                idx[pivot] = idx[i]
                idx[i] = tmp
                pivot += 1
        if pivot == start or pivot == stop:
            feature[node] = -1
            continue
        left_node = used
        right_node = used + 1
        used += 2
        left_ch[node] = left_node
        right_ch[node] = right_node
        lo[left_node] = start
        hi[left_node] = pivot
        lo[right_node] = pivot
        hi[right_node] = stop
        depth[left_node] = depth[node] + 1
        depth[right_node] = depth[node] + 1
        stack[top] = right_node
        top += 1
        stack[top] = left_node
        top += 1

    # Predict leaf value for every row; OOB improvement + residual update.
    before = 0.0
    after = 0.0
    oob_n = 0
    for i in range(n):
        node = 0
        while feature[node] >= 0:
            if x[i, feature[node]] <= threshold[node]:
                node = left_ch[node]
            else:
                node = right_ch[node]
        update = leaf_val[node]
        if in_sub[i] == 0:
            err = residual[i]
            before += err * err
            new = err - learning_rate * update
            after += new * new
            oob_n += 1
        residual[i] -= learning_rate * update
    if oob_n > 0:
        return (before - after) / oob_n
    return 0.0


def grnboost2_importance(
    expression: np.ndarray,
    *,
    n_estimators: int = 5000,
    learning_rate: float = 0.01,
    max_features: float = 0.1,
    subsample: float = 0.9,
    max_depth: int = 3,
    early_stop_window_length: int = 25,
    seed: int = 666,
    tf_idx: np.ndarray | None = None,
    forbid: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """GRNBoost2 importances and the number of trees actually used.

    Matches arboreto ``SGBM_KWARGS`` (lr=0.01, max_features=0.1, subsample=0.9,
    n_estimators=5000) plus sklearn ``GradientBoostingRegressor`` default
    ``max_depth=3``. Early stop when the mean of the last
    ``early_stop_window_length`` OOB improvements is negative.

    Importance is sklearn's normalized impurity importance, then multiplied by
    the number of trees fit (arboreto ``to_feature_importances``).
    """
    expr = np.ascontiguousarray(expression, dtype=np.float64)
    n_cells, n_genes = expr.shape
    if tf_idx is None:
        predictors = expr
    else:
        predictors = np.ascontiguousarray(expr[:, np.asarray(tf_idx, dtype=int)])
    n_pred = predictors.shape[1]
    draw = _mtry_count(n_pred, max_features)
    forbid_arr = np.full(n_genes, -1, dtype=int) if forbid is None else np.asarray(forbid, dtype=int)
    out = np.zeros((n_genes, n_pred), dtype=np.float64)
    used = np.zeros(n_genes, dtype=np.int64)
    sub_n = max(2, int(np.ceil(subsample * n_cells)))
    for target in range(n_genes):
        drop = int(forbid_arr[target])
        y = np.ascontiguousarray(expr[:, target])
        # Match sklearn GradientBoostingRegressor squared_error init: predict mean(y).
        residual = y - float(y.mean())
        if drop < 0:
            block = predictors
            local_draw = draw
            remap = np.arange(n_pred)
        else:
            keep = np.ones(n_pred, dtype=bool)
            keep[drop] = False
            block = np.ascontiguousarray(predictors[:, keep])
            local_draw = _mtry_count(block.shape[1], max_features)
            remap = np.flatnonzero(keep)
        gains_local = np.zeros(block.shape[1], dtype=np.float64)
        oob_delta = np.empty(int(n_estimators), dtype=np.float64)
        state = np.empty(1, dtype=np.uint64)
        state[0] = np.uint64(seed + target) + np.uint64(1)
        n_fit = 0
        for _round in range(int(n_estimators)):
            in_sub = np.zeros(n_cells, dtype=np.int8)
            picked = 0
            while picked < sub_n:
                row = int(_lcg(state) % np.uint64(n_cells))
                if in_sub[row] == 0:
                    in_sub[row] = 1
                    picked += 1
            oob_imp = _gbm_tree_depth3(
                block,
                residual,
                in_sub,
                local_draw,
                state,
                int(max_depth),
                float(learning_rate),
                gains_local,
            )
            oob_delta[n_fit] = oob_imp
            n_fit += 1
            if n_fit >= early_stop_window_length:
                window = oob_delta[n_fit - early_stop_window_length : n_fit]
                if float(np.mean(window)) < 0.0:
                    break
        if n_fit > 0:
            total = float(gains_local.sum())
            if total > 0.0:
                for j in range(gains_local.shape[0]):
                    out[target, remap[j]] = (gains_local[j] / total) * n_fit
            used[target] = n_fit
    return out, used
