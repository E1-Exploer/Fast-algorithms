"""Multi-ligand random forest (nichenetr ``single=FALSE``).

``get_multi_ligand_rf_importances`` fits one classification forest whose
features are ligand columns and whose labels are the observed response.
``mtry`` in that API is an exponent: the forest draws
``ceil(n_ligands ** (1/mtry))`` ligands at each split (2 means sqrt).

Operator A evaluates every candidate ligand at the current node before
the split is committed. Operator B keeps class counts and updates the
Gini decrease from those counts. Operator C restricts each node to an
index range instead of copying the ligand matrix. Operator D reuses the
bootstrap index buffer, class-count scratch, and OOB permutation buffers
for every tree. Mean decrease in accuracy permutes one ligand at a time
on the out-of-bag rows for ligands that appear in the tree (unused
ligands contribute 0 that round, matching randomForest).

Tree RNG is an LCG, not R's randomForest RNG. Rankings are compared with
Spearman / top-feature agreement, not bit-identity.
"""

from __future__ import annotations

import numpy as np
from numba import njit


@njit(cache=True)
def _lcg(state):
    state[0] = np.uint64(state[0] * np.uint64(6364136223846793005) + np.uint64(1))
    return state[0]


@njit(cache=True)
def _gini(counts, total):
    if total <= 0:
        return 0.0
    acc = 0.0
    for c in range(counts.shape[0]):
        p = counts[c] / total
        acc += p * p
    return 1.0 - acc


@njit(cache=True)
def _predict_one(xrow, feature, threshold, left, right, pred):
    node = 0
    while feature[node] >= 0:
        if xrow[feature[node]] <= threshold[node]:
            node = left[node]
        else:
            node = right[node]
    return pred[node]


@njit(cache=True)
def _forest(x, y, n_trees, mtry, seed, max_depth):
    n, p = x.shape
    n_classes = 0
    for i in range(n):
        if y[i] + 1 > n_classes:
            n_classes = y[i] + 1
    max_nodes = 2 * n
    gini_sum = np.zeros(p, dtype=np.float64)
    acc_sum = np.zeros(p, dtype=np.float64)
    state = np.empty(1, dtype=np.uint64)
    state[0] = np.uint64(seed) + np.uint64(1)

    # Operator D: reused scratch across trees.
    boot = np.empty(n, dtype=np.int64)
    in_bag = np.empty(n, dtype=np.int8)
    feature = np.empty(max_nodes, dtype=np.int64)
    threshold = np.empty(max_nodes, dtype=np.float64)
    left = np.empty(max_nodes, dtype=np.int64)
    right = np.empty(max_nodes, dtype=np.int64)
    pred = np.empty(max_nodes, dtype=np.int64)
    lo = np.empty(max_nodes, dtype=np.int64)
    hi = np.empty(max_nodes, dtype=np.int64)
    depth = np.empty(max_nodes, dtype=np.int64)
    idx = np.empty(n, dtype=np.int64)
    stack = np.empty(max_nodes, dtype=np.int64)
    parent_counts = np.empty(n_classes, dtype=np.int64)
    left_counts = np.empty(n_classes, dtype=np.int64)
    right_counts = np.empty(n_classes, dtype=np.int64)
    chosen = np.empty(mtry, dtype=np.int64)
    seen = np.empty(p, dtype=np.int8)
    used_feat = np.empty(max_nodes, dtype=np.int64)
    oob_idx = np.empty(n, dtype=np.int64)
    base_pred = np.empty(n, dtype=np.int64)
    saved = np.empty(n, dtype=np.float64)
    perm = np.empty(n, dtype=np.int64)
    vals = np.empty(n, dtype=np.float64)
    order = np.empty(n, dtype=np.int64)

    for _tree in range(n_trees):
        for i in range(n):
            in_bag[i] = 0
        for i in range(n):
            draw = int(_lcg(state) % np.uint64(n))
            boot[i] = draw
            in_bag[draw] = 1
        for i in range(max_nodes):
            feature[i] = -1
        for i in range(n):
            idx[i] = boot[i]
        lo[0] = 0
        hi[0] = n
        depth[0] = 0
        stack[0] = 0
        top = 1
        used = 1
        n_used_feat = 0
        while top > 0:
            top -= 1
            node = stack[top]
            start = lo[node]
            stop = hi[node]
            count = stop - start
            for c in range(n_classes):
                parent_counts[c] = 0
            for i in range(start, stop):
                parent_counts[y[idx[i]]] += 1
            majority = 0
            for c in range(1, n_classes):
                if parent_counts[c] > parent_counts[majority]:
                    majority = c
            pred[node] = majority
            pure = parent_counts[majority] == count
            if pure or count < 2 or (max_depth > 0 and depth[node] >= max_depth) or used + 2 > max_nodes:
                continue
            parent_gini = _gini(parent_counts, count)
            best = 0.0
            best_f = -1
            best_thr = 0.0
            for j in range(p):
                seen[j] = 0
            filled = 0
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
                for i in range(count):
                    vals[i] = x[idx[start + i], feat]
                # numba argsort on a view of the first `count` entries
                for i in range(count):
                    order[i] = i
                # insertion sort for small nodes; argsort for larger
                if count <= 64:
                    for a in range(1, count):
                        key_i = order[a]
                        key = vals[key_i]
                        b = a - 1
                        while b >= 0 and vals[order[b]] > key:
                            order[b + 1] = order[b]
                            b -= 1
                        order[b + 1] = key_i
                else:
                    tmp = np.empty(count, dtype=np.float64)
                    for i in range(count):
                        tmp[i] = vals[i]
                    ranked = np.argsort(tmp)
                    for i in range(count):
                        order[i] = ranked[i]
                for c in range(n_classes):
                    left_counts[c] = 0
                    right_counts[c] = parent_counts[c]
                for cut in range(count - 1):
                    cls = y[idx[start + order[cut]]]
                    left_counts[cls] += 1
                    right_counts[cls] -= 1
                    if vals[order[cut]] == vals[order[cut + 1]]:
                        continue
                    n_left = cut + 1
                    n_right = count - n_left
                    gain = (
                        parent_gini
                        - n_left / count * _gini(left_counts, n_left)
                        - n_right / count * _gini(right_counts, n_right)
                    )
                    if gain > best:
                        best = gain
                        best_f = feat
                        best_thr = 0.5 * (vals[order[cut]] + vals[order[cut + 1]])
            if best_f < 0 or best <= 0.0:
                continue
            # randomForest MeanDecreaseGini is n_node * ΔGini, averaged over trees.
            gini_sum[best_f] += count * best
            feature[node] = best_f
            threshold[node] = best_thr
            used_feat[n_used_feat] = best_f
            n_used_feat += 1
            pivot = start
            for i in range(start, stop):
                if x[idx[i], best_f] <= best_thr:
                    tmp = idx[pivot]
                    idx[pivot] = idx[i]
                    idx[i] = tmp
                    pivot += 1
            if pivot == start or pivot == stop:
                feature[node] = -1
                n_used_feat -= 1
                continue
            left_node = used
            right_node = used + 1
            used += 2
            left[node] = left_node
            right[node] = right_node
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

        # Unique features used in this tree (operator D MDA buffers).
        for j in range(p):
            seen[j] = 0
        n_unique = 0
        for u in range(n_used_feat):
            f = used_feat[u]
            if seen[f] == 0:
                seen[f] = 1
                used_feat[n_unique] = f
                n_unique += 1

        oob_n = 0
        for i in range(n):
            if in_bag[i] == 0:
                oob_idx[oob_n] = i
                oob_n += 1
        if oob_n == 0 or n_unique == 0:
            continue
        base_hit = 0
        for j in range(oob_n):
            base_pred[j] = _predict_one(x[oob_idx[j]], feature, threshold, left, right, pred)
            if base_pred[j] == y[oob_idx[j]]:
                base_hit += 1
        for u in range(n_unique):
            feat = used_feat[u]
            for j in range(oob_n):
                saved[j] = x[oob_idx[j], feat]
                perm[j] = j
            for j in range(oob_n - 1, 0, -1):
                swap = int(_lcg(state) % np.uint64(j + 1))
                tmp = perm[j]
                perm[j] = perm[swap]
                perm[swap] = tmp
            for j in range(oob_n):
                x[oob_idx[j], feat] = saved[perm[j]]
            hit = 0
            for j in range(oob_n):
                guess = _predict_one(x[oob_idx[j]], feature, threshold, left, right, pred)
                if guess == y[oob_idx[j]]:
                    hit += 1
            acc_sum[feat] += (base_hit - hit) / oob_n
            for j in range(oob_n):
                x[oob_idx[j], feat] = saved[j]

    gini = gini_sum / n_trees
    accuracy = acc_sum / n_trees
    return gini, accuracy


def multi_ligand_importances(
    x,
    y,
    *,
    n_trees: int = 1000,
    mtry: int = 2,
    seed: int = 1,
    max_depth: int = 0,
) -> tuple[np.ndarray, np.ndarray]:
    """MeanDecreaseGini and MeanDecreaseAccuracy for a ligand matrix.

    ``x`` is genes × ligands, ``y`` is a binary or integer response.
    ``mtry`` is nichenetr's exponent, not the raw feature count.
    """
    features = np.array(x, dtype=np.float64, order="C", copy=True)
    labels = np.asarray(y)
    if labels.dtype == np.bool_:
        encoded = labels.astype(np.int64)
    else:
        encoded = np.asarray(labels, dtype=np.int64)
    if features.ndim != 2 or encoded.shape[0] != features.shape[0]:
        raise ValueError("x must be samples × ligands and match y")
    if int(n_trees) < 2:
        raise ValueError("n_trees must be > 1")
    if int(mtry) <= 1:
        raise ValueError("mtry must be > 1")
    n_features = features.shape[1]
    draw = int(np.ceil(n_features ** (1.0 / int(mtry))))
    draw = max(1, min(n_features, draw))
    uniq = np.unique(encoded)
    mapped = np.searchsorted(uniq, encoded).astype(np.int64)
    gini, accuracy = _forest(
        features,
        mapped,
        int(n_trees),
        draw,
        np.uint64(seed),
        int(max_depth),
    )
    return np.asarray(gini, dtype=np.float64), np.asarray(accuracy, dtype=np.float64)
