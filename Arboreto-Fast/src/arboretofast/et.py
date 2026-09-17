"""Batched depth-1 ExtraTrees-style importances.

This is a deliberately narrow estimator, not full GENIE3 or GRNBoost2.
For a depth-1 ExtraTrees-style ensemble the candidate root splits depend
only on ``X``. Evaluating one shared candidate plan for every target is
one mask times ``Y``:

    decrease[k, t] = Var(Y_t) − (nL/n) Var(Y_t | left_k) − (nR/n) Var(Y_t | right_k)

The winning feature per target accumulates that decrease. After
``n_estimators`` trees, rows are renormalized to sum to 1, matching
sklearn's ``feature_importances_`` convention.

Self-TF outputs are suppressed, but this does not reproduce arboreto's
per-target reduced predictor pool or sklearn RNG stream.
"""

from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from dataclasses import dataclass

import numpy as np

try:
    from threadpoolctl import threadpool_limits
except ImportError:  # pragma: no cover
    threadpool_limits = None


@dataclass(frozen=True)
class StumpPlan:
    """Shared candidate splits for an exact batched-stump subset.

    ``features`` and ``thresholds`` have shape ``(n_estimators, mtry)``.
    Given this plan, batched and one-target-at-a-time evaluation implement
    the same impurity-decrease estimator.
    """

    features: np.ndarray
    thresholds: np.ndarray


def stump_threadpool_workers(n_targets: int) -> int:
    """Target-axis workers for :func:`batched_stump_importance`.

    Host logical cores (``os.cpu_count()``), capped at ``n_targets``.
    Never a hardcoded 8. ``ARBORETOFAST_JOBS`` overrides.
    """
    n = int(n_targets)
    if n <= 0:
        return 0
    raw = os.environ.get("ARBORETOFAST_JOBS")
    if raw is not None and raw != "":
        try:
            host = int(raw)
        except (TypeError, ValueError):
            host = os.cpu_count() or 1
    else:
        host = os.cpu_count() or 1
    return max(1, min(int(host), n))


def _max_features(n_features: int, max_features: int | float | str) -> int:
    if max_features == "sqrt":
        return max(1, int(np.sqrt(n_features)))
    if max_features == "log2":
        return max(1, int(np.log2(n_features)))
    if isinstance(max_features, float) and max_features <= 1.0:
        return max(1, int(max_features * n_features))
    return max(1, min(int(max_features), n_features))


def _mse_parent(y: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return ``(sum, sumsq, impurity)`` per column of ``y``."""
    sum_y = y.sum(axis=0)
    sum_y2 = np.einsum("ij,ij->j", y, y)
    n = float(y.shape[0])
    impurity = sum_y2 / n - (sum_y / n) ** 2
    return sum_y, sum_y2, impurity


def make_stump_plan(
    x: np.ndarray,
    *,
    n_estimators: int = 100,
    max_features: int | float | str = "sqrt",
    seed: int = 666,
) -> StumpPlan:
    """Draw the shared root candidates used by the stump estimator."""
    x = np.asarray(x, dtype=np.float64, order="C")
    if x.ndim != 2 or x.shape[0] < 2 or x.shape[1] < 1:
        raise ValueError("x must be 2-D with at least 2 samples and 1 feature")
    if int(n_estimators) < 1:
        raise ValueError("n_estimators must be >= 1")
    p = x.shape[1]
    mtry = _max_features(p, max_features)
    rng = np.random.default_rng(seed)
    lo = x.min(axis=0)
    span = x.max(axis=0) - lo
    features = np.empty((int(n_estimators), mtry), dtype=np.int64)
    thresholds = np.empty((int(n_estimators), mtry), dtype=np.float64)
    for tree in range(int(n_estimators)):
        feats = rng.choice(p, size=mtry, replace=False)
        features[tree] = feats
        thresholds[tree] = lo[feats] + rng.random(mtry) * span[feats]
    return StumpPlan(features=features, thresholds=thresholds)


def _stump_accumulate(
    x: np.ndarray,
    y: np.ndarray,
    y2: np.ndarray,
    sum_y: np.ndarray,
    sum_y2: np.ndarray,
    imp_parent: np.ndarray,
    features: np.ndarray,
    thresholds: np.ndarray,
    forbid: np.ndarray,
    usable: np.ndarray,
    n_f: float,
) -> np.ndarray:
    """Exact tree loop; trees are GEMM-batched, accumulated in original order."""
    n_t = y.shape[1]
    p = x.shape[1]
    n_trees, mtry = features.shape
    importance = np.zeros((n_t, p), dtype=np.float64)
    # Batch root masks so BLAS sees a taller ``(batch*mtry, n) @ (n, n_t)``.
    # Batch width follows host cores, never a hardcoded 8.
    tree_batch = max(1, min(int(n_trees), os.cpu_count() or 1))
    for t0 in range(0, n_trees, tree_batch):
        t1 = min(n_trees, t0 + tree_batch)
        blocks = []
        for tree in range(t0, t1):
            feats = features[tree]
            thrs = thresholds[tree]
            blocks.append(x[:, feats].T <= thrs[:, None])
        stacked = np.concatenate(blocks, axis=0)
        sum_l_all = stacked @ y
        sum_l2_all = stacked @ y2
        n_left_all = stacked.sum(axis=1).astype(np.float64)
        for local, tree in enumerate(range(t0, t1)):
            feats = features[tree]
            slc = slice(local * mtry, (local + 1) * mtry)
            n_left = n_left_all[slc]
            n_right = n_f - n_left
            valid = (n_left >= 1.0) & (n_right >= 1.0) & usable[feats]
            if not np.any(valid):
                continue
            sum_l = sum_l_all[slc]
            sum_l2 = sum_l2_all[slc]
            dec = np.full((mtry, n_t), -np.inf, dtype=np.float64)
            idx = np.flatnonzero(valid)
            nl = n_left[idx][:, None]
            nr = n_right[idx][:, None]
            sl = sum_l[idx]
            sl2 = sum_l2[idx]
            imp_l = sl2 / nl - (sl / nl) ** 2
            sr = sum_y[None, :] - sl
            sr2 = sum_y2[None, :] - sl2
            imp_r = sr2 / nr - (sr / nr) ** 2
            dec[idx] = imp_parent[None, :] - (nl / n_f) * imp_l - (nr / n_f) * imp_r
            if np.any(forbid >= 0):
                banned = (feats[:, None] == forbid[None, :]) & (forbid[None, :] >= 0)
                dec[banned] = -np.inf
            best = np.argmax(dec, axis=0)
            best_dec = dec[best, np.arange(n_t)]
            ok = np.isfinite(best_dec) & (best_dec > 0)
            if not np.any(ok):
                continue
            tgt = np.flatnonzero(ok)
            importance[tgt, feats[best[tgt]]] += best_dec[tgt]
    row = importance.sum(axis=1, keepdims=True)
    np.divide(importance, row, out=importance, where=row > 0)
    return importance


def batched_stump_importance(
    x: np.ndarray,
    y: np.ndarray,
    *,
    n_estimators: int = 100,
    max_features: int | float | str = "sqrt",
    seed: int = 666,
    forbid: np.ndarray | None = None,
    plan: StumpPlan | None = None,
    n_jobs: int | None = None,
) -> np.ndarray:
    """Depth-1 ExtraTrees-style importances for many targets.

    ``x`` is ``(n_samples, n_features)``, ``y`` is ``(n_samples, n_targets)``.
    Returns ``(n_targets, n_features)`` importances that sum to 1 per row
    (zeros if a target is constant).

    This is exactly the scalar stump estimator conditional on a shared
    :class:`StumpPlan`; it is not a full-depth sklearn/arboreto forest.

    Independent targets are split across ``os.cpu_count()`` workers. Each
    target block matches the 0.2.0 serial loop bitwise.
    """
    x = np.asarray(x, dtype=np.float64, order="C")
    y = np.asarray(y, dtype=np.float64, order="C")
    if x.ndim != 2 or y.ndim != 2 or x.shape[0] != y.shape[0]:
        raise ValueError("x and y must be 2-D with the same number of rows")
    n, p = x.shape
    n_t = y.shape[1]
    if n < 2 or p < 1:
        raise ValueError("need at least 2 samples and 1 feature")
    lo = x.min(axis=0)
    hi = x.max(axis=0)
    span = hi - lo
    usable = span > 0
    if not np.any(usable):
        return np.zeros((n_t, p), dtype=np.float64)
    if forbid is None:
        forbid = np.full(n_t, -1, dtype=int)
    else:
        forbid = np.asarray(forbid, dtype=int)
        if forbid.shape != (n_t,):
            raise ValueError("forbid must have shape (n_targets,)")
    if plan is None:
        plan = make_stump_plan(
            x,
            n_estimators=n_estimators,
            max_features=max_features,
            seed=seed,
        )
    features = np.asarray(plan.features, dtype=np.int64)
    thresholds = np.asarray(plan.thresholds, dtype=np.float64)
    if (
        features.ndim != 2
        or thresholds.shape != features.shape
        or features.shape[0] < 1
        or features.shape[1] < 1
        or np.any(features < 0)
        or np.any(features >= p)
    ):
        raise ValueError("plan must contain valid equal-shaped 2-D candidates")
    y2 = y * y
    sum_y, sum_y2, imp_parent = _mse_parent(y)
    n_f = float(n)
    workers = (
        stump_threadpool_workers(n_t)
        if n_jobs is None
        else max(1, min(int(n_jobs), n_t))
    )
    # Fat batched GEMM is the 0.2.0 win. Splitting a short target axis
    # across many workers makes each ``left @ y`` too skinny and loses.
    if n_jobs is None:
        if n_t < 128:
            workers = 1
        else:
            workers = max(1, min(workers, n_t // 32))
        return _stump_accumulate(
            x, y, y2, sum_y, sum_y2, imp_parent, features, thresholds,
            forbid, usable, n_f,
        )

    bounds = np.linspace(0, n_t, workers + 1, dtype=np.int64)
    spans = [
        (int(bounds[i]), int(bounds[i + 1]))
        for i in range(workers)
        if int(bounds[i + 1]) > int(bounds[i])
    ]

    def _slice(start: int, stop: int) -> np.ndarray:
        return _stump_accumulate(
            x,
            y[:, start:stop],
            y2[:, start:stop],
            sum_y[start:stop],
            sum_y2[start:stop],
            imp_parent[start:stop],
            features,
            thresholds,
            forbid[start:stop],
            usable,
            n_f,
        )

    np.dot(np.ones(2, dtype=np.float64), np.ones(2, dtype=np.float64))
    ctx = (
        threadpool_limits(limits=1)
        if threadpool_limits is not None
        else nullcontext()
    )
    with ctx:
        with ThreadPoolExecutor(max_workers=len(spans)) as pool:
            parts = list(pool.map(lambda sp: _slice(*sp), spans))
    return np.concatenate(parts, axis=0)


def extra_trees_stump_importance(
    x: np.ndarray,
    y: np.ndarray,
    *,
    n_estimators: int = 100,
    max_features: int | float | str = "sqrt",
    seed: int = 666,
    forbid: np.ndarray | None = None,
    plan: StumpPlan | None = None,
    n_jobs: int | None = None,
) -> np.ndarray:
    """Compatibility name for :func:`batched_stump_importance`."""
    return batched_stump_importance(
        x,
        y,
        n_estimators=n_estimators,
        max_features=max_features,
        seed=seed,
        forbid=forbid,
        plan=plan,
        n_jobs=n_jobs,
    )


@dataclass(frozen=True)
class GRNLinks:
    tf: np.ndarray
    target: np.ndarray
    importance: np.ndarray
    backend: str = "stumps"
    estimator_scope: str = "depth-1 ExtraTrees-style shared-candidate estimator"

    def to_arrays(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        return self.tf, self.target, self.importance


def infer_grn(
    expression: np.ndarray,
    gene_names: np.ndarray,
    tf_names: np.ndarray | None = None,
    *,
    backend: str,
    n_estimators: int = 100,
    max_features: int | float | str = "sqrt",
    seed: int = 666,
) -> GRNLinks:
    """Infer links with an explicitly named estimator backend.

    Only ``backend="stumps"`` is implemented. Requests for ``"genie3"``,
    ``"extra_trees"``, or ``"grnboost2"`` fail instead of silently
    presenting the depth-1 estimator as full arboreto.
    """
    if str(backend).lower() != "stumps":
        raise NotImplementedError(
            "only backend='stumps' is implemented; full GENIE3/ExtraTrees "
            "and GRNBoost2 are outside Arboreto-Fast's scientific scope"
        )
    expr = np.asarray(expression, dtype=np.float64)
    names = np.asarray(gene_names)
    if expr.ndim != 2 or expr.shape[1] != names.size:
        raise ValueError("expression must be cells × genes matching gene_names")
    if tf_names is None:
        tf_names = names
    tfs = [str(t) for t in np.asarray(tf_names)]
    name_list = [str(g) for g in names]
    index = {g: i for i, g in enumerate(name_list)}
    tf_idx = np.array([index[t] for t in tfs if t in index], dtype=int)
    if tf_idx.size == 0:
        raise ValueError("no transcription factors overlap gene_names")
    x = expr[:, tf_idx]
    y = expr
    forbid = np.full(names.size, -1, dtype=int)
    tf_pos = {int(j): k for k, j in enumerate(tf_idx)}
    for g, col in tf_pos.items():
        forbid[g] = col
    imp = batched_stump_importance(
        x, y, n_estimators=n_estimators, max_features=max_features, seed=seed, forbid=forbid
    )
    tf_labels = np.array([name_list[j] for j in tf_idx])
    target_i, tf_i = np.nonzero(imp > 0)
    return GRNLinks(
        tf=tf_labels[tf_i],
        target=names[target_i],
        importance=imp[target_i, tf_i],
        backend="stumps",
    )


def genie3_et(
    expression: np.ndarray,
    gene_names: np.ndarray,
    tf_names: np.ndarray | None = None,
    *,
    n_estimators: int = 100,
    max_features: int | float | str = "sqrt",
    seed: int = 666,
) -> GRNLinks:
    """Compatibility alias for the explicitly scoped stump backend.

    Despite the historical name, this is not full GENIE3.
    """
    return infer_grn(
        expression,
        gene_names,
        tf_names,
        backend="stumps",
        n_estimators=n_estimators,
        max_features=max_features,
        seed=seed,
    )
