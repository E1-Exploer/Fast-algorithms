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


# Private ablation switch: disabling restores the original uncentered
# sum/sumsq evaluation, without either scalar precision fallback.
_PRECISION_FALLBACK = True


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


def _prepare_stump_block(
    x: np.ndarray,
    features: np.ndarray,
    thresholds: np.ndarray,
    usable: np.ndarray,
    n_f: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build one tree block once, shared read-only by every target worker."""
    n_trees, mtry = features.shape
    # A numeric mask avoids converting the same boolean mask separately for
    # both products in every worker. Its values are still exactly zero or one.
    stacked = np.empty((n_trees * mtry, x.shape[0]), dtype=np.float64)
    for tree in range(n_trees):
        slc = slice(tree * mtry, (tree + 1) * mtry)
        np.less_equal(
            x[:, features[tree]].T,
            thresholds[tree, :, None],
            out=stacked[slc],
        )
    n_left = stacked.sum(axis=1).reshape(n_trees, mtry)
    n_right = n_f - n_left
    valid = (n_left >= 1.0) & (n_right >= 1.0) & usable[features]
    for array in (stacked, n_left, n_right, valid):
        array.flags.writeable = False
    return stacked, n_left, n_right, valid


def _refine_stump_candidates(
    y: np.ndarray,
    masks: np.ndarray,
    candidates: np.ndarray,
    target: int,
    parent: float,
) -> tuple[int, float]:
    """Replay ambiguous candidates in the original scalar np.var order."""
    n = y.shape[0]
    best = -1
    best_decrease = -np.inf
    for candidate in candidates:
        left = masks[candidate].astype(bool)
        n_left = int(left.sum())
        decrease = (
            parent
            - (n_left / n) * np.var(y[left, target])
            - ((n - n_left) / n) * np.var(y[~left, target])
        )
        if decrease > best_decrease:
            best = int(candidate)
            best_decrease = decrease
    return best, best_decrease


def _refine_selected_decreases(
    y: np.ndarray,
    masks: np.ndarray,
    best: np.ndarray,
    best_decrease: np.ndarray,
    targets: np.ndarray,
    parent: np.ndarray,
) -> None:
    """Evaluate selected gains with contiguous, original-order np.var rows.

    Grouping targets by their selected split avoids one Python call per
    target while retaining the scalar child variance's sample order.
    Only the current target block and one child are gathered at a time.
    """
    n = y.shape[0]
    for candidate in np.unique(best[targets]):
        selected = targets[best[targets] == candidate]
        left = masks[candidate].astype(bool)
        n_left = int(left.sum())
        child = np.ascontiguousarray(y[np.ix_(left, selected)].T)
        left_variance = np.var(child, axis=1)
        del child
        child = np.ascontiguousarray(y[np.ix_(~left, selected)].T)
        right_variance = np.var(child, axis=1)
        best_decrease[selected] = (
            parent[selected]
            - (n_left / n) * left_variance
            - ((n - n_left) / n) * right_variance
        )


def _stump_accumulate_block(
    importance: np.ndarray,
    y: np.ndarray,
    y2: np.ndarray | None,
    sum_y: np.ndarray,
    sum_y2: np.ndarray,
    imp_parent: np.ndarray,
    features: np.ndarray,
    stacked: np.ndarray,
    n_left_all: np.ndarray,
    n_right_all: np.ndarray,
    valid_all: np.ndarray,
    forbid: np.ndarray,
    n_f: float,
    precision_error: np.ndarray | None = None,
    scalar_parent: np.ndarray | None = None,
    centering_mean: np.ndarray | None = None,
    scalar_weight_error: np.ndarray | None = None,
    y_centered: np.ndarray | None = None,
) -> None:
    """Accumulate a shared tree block directly into disjoint target rows."""
    n_t = y.shape[1]
    n_trees, mtry = features.shape
    if y_centered is not None:
        # Operator D: one centered copy is reused by every tree batch.
        # Refinement below still reads the original responses.
        sum_l_all = stacked @ y_centered
        sum_l2_all = None
    elif centering_mean is None:
        sum_l_all = stacked @ y
        sum_l2_all = stacked @ y2
    else:
        scratch = y - centering_mean
        sum_l_all = stacked @ scratch
        sum_l2_all = None
        del scratch
    has_forbid = np.any(forbid >= 0)
    target_indices = np.arange(n_t)
    for tree in range(n_trees):
        feats = features[tree]
        slc = slice(tree * mtry, (tree + 1) * mtry)
        valid = valid_all[tree]
        if not np.any(valid):
            continue
        sum_l = sum_l_all[slc]
        dec = np.full((mtry, n_t), -np.inf, dtype=np.float64)
        idx = np.flatnonzero(valid)
        nl = n_left_all[tree, idx][:, None]
        nr = n_right_all[tree, idx][:, None]
        sl = sum_l[idx]
        sr = sum_y[None, :] - sl
        if centering_mean is None:
            sl2 = sum_l2_all[slc][idx]
            imp_l = sl2 / nl - (sl / nl) ** 2
            sr2 = sum_y2[None, :] - sl2
            imp_r = sr2 / nr - (sr / nr) ** 2
            dec[idx] = imp_parent[None, :] - (nl / n_f) * imp_l - (nr / n_f) * imp_r
        else:
            # The variance decrease is exactly the between-child variance.
            # This avoids subtracting three nearly equal variances and
            # needs only the first-moment matrix product. Translation of
            # every response in a target by its mean leaves this unchanged.
            dec[idx] = ((nl / n_f) * (nr / n_f)) * (sl / nl - sr / nr) ** 2
        if has_forbid:
            banned = (feats[:, None] == forbid[None, :]) & (forbid[None, :] >= 0)
            dec[banned] = -np.inf
        best = np.argmax(dec, axis=0)
        best_dec = dec[best, target_indices]
        if precision_error is not None:
            # The error combines the centered second-moment scale with
            # the original scalar mean-rounding bound. Overlapping
            # intervals request scalar evaluation; they never declare
            # candidates tied or change their original order.
            # Find the second value without materializing a candidate by
            # target boolean matrix on the usual unambiguous path.
            dec[best, target_indices] = -np.inf
            second = np.max(dec, axis=0)
            dec[best, target_indices] = best_dec
            finite = np.isfinite(best_dec)
            gap = np.full(n_t, np.inf)
            np.subtract(best_dec, second, out=gap, where=finite)
            ambiguous = finite & (
                (gap <= 2.0 * precision_error)
                | (np.abs(best_dec) <= precision_error)
            )
            for target in np.flatnonzero(ambiguous):
                if np.isnan(scalar_parent[target]):
                    scalar_parent[target] = np.var(y[:, target])
                competitive = np.isfinite(dec[:, target]) & (
                    dec[:, target] >= best_dec[target] - 2.0 * precision_error[target]
                )
                best[target], best_dec[target] = _refine_stump_candidates(
                    y,
                    stacked[slc],
                    np.flatnonzero(competitive),
                    int(target),
                    scalar_parent[target],
                )
            # For very large offsets the original scalar child means can
            # themselves lose precision. Their squared mean-error bound
            # must remain below one machine epsilon of the gain; otherwise
            # replay that weight too, grouping identical selected splits.
            refine_weights = np.flatnonzero(
                finite & ~ambiguous & (best_dec > 0) &
                (scalar_weight_error > np.finfo(float).eps * np.abs(best_dec))
            )
            if refine_weights.size:
                uncached = refine_weights[np.isnan(scalar_parent[refine_weights])]
                scalar_parent[uncached] = [np.var(y[:, target]) for target in uncached]
                _refine_selected_decreases(
                    y, stacked[slc], best, best_dec, refine_weights, scalar_parent,
                )
        ok = np.isfinite(best_dec) & (best_dec > 0)
        if not np.any(ok):
            continue
        tgt = np.flatnonzero(ok)
        importance[tgt, feats[best[tgt]]] += best_dec[tgt]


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
    reuse_centered: bool = True,
) -> np.ndarray:
    """Depth-1 ExtraTrees-style importances for many targets.

    ``x`` is ``(n_samples, n_features)``, ``y`` is ``(n_samples, n_targets)``.
    Returns ``(n_targets, n_features)`` importances that sum to 1 per row
    (zeros if a target is constant).

    This is exactly the scalar stump estimator conditional on a shared
    :class:`StumpPlan`; it is not a full-depth sklearn/arboreto forest.

    Independent targets are split across ``os.cpu_count()`` workers when
    there are at least 128 targets. ``ARBORETOFAST_JOBS`` sets the default
    worker limit; an explicit ``n_jobs`` overrides it. Candidate masks are
    shared within each tree block, and trees accumulate in original order.

    Gains use the equivalent between-child-mean formula on centered
    responses. Rounding-sensitive candidates are replayed with the original
    scalar ``np.var`` calculation and candidate order. Selected weights are
    also replayed when large-offset scalar mean rounding can matter. The
    estimator and plan are unchanged, but this can correct floating-point
    choices from earlier versions.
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
    importance = np.zeros((n_t, p), dtype=np.float64)
    if n_t == 0:
        return importance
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
    bounds = np.linspace(0, n_t, workers + 1, dtype=np.int64)
    spans = [
        (int(bounds[i]), int(bounds[i + 1]))
        for i in range(workers)
        if int(bounds[i + 1]) > int(bounds[i])
    ]
    n_f = float(n)
    precision_error = scalar_parent = None
    centering_mean = scalar_weight_error = None
    centered_by_span: dict[tuple[int, int], np.ndarray] | None = None
    if _PRECISION_FALLBACK:
        centering_mean = np.mean(y, axis=0)
        sum_y, sum_y2, imp_parent = (np.empty(n_t) for _ in range(3))
        # Avoid a full centered matrix before worker scratch allocations.
        # Only moment vectors survive this bounded preprocessing pass.
        for start, stop in spans:
            centered = y[:, start:stop] - centering_mean[start:stop]
            sum_y[start:stop], sum_y2[start:stop], imp_parent[start:stop] = _mse_parent(centered)
            del centered
        y2 = None
        # gamma_n bounds an n-term floating-point reduction. The factor
        # 32 allows for the parent, both children, squaring/division, and
        # the centered scalar variances. Cauchy-Schwarz bounds sums by
        # sqrt(n * sumsq); the extra sqrt(n) covers cancellation in the
        # right-child sum (total - left) even for a one-sample child.
        unit_roundoff = np.finfo(np.float64).eps / 2.0
        gamma = (n_f + 8.0) * unit_roundoff / (1.0 - (n_f + 8.0) * unit_roundoff)
        precision_error = (32.0 * (1.0 + np.sqrt(n_f)) * gamma) * (sum_y2 / n_f)
        max_abs_y = np.maximum(np.abs(y.min(axis=0)), np.abs(y.max(axis=0)))
        # A scalar mean's absolute rounding error is bounded by gamma_n
        # times the maximum input magnitude. Its effect on centered
        # variance is quadratic. Include both children and the parent.
        scalar_weight_error = 4.0 * (gamma * max_abs_y) ** 2
        precision_error += scalar_weight_error
        # Cache original strided per-target parents only when replay is
        # needed; the usual between-mean path has no parent variance term.
        scalar_parent = np.full(n_t, np.nan)
        if reuse_centered:
            centered_by_span = {
                (start, stop): np.ascontiguousarray(
                    y[:, start:stop] - centering_mean[start:stop]
                )
                for start, stop in spans
            }
    else:
        y2 = y * y
        sum_y, sum_y2, imp_parent = _mse_parent(y)
    def _slice(span: tuple[int, int]) -> None:
        start, stop = span
        _stump_accumulate_block(
            importance[start:stop],
            y[:, start:stop],
            None if y2 is None else y2[:, start:stop],
            sum_y[start:stop],
            sum_y2[start:stop],
            imp_parent[start:stop],
            block_features,
            stacked,
            n_left,
            n_right,
            valid,
            forbid[start:stop],
            n_f,
            None if precision_error is None else precision_error[start:stop],
            None if scalar_parent is None else scalar_parent[start:stop],
            None if centering_mean is None else centering_mean[start:stop],
            None if scalar_weight_error is None else scalar_weight_error[start:stop],
            None if centered_by_span is None else centered_by_span[(start, stop)],
        )

    np.dot(np.ones(2, dtype=np.float64), np.ones(2, dtype=np.float64))
    ctx = (
        threadpool_limits(limits=1)
        if threadpool_limits is not None
        else nullcontext()
    )
    pool_context = ThreadPoolExecutor(max_workers=workers) if workers > 1 else nullcontext()
    # Keep only one candidate block alive, independent of the target count.
    # Reuse one pool; each worker writes only its own rows of importance.
    tree_batch = max(1, min(features.shape[0], os.cpu_count() or 1))
    with ctx, pool_context as pool:
        for t0 in range(0, features.shape[0], tree_batch):
            t1 = min(features.shape[0], t0 + tree_batch)
            block_features = features[t0:t1]
            stacked, n_left, n_right, valid = _prepare_stump_block(
                x, block_features, thresholds[t0:t1], usable, n_f
            )
            if pool is None:
                _slice(spans[0])
            else:
                # Consume every task before replacing the shared block.
                for _ in pool.map(_slice, spans):
                    pass
            del stacked, n_left, n_right, valid
    row = importance.sum(axis=1, keepdims=True)
    np.divide(importance, row, out=importance, where=row > 0)
    return importance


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


def _links_from_importance(names, tf_labels, importance) -> GRNLinks:
    target_i, tf_i = np.nonzero(importance > 0)
    return GRNLinks(
        tf=tf_labels[tf_i],
        target=names[target_i],
        importance=importance[target_i, tf_i],
        backend="ensemble",
    )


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

    ``stumps`` is the depth-1 shared plan. ``genie3`` is a random-forest
    regression per target. ``grnboost2`` is subsampled gradient boosting
    with the 25-round early-stop window. Other names still raise.
    """
    requested = str(backend).lower()
    if requested not in {"stumps", "genie3", "grnboost2"}:
        raise NotImplementedError(
            "backend must be 'stumps', 'genie3', or 'grnboost2'"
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
    tf_labels = np.array([name_list[j] for j in tf_idx])
    if requested == "stumps":
        imp = batched_stump_importance(
            x, y, n_estimators=n_estimators, max_features=max_features, seed=seed, forbid=forbid
        )
        links = _links_from_importance(names, tf_labels, imp)
        return GRNLinks(
            tf=links.tf, target=links.target, importance=links.importance, backend="stumps",
            estimator_scope="depth-1 ExtraTrees-style shared-candidate estimator",
        )
    from .ensembles import genie3_importance, grnboost2_importance
    if requested == "genie3":
        imp = genie3_importance(
            expr, n_estimators=n_estimators, max_features=max_features, seed=seed,
            tf_idx=tf_idx, forbid=forbid,
        )
        links = _links_from_importance(names, tf_labels, imp)
        return GRNLinks(
            tf=links.tf, target=links.target, importance=links.importance, backend="genie3",
            estimator_scope="random-forest regression, sqrt features, normalized impurity",
        )
    # Author GRNBoost2 uses SGBM_KWARGS max_features=0.1. When callers leave
    # infer_grn's stump-oriented default max_features='sqrt', map to 0.1.
    gbm_max_features: int | float | str = 0.1 if max_features == "sqrt" else max_features
    imp, _used = grnboost2_importance(
        expr,
        n_estimators=max(int(n_estimators), 1),
        max_features=gbm_max_features,
        seed=seed,
        tf_idx=tf_idx,
        forbid=forbid,
    )
    links = _links_from_importance(names, tf_labels, imp)
    return GRNLinks(
        tf=links.tf, target=links.target, importance=links.importance, backend="grnboost2",
        estimator_scope="depth-3 subsampled GBM, Friedman MSE, early stop window 25",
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
