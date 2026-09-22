"""Exact-algorithm bagging ridge backends."""

from __future__ import annotations

from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from dataclasses import dataclass
from typing import Literal

import numpy as np
import pandas as pd
from scipy.linalg import cho_solve
from scipy.special import stdtr
from sklearn.ensemble import BaggingRegressor
from sklearn.linear_model import Ridge

from .sampling import (
    BaggingSchedule,
    first_seen_feature_order,
    generate_bagging_schedule,
    host_thread_count,
)

Backend = Literal["auto", "cpu", "gpu"]


@dataclass(frozen=True)
class BackendInfo:
    requested: str
    selected: str
    device: str | None


def cuda_available() -> bool:
    try:
        import torch

        return bool(torch.cuda.is_available())
    except (ImportError, RuntimeError):
        return False


def cuda_device_info(device: int | str = 0) -> dict[str, object]:
    try:
        import torch
    except ImportError:
        return {"available": False, "reason": "PyTorch is not installed"}
    if not torch.cuda.is_available():
        return {"available": False, "reason": "CUDA is not available to PyTorch"}
    index = torch.device(device).index
    if index is None:
        index = torch.cuda.current_device()
    props = torch.cuda.get_device_properties(index)
    return {
        "available": True,
        "index": index,
        "name": props.name,
        "total_memory": int(props.total_memory),
        "compute_capability": (int(props.major), int(props.minor)),
        "torch_cuda": torch.version.cuda,
    }


def select_backend(
    backend: Backend,
    *,
    n_samples: int,
    n_features: int,
    n_estimators: int,
    auto_min_work: int = 1_000_000,
) -> BackendInfo:
    requested = str(backend).lower()
    if requested not in {"auto", "cpu", "gpu"}:
        raise ValueError("backend must be 'auto', 'cpu', or 'gpu'")
    if requested == "gpu":
        if not cuda_available():
            raise RuntimeError("backend='gpu' requested but CUDA is unavailable")
        return BackendInfo(requested, "gpu", "cuda")
    if requested == "cpu":
        return BackendInfo(requested, "cpu", None)
    work = int(n_samples) * int(n_features) * int(n_estimators)
    if cuda_available() and work >= int(auto_min_work):
        return BackendInfo(requested, "gpu", "cuda")
    return BackendInfo(requested, "cpu", None)


def _validate_inputs(
    X: np.ndarray,
    y: np.ndarray,
    feature_names: Sequence[str] | None,
    n_estimators: int,
    alpha: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    X_array = np.asarray(X)
    y_array = np.asarray(y)
    if X_array.ndim != 2:
        raise ValueError("X must be two-dimensional")
    if y_array.ndim != 1:
        y_array = np.ravel(y_array)
    if X_array.shape[0] != y_array.shape[0]:
        raise ValueError("X and y must have the same number of rows")
    if X_array.shape[0] < 1 or X_array.shape[1] < 1:
        raise ValueError("X must be non-empty")
    if not np.issubdtype(X_array.dtype, np.floating):
        X_array = X_array.astype(np.float64)
    if not np.issubdtype(y_array.dtype, np.floating):
        y_array = y_array.astype(X_array.dtype)
    common_dtype = np.result_type(X_array.dtype, y_array.dtype)
    if common_dtype not in (np.dtype("float32"), np.dtype("float64")):
        common_dtype = np.dtype("float64")
    X_array = np.ascontiguousarray(X_array, dtype=common_dtype)
    y_array = np.ascontiguousarray(y_array, dtype=common_dtype)
    if not np.all(np.isfinite(X_array)) or not np.all(np.isfinite(y_array)):
        raise ValueError("X and y must contain only finite values")
    if int(n_estimators) < 1:
        raise ValueError("n_estimators must be >= 1")
    if not np.isfinite(alpha) or float(alpha) < 0:
        raise ValueError("alpha must be non-negative and finite")
    if feature_names is None:
        names = np.asarray([f"x{i}" for i in range(X_array.shape[1])], dtype=object)
    else:
        names = np.asarray(list(feature_names), dtype=object)
        if names.shape != (X_array.shape[1],):
            raise ValueError("feature_names length must equal X.shape[1]")
    return X_array, y_array, names


def bagging_ridge_cpu(
    X: np.ndarray,
    y: np.ndarray,
    *,
    feature_names: Sequence[str] | None = None,
    n_estimators: int = 200,
    alpha: float = 1.0,
    n_jobs: int | None = -1,
    solver: str = "auto",
) -> pd.DataFrame:
    """Run CellOracle's original sklearn bagging ridge definition."""
    X_array, y_array, names = _validate_inputs(X, y, feature_names, n_estimators, alpha)
    return _bagging_ridge_cpu_validated(
        X_array, y_array, names, n_estimators, alpha, n_jobs, solver
    )


def _coefficient_frame(model, names: np.ndarray) -> pd.DataFrame:
    """Assemble bags once, preserving pandas' first-seen feature order."""
    # Duplicate labels have pandas-specific alignment/error semantics. Keep
    # the original assembly for that uncommon input instead of merging them.
    if not pd.Index(names).is_unique:
        return pd.concat(
            [pd.Series(est.coef_, index=names[idx])
             for est, idx in zip(model.estimators_, model.estimators_features_, strict=True)],
            axis=1, sort=False,
        ).transpose()
    features = np.asarray(model.estimators_features_, dtype=np.intp)
    flat = features.ravel()
    unique, first = np.unique(flat, return_index=True)
    order = unique[np.argsort(first, kind="stable")]
    positions = np.empty(len(names), dtype=np.intp)
    positions[order] = np.arange(len(order))
    dtype = np.result_type(*(est.coef_.dtype for est in model.estimators_))
    values = np.full((len(model.estimators_), len(order)), np.nan, dtype=dtype)
    for row, (estimator, indices) in enumerate(
        zip(model.estimators_, features, strict=True)
    ):
        values[row, positions[indices]] = estimator.coef_
    return pd.DataFrame(values, columns=names[order])


def _bagging_ridge_cpu_validated(
    X_array, y_array, names, n_estimators, alpha, n_jobs, solver
) -> pd.DataFrame:
    kwargs = {
        "n_estimators": int(n_estimators),
        "bootstrap": True,
        "max_features": 0.8,
        "n_jobs": n_jobs,
        "verbose": False,
        "random_state": 123,
    }
    estimator = Ridge(alpha=float(alpha), solver=solver, random_state=123)
    try:
        model = BaggingRegressor(estimator=estimator, **kwargs)
    except TypeError:
        model = BaggingRegressor(base_estimator=estimator, **kwargs)
    model.fit(X_array, y_array)
    return _coefficient_frame(model, names)


def _unique_feature_names(names: np.ndarray) -> bool:
    return bool(pd.Index(names).is_unique)


def _cpu_boot_batch_size(
    n_estimators: int,
    n_samples: int,
    max_features: int,
    dtype: np.dtype,
    *,
    budget_bytes: int = 64 * 1024 * 1024,
) -> int:
    """Keep one bootstrap gather near 64 MiB (operator C)."""
    width = max(4, int(np.dtype(dtype).itemsize))
    per_bag = max(1, int(n_samples) * int(max_features) * width)
    return max(1, min(int(n_estimators), int(budget_bytes) // per_bag))


def _gather_bootstrap(X: np.ndarray, samples: np.ndarray, features: np.ndarray) -> np.ndarray:
    """X_boot[b, i, k] = X[samples[b, i], features[b, k]]."""
    return X[samples[:, :, None], features[:, None, :]]


def _lstsq_ridge_batch(X_c: np.ndarray, y_c: np.ndarray) -> np.ndarray:
    n_bags, _, n_features = X_c.shape
    out = np.empty((n_bags, n_features), dtype=X_c.dtype)
    for i in range(n_bags):
        out[i] = np.linalg.lstsq(X_c[i], y_c[i], rcond=None)[0]
    return out


def _cholesky_ridge_batch(X_c: np.ndarray, y_c: np.ndarray, alpha: float) -> np.ndarray:
    """Batched intercept-fitted ridge: (X_cᵀ X_c + α I) β = X_cᵀ y_c.

    Same Gram + Cholesky as the GPU path (operator A). Singular bags fall
    back to least squares, matching ``backend='gpu'``.
    """
    n_features = X_c.shape[-1]
    gram = np.matmul(np.swapaxes(X_c, -1, -2), X_c)
    if n_features:
        diag = np.arange(n_features)
        gram[:, diag, diag] += float(alpha)
    rhs = np.matmul(np.swapaxes(X_c, -1, -2), y_c[..., None])
    try:
        factor = np.linalg.cholesky(gram)
        z = np.linalg.solve(factor, rhs)
        coef = np.linalg.solve(np.swapaxes(factor, -1, -2), z)
        return coef.squeeze(-1)
    except np.linalg.LinAlgError:
        return _lstsq_ridge_batch(X_c, y_c)


def _scatter_bag_coefficients(
    output: np.ndarray,
    bag_start: int,
    bag_stop: int,
    features: np.ndarray,
    coefficients: np.ndarray,
) -> None:
    rows = np.arange(bag_start, bag_stop, dtype=np.int64)[:, None]
    output[rows, features] = coefficients


def _cpu_coefficients(
    X: np.ndarray,
    y: np.ndarray,
    schedule: BaggingSchedule,
    *,
    alpha: float,
) -> np.ndarray:
    output = np.full((schedule.n_estimators, X.shape[1]), np.nan, dtype=X.dtype)
    batch = _cpu_boot_batch_size(
        schedule.n_estimators, X.shape[0], schedule.max_features, X.dtype
    )
    for start in range(0, schedule.n_estimators, batch):
        stop = min(start + batch, schedule.n_estimators)
        features = schedule.features[start:stop]
        samples = schedule.samples[start:stop]
        X_boot = _gather_bootstrap(X, samples, features)
        y_boot = y[samples]
        X_c = X_boot - X_boot.mean(axis=1, keepdims=True)
        y_c = y_boot - y_boot.mean(axis=1, keepdims=True)
        coef = _cholesky_ridge_batch(X_c, y_c, alpha)
        _scatter_bag_coefficients(output, start, stop, features, coef)
    return output


def _frame_from_schedule(
    coefficients: np.ndarray, names: np.ndarray, schedule: BaggingSchedule
) -> pd.DataFrame:
    order = first_seen_feature_order(schedule)
    return pd.DataFrame(coefficients[:, order], columns=names[order])


def _numpy_ridge_eligible(names: np.ndarray, solver: str) -> bool:
    return str(solver).lower() in {"auto", "cholesky"} and _unique_feature_names(names)


def bagging_ridge_cpu_batched(
    X: np.ndarray,
    y: np.ndarray,
    *,
    feature_names: Sequence[str] | None = None,
    n_estimators: int = 200,
    alpha: float = 1.0,
    schedule: BaggingSchedule | None = None,
) -> pd.DataFrame:
    """CPU Gram + Cholesky bagging ridge (operator A), same schedule as GPU."""
    X_array, y_array, names = _validate_inputs(X, y, feature_names, n_estimators, alpha)
    if not _unique_feature_names(names):
        return bagging_ridge_cpu(
            X_array, y_array, feature_names=names, n_estimators=n_estimators,
            alpha=alpha, n_jobs=1, solver="auto",
        )
    if schedule is None:
        schedule = generate_bagging_schedule(
            X_array.shape[0], X_array.shape[1], int(n_estimators)
        )
    coefficients = _cpu_coefficients(X_array, y_array, schedule, alpha=float(alpha))
    return _frame_from_schedule(coefficients, names, schedule)


def _solve_shared_cholesky(factor: np.ndarray, rhs: np.ndarray) -> np.ndarray:
    """Solve each bag once with all its target right-hand sides.

    ``rhs`` is bags × predictors × targets. ``cho_solve`` uses the existing
    triangular factor (LAPACK POTRS); a general ``np.linalg.solve`` would
    factor it again for every target. SciPy's per-bag call also works with
    the supported SciPy versions that predate batched ``cho_solve``.
    """
    if factor.shape[1] == 1:
        # Common for targets with a single known regulator. Two divisions
        # are the same forward/back substitutions without per-bag dispatch.
        diagonal = factor[:, 0, 0][:, None, None]
        return (rhs / diagonal) / diagonal
    coefficients = np.empty_like(rhs)
    for bag in range(factor.shape[0]):
        coefficients[bag] = cho_solve(
            (factor[bag], True), rhs[bag], check_finite=False,
        )
    return coefficients


class _BagMeanSum:
    """Streaming equivalent of NumPy's contiguous floating sum over bags.

    Coefficient DataFrames have contiguous columns. Their native-dtype mean
    uses eight accumulation lanes, pairwise leaves of at most 128 values,
    then pairwise joins. Retaining only those lanes and the pending joins
    reproduces that reduction across arbitrary bag-block boundaries, without
    keeping a coefficient column. In particular, float32 constants must not
    gain a different mean merely because ``bag_batch_size`` changed.
    """

    def __init__(self, n_targets, n_features, dtype, n_bags):
        leaves = []
        def split(start, size):
            if size <= 128:
                leaves.append([start, start + size, 0])
            else:
                left = (size // 2) // 8 * 8
                split(start, left)
                split(start + left, size - left)
                leaves[-1][2] += 1
        split(0, n_bags)
        self.steps = []
        depth = 0
        max_depth = 1
        for first, last, joins in leaves:
            for bag in range(first, last):
                self.steps.append((bag - first, last - first, depth,
                                   joins if bag == last - 1 else -1))
            depth += 1
            max_depth = max(max_depth, depth)
            depth -= joins
        shape = (n_targets, n_features)
        self.lanes = np.zeros((8, *shape), dtype=dtype)
        self.tree = np.zeros((max_depth, *shape), dtype=dtype)
        self.progress = np.zeros(n_targets, dtype=np.int64)

    def add(self, start, stop, values):
        region = slice(start, stop)
        offset = int(self.progress[start])
        lanes = self.lanes[:, region]
        tree = self.tree[:, region]
        with np.errstate(invalid="ignore", over="ignore"):
            for row in range(values.shape[1]):
                index, size, depth, joins = self.steps[offset + row]
                value = np.where(np.isnan(values[:, row]), 0, values[:, row])
                if size < 8:
                    if index == 0:
                        tree[depth] = -0.0
                    tree[depth] += value
                else:
                    if index < 8:
                        lanes[index] = value
                    elif index < size - size % 8:
                        lanes[index % 8] += value
                    if index == size - size % 8 - 1:
                        tree[depth] = ((lanes[0] + lanes[1]) + (lanes[2] + lanes[3])) + (
                            (lanes[4] + lanes[5]) + (lanes[6] + lanes[7]))
                    elif index >= size - size % 8:
                        tree[depth] += value
                for _ in range(max(0, joins)):
                    tree[depth - 1] += tree[depth]
                    depth -= 1
        self.progress[region] += values.shape[1]

    @property
    def total(self):
        return self.tree[0]


class _CoefficientSummary:
    """Merge bounded bag blocks without storing every bag coefficient.

    The reported mean keeps the input dtype, as ``stats_from_coefficients``
    does. A shifted float64 sum of squares avoids subtracting two large raw
    moments for nearly constant coefficients. Missing features do not count.
    """

    def __init__(self, n_targets: int, n_features: int, dtype, n_bags: int):
        shape = (n_targets, n_features)
        self.mean_sum = _BagMeanSum(n_targets, n_features, dtype, n_bags)
        self.non_nan = np.zeros(shape, dtype=np.int64)
        self.count = np.zeros(shape, dtype=np.int64)
        self.origin = np.zeros(shape, dtype=np.float64)
        self.delta = np.zeros(shape, dtype=np.float64)
        self.squares = np.zeros(shape, dtype=np.float64)

    def update(self, start: int, stop: int, values: np.ndarray) -> None:
        region = slice(start, stop)
        finite = np.isfinite(values)
        count = finite.sum(axis=1)
        self.mean_sum.add(start, stop, values)
        self.non_nan[region] += (~np.isnan(values)).sum(axis=1)
        first = np.argmax(finite, axis=1)
        first_values = np.take_along_axis(values, first[:, None, :], axis=1)[:, 0, :]
        initial = (self.count[region] == 0) & (count > 0)
        np.copyto(self.origin[region], first_values, where=initial)
        with np.errstate(over="ignore", invalid="ignore"):
            shifted = values.astype(np.float64) - self.origin[region, None, :]
            np.copyto(shifted, 0.0, where=~finite)
            self.delta[region] += shifted.sum(axis=1)
            np.square(shifted, out=shifted)
            self.squares[region] += shifted.sum(axis=1)
        self.count[region] += count

    def frames(self, names_list, order, *, overflow_fallback=None) -> list[pd.DataFrame]:
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            # np.nanmean divides in the coefficient dtype, including float32.
            mean = self.mean_sum.total.copy()
            np.divide(mean, self.non_nan, out=mean, casting="unsafe")
            shift = mean.astype(np.float64) - self.origin
            centered_ss = self.squares - 2 * shift * self.delta + self.count * shift**2
            # Centering at the first coefficient is stable for small variance,
            # but its squared deviations can overflow before the old centering
            # at the final mean would. Do not turn that overflow into p=1.
            bad = ~np.isfinite(self.delta) | ~np.isfinite(self.squares)
            bad |= np.isfinite(mean) & ~np.isfinite(centered_ss) & (self.count > 0)
            # Replaying also preserves the old native-mean overflow behavior,
            # rather than silently replacing it with a scaled finite mean.
            bad |= ((self.count > 0) & (self.count == self.non_nan)
                    & ~np.isfinite(self.mean_sum.total))
            failed = np.any(bad[:, order], axis=1)
            # The expression is a squared norm; tiny negative round-off can
            # occur for constant columns after the shift of origin.
            centered_ss = np.maximum(centered_ss, 0.0)
            variance = centered_ss / (self.count - 1)
            statistic = mean.astype(np.float64) / np.sqrt(variance / self.count)
            pvalue = 2.0 * stdtr(self.count - 1, -np.abs(statistic))
            pvalue = np.where(np.isfinite(pvalue), pvalue, 1.0)
            logp = -np.log10(pvalue)
        if np.any(failed) and overflow_fallback is None:
            targets = np.flatnonzero(failed).tolist()
            raise FloatingPointError(f"coefficient summary overflow: replay targets {targets}")
        return [overflow_fallback(i) if failed[i] else pd.DataFrame({
            "coef_mean": mean[i, order], "coef_abs": np.abs(mean[i, order]),
            "p": pvalue[i, order], "-logp": logp[i, order],
        }, index=names[order]) for i, names in enumerate(names_list)]


def _replay_summary_target(X, response, names, *, n_estimators, alpha, schedule, bag_batch_size):
    """Rare extreme-value fallback: materialize only this target's coefficients."""
    coefficients = _cpu_shared_X_many(
        X, [response], [names], n_estimators=n_estimators, alpha=alpha,
        schedule=schedule, target_batch_size=1, summary_only=False,
        bag_batch_size=bag_batch_size,
    )[0]
    return stats_from_coefficients(coefficients)


def _cpu_shared_X_many(
    X: np.ndarray,
    responses: Sequence[np.ndarray],
    names_list: Sequence[np.ndarray],
    *,
    n_estimators: int,
    alpha: float,
    schedule: BaggingSchedule,
    target_batch_size: int,
    summary_only: bool = False,
    bag_batch_size: int | None = None,
) -> list[pd.DataFrame]:
    """Reuse one bootstrap design / Gram / Cholesky across targets (operator D)."""
    n_targets = len(responses)
    summary = _CoefficientSummary(
        n_targets, X.shape[1], X.dtype, schedule.n_estimators,
    ) if summary_only else None
    output = None if summary_only else np.full(
        (n_targets, schedule.n_estimators, X.shape[1]), np.nan, dtype=X.dtype
    )
    bag_batch = _cpu_boot_batch_size(
        schedule.n_estimators, X.shape[0], schedule.max_features, X.dtype
    )
    if summary_only and bag_batch_size is None:
        bag_batch_size = 16
    if bag_batch_size is not None:
        bag_batch = min(bag_batch, max(1, int(bag_batch_size)))
    tgt_batch = max(1, int(target_batch_size))
    for bag_start in range(0, schedule.n_estimators, bag_batch):
        bag_stop = min(bag_start + bag_batch, schedule.n_estimators)
        features = schedule.features[bag_start:bag_stop]
        samples = schedule.samples[bag_start:bag_stop]
        X_boot = _gather_bootstrap(X, samples, features)
        X_c = X_boot - X_boot.mean(axis=1, keepdims=True)
        n_features = X_c.shape[-1]
        gram = np.matmul(np.swapaxes(X_c, -1, -2), X_c)
        if n_features:
            diag = np.arange(n_features)
            gram[:, diag, diag] += float(alpha)
        try:
            factor = np.linalg.cholesky(gram)
        except np.linalg.LinAlgError:
            factor = None
        for tgt_start in range(0, n_targets, tgt_batch):
            tgt_stop = min(tgt_start + tgt_batch, n_targets)
            # Advanced indexing stores the target axis contiguously. Expose
            # bags × cells × targets directly and form all right-hand sides
            # with the same batched matrix product as the single-target path.
            Y = np.stack(responses[tgt_start:tgt_stop])
            y_boot = Y[:, samples].transpose(1, 2, 0)
            y_c = y_boot - y_boot.mean(axis=1, keepdims=True)
            rhs = np.matmul(np.swapaxes(X_c, -1, -2), y_c)
            if factor is None:
                coef = np.empty(
                    (tgt_stop - tgt_start, bag_stop - bag_start, n_features),
                    dtype=X.dtype,
                )
                for t in range(tgt_stop - tgt_start):
                    coef[t] = _lstsq_ridge_batch(X_c, y_c[:, :, t])
            else:
                try:
                    coef = _solve_shared_cholesky(factor, rhs).transpose(2, 0, 1)
                except np.linalg.LinAlgError:
                    coef = np.empty(
                        (tgt_stop - tgt_start, bag_stop - bag_start, n_features),
                        dtype=X.dtype,
                    )
                    for t in range(tgt_stop - tgt_start):
                        coef[t] = _lstsq_ridge_batch(X_c, y_c[:, :, t])
            if summary is not None:
                block = np.full(
                    (tgt_stop - tgt_start, bag_stop - bag_start, X.shape[1]),
                    np.nan, dtype=X.dtype,
                )
                block[np.arange(tgt_stop - tgt_start)[:, None, None],
                      np.arange(bag_stop - bag_start)[None, :, None],
                      features[None, :, :]] = coef
                summary.update(tgt_start, tgt_stop, block)
            else:
                t_idx = np.arange(tgt_start, tgt_stop)[:, None, None]
                b_idx = np.arange(bag_start, bag_stop)[None, :, None]
                output[t_idx, b_idx, features[None, :, :]] = coef
    order = first_seen_feature_order(schedule)
    if summary is not None:
        def replay(index):
            return _replay_summary_target(
                X, responses[index], names_list[index], n_estimators=n_estimators,
                alpha=alpha, schedule=schedule, bag_batch_size=bag_batch_size,
            )
        return summary.frames(names_list, order, overflow_fallback=replay)
    return [
        pd.DataFrame(output[i][:, order], columns=names_list[i][order])
        for i in range(n_targets)
    ]


def bagging_ridge_cpu_many(
    X: Sequence[np.ndarray],
    y: Sequence[np.ndarray],
    *,
    feature_names: Sequence[Sequence[str] | None] | None = None,
    n_estimators: int = 200,
    alpha: float = 1.0,
    n_jobs: int | None = -1,
    solver: str = "auto",
    target_batch_size: int = 32,
    schedule: BaggingSchedule | None = None,
    schedule_cache: dict[tuple[int, int, int], BaggingSchedule] | None = None,
    summary_only: bool = False,
    bag_batch_size: int | None = None,
) -> list[pd.DataFrame]:
    """Fit independent targets on CPU with the CellOracle bagging-ridge estimator.

    Unique-name, ``solver='auto'/'cholesky'`` targets use batched Gram +
    Cholesky (operator A), the same sufficient graph as the GPU path. When
    targets refer to the same design matrix object, the bootstrap design,
    Gram and Cholesky factor are computed once for that subgroup and reused
    across targets (operator D). Each bag solves all target right-hand sides
    using its existing triangular factor.
    Duplicate feature names and non-Cholesky solvers keep the sklearn
    reference path. ``n_jobs`` threads over *distinct-X* targets; a shared-X
    group uses BLAS on the batched bags.
    ``schedule_cache`` optionally reuses the unchanged random-state-123
    sample/feature indices across calls with equal sample, feature and bag
    counts. An explicitly supplied ``schedule`` takes precedence.

    ``summary_only=True`` returns the same four-column tables as
    ``stats_from_coefficients`` without retaining all bag coefficients on the
    unique-name Cholesky path. Coefficient work arrays are bounded by
    ``target_batch_size`` × ``bag_batch_size`` × predictor count; the default
    bag block is 16 in this mode. Running counts and shifted sums of squares
    omit missing feature draws. Native-dtype mean sums preserve the contiguous
    column reduction order, including float32 constants. Reference solver /
    duplicate-name fallbacks still build their per-target coefficient table
    before summarizing. Extreme overflow in the streaming accumulators also
    replays only affected targets through full coefficient tables and the old
    statistics; this exceptional path sacrifices the coefficient-memory bound
    to preserve numerical behavior. ``summary_only=False`` keeps the existing
    return API.
    """
    if len(X) == 0:
        return []
    if feature_names is None:
        feature_names = [None] * len(X)
    if len(X) != len(y) or len(X) != len(feature_names):
        raise ValueError("X, y and feature_names must have equal lengths")

    validated: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = []
    numpy_ok: list[bool] = []
    for Xi, yi, names in zip(X, y, feature_names, strict=True):
        X_array, y_array, name_array = _validate_inputs(
            Xi, yi, names, n_estimators, alpha
        )
        validated.append((X_array, y_array, name_array))
        numpy_ok.append(_numpy_ridge_eligible(name_array, solver))

    out: list[pd.DataFrame | None] = [None] * len(validated)
    sklearn_idx = [i for i, ok in enumerate(numpy_ok) if not ok]
    numpy_idx = [i for i, ok in enumerate(numpy_ok) if ok]

    if sklearn_idx:
        workers = 1
        if n_jobs not in (None, -1):
            workers = min(max(1, int(n_jobs)), len(sklearn_idx), host_thread_count())
        jobs = -1 if n_jobs in (None, -1) else 1

        def _sklearn_one(index: int) -> tuple[int, pd.DataFrame]:
            Xi, yi, names = validated[index]
            frame = bagging_ridge_cpu(
                Xi, yi, feature_names=names, n_estimators=n_estimators,
                alpha=alpha, n_jobs=jobs, solver=solver,
            )
            return index, stats_from_coefficients(frame) if summary_only else frame

        if workers <= 1 or n_jobs in (None, -1):
            for index in sklearn_idx:
                key, frame = _sklearn_one(index)
                out[key] = frame
        else:
            try:
                from threadpoolctl import threadpool_limits
            except ImportError:
                threadpool_limits = None
            ctx = threadpool_limits(limits=1) if threadpool_limits is not None else nullcontext()
            with ctx:
                with ThreadPoolExecutor(max_workers=workers) as pool:
                    for key, frame in pool.map(_sklearn_one, sklearn_idx):
                        out[key] = frame

    if numpy_idx:
        groups: dict[tuple[int, int, str], list[int]] = {}
        for index in numpy_idx:
            Xi = validated[index][0]
            groups.setdefault((Xi.shape[0], Xi.shape[1], Xi.dtype.str), []).append(index)
        for (n_samples, n_features, _), indices in groups.items():
            group_schedule = schedule
            if group_schedule is None or group_schedule.samples.shape != (
                int(n_estimators),
                n_samples,
            ):
                schedule_key = (n_samples, n_features, int(n_estimators))
                group_schedule = (
                    None if schedule_cache is None else schedule_cache.get(schedule_key)
                )
                if group_schedule is None:
                    group_schedule = generate_bagging_schedule(*schedule_key)
                    if schedule_cache is not None:
                        schedule_cache[schedule_key] = group_schedule
            # Equal dimensions select a schedule, not a common design.
            # Keep independent matrices separate even when their sizes agree.
            designs: dict[int, list[int]] = {}
            for index in indices:
                designs.setdefault(id(validated[index][0]), []).append(index)
            separate_indices = []
            for shared in designs.values():
                if len(shared) == 1:
                    separate_indices.extend(shared)
                    continue
                frames = _cpu_shared_X_many(
                    validated[shared[0]][0],
                    [validated[i][1] for i in shared],
                    [validated[i][2] for i in shared],
                    n_estimators=int(n_estimators),
                    alpha=float(alpha),
                    schedule=group_schedule,
                    target_batch_size=target_batch_size,
                    summary_only=summary_only, bag_batch_size=bag_batch_size,
                )
                for index, frame in zip(shared, frames, strict=True):
                    out[index] = frame
            if not separate_indices:
                continue

            workers = host_thread_count() if n_jobs in (None, -1) else max(1, int(n_jobs))
            workers = min(workers, len(separate_indices), host_thread_count())

            def _numpy_one(index: int) -> tuple[int, pd.DataFrame]:
                Xi, yi, names = validated[index]
                if summary_only:
                    return index, _cpu_shared_X_many(
                        Xi, [yi], [names], n_estimators=int(n_estimators),
                        alpha=float(alpha), schedule=group_schedule,
                        target_batch_size=target_batch_size, summary_only=True,
                        bag_batch_size=bag_batch_size,
                    )[0]
                coef = _cpu_coefficients(
                    Xi, yi, group_schedule, alpha=float(alpha)
                )
                return index, _frame_from_schedule(coef, names, group_schedule)

            if workers <= 1:
                for index in separate_indices:
                    key, frame = _numpy_one(index)
                    out[key] = frame
            else:
                try:
                    from threadpoolctl import threadpool_limits
                except ImportError:
                    threadpool_limits = None
                ctx = (
                    threadpool_limits(limits=1)
                    if threadpool_limits is not None
                    else nullcontext()
                )
                with ctx:
                    with ThreadPoolExecutor(max_workers=workers) as pool:
                        for key, frame in pool.map(_numpy_one, separate_indices):
                            out[key] = frame

    missing = [i for i, frame in enumerate(out) if frame is None]
    if missing:
        raise RuntimeError(f"internal: missing CPU bagging result at {missing[:8]}")
    return list(out)


def _gpu_coefficients(
    X: np.ndarray,
    y: np.ndarray,
    schedule: BaggingSchedule,
    *,
    alpha: float,
    bag_batch_size: int,
    device: str | int,
) -> np.ndarray:
    import torch

    torch_device = torch.device(device)
    torch_dtype = torch.float32 if X.dtype == np.float32 else torch.float64
    X_device = torch.as_tensor(X, dtype=torch_dtype, device=torch_device)
    y_device = torch.as_tensor(y, dtype=torch_dtype, device=torch_device)
    identity = torch.eye(schedule.max_features, dtype=torch_dtype, device=torch_device)
    output = np.full((schedule.n_estimators, X.shape[1]), np.nan, dtype=X.dtype)

    for start in range(0, schedule.n_estimators, int(bag_batch_size)):
        stop = min(start + int(bag_batch_size), schedule.n_estimators)
        features = torch.as_tensor(
            schedule.features[start:stop], dtype=torch.long, device=torch_device
        )
        samples = torch.as_tensor(
            schedule.samples[start:stop], dtype=torch.long, device=torch_device
        )
        X_boot = X_device[samples.unsqueeze(-1), features.unsqueeze(1)]
        y_boot = y_device[samples]
        X_centered = X_boot - X_boot.mean(dim=1, keepdim=True)
        y_centered = y_boot - y_boot.mean(dim=1, keepdim=True)
        gram = X_centered.transpose(1, 2) @ X_centered
        gram = gram + float(alpha) * identity.unsqueeze(0)
        rhs = X_centered.transpose(1, 2) @ y_centered.unsqueeze(-1)
        factor, info = torch.linalg.cholesky_ex(gram)
        if bool(torch.any(info != 0)):
            # Alpha=0 or degenerate predictors can make the Gram matrix
            # singular. Match Ridge's least-squares intent rather than return
            # invalid values; strict sklearn parity remains available on CPU.
            coefficients = torch.linalg.lstsq(
                X_centered, y_centered.unsqueeze(-1)
            ).solution.squeeze(-1)
        else:
            coefficients = torch.cholesky_solve(rhs, factor).squeeze(-1)
        coefficients_cpu = coefficients.detach().cpu().numpy()
        feature_cpu = schedule.features[start:stop]
        rows = np.arange(start, stop, dtype=np.int64)[:, None]
        output[rows, feature_cpu] = coefficients_cpu

    return output


def bagging_ridge_gpu_many(
    X: Sequence[np.ndarray],
    y: Sequence[np.ndarray],
    *,
    feature_names: Sequence[Sequence[str] | None] | None = None,
    n_estimators: int = 200,
    alpha: float = 1.0,
    bag_batch_size: int = 16,
    target_batch_size: int = 32,
    device: str | int = "cuda",
    schedule: BaggingSchedule | None = None,
) -> list[pd.DataFrame]:
    """Fit targets with equal matrix dimensions in target/bag batches.

    Each target may use different predictor columns and names, but all tasks
    must have the same ``(n_samples, n_features)`` shape. CellOracle resets
    ``random_state=123`` for every target, so these tasks share one exact
    bagging schedule.
    """
    import torch

    if len(X) == 0:
        return []
    if feature_names is None:
        feature_names = [None] * len(X)
    if len(X) != len(y) or len(X) != len(feature_names):
        raise ValueError("X, y and feature_names must have equal lengths")
    validated = [
        _validate_inputs(Xi, yi, names, n_estimators, alpha)
        for Xi, yi, names in zip(X, y, feature_names, strict=True)
    ]
    shape = validated[0][0].shape
    dtype = validated[0][0].dtype
    if any(item[0].shape != shape for item in validated):
        raise ValueError("all X matrices must have the same shape")
    if any(item[0].dtype != dtype for item in validated):
        raise ValueError("all tasks must have the same floating dtype")
    if not cuda_available():
        raise RuntimeError("CUDA is unavailable")
    if int(bag_batch_size) < 1 or int(target_batch_size) < 1:
        raise ValueError("batch sizes must be >= 1")

    if schedule is None:
        schedule = generate_bagging_schedule(shape[0], shape[1], int(n_estimators))
    expected = (int(n_estimators), max(1, int(0.8 * shape[1])))
    if schedule.features.shape != expected:
        raise ValueError("schedule feature shape does not match inputs")
    if schedule.samples.shape != (int(n_estimators), shape[0]):
        raise ValueError("schedule sample shape does not match inputs")

    torch_device = torch.device(device)
    torch_dtype = torch.float32 if dtype == np.float32 else torch.float64
    identity = torch.eye(schedule.max_features, dtype=torch_dtype, device=torch_device)
    # Upload expression, responses, and the shared bagging schedule once.
    X_all = torch.as_tensor(
        np.stack([item[0] for item in validated]),
        dtype=torch_dtype,
        device=torch_device,
    )
    y_all = torch.as_tensor(
        np.stack([item[1] for item in validated]),
        dtype=torch_dtype,
        device=torch_device,
    )
    feat_all = torch.as_tensor(
        schedule.features, dtype=torch.long, device=torch_device
    )
    samp_all = torch.as_tensor(
        schedule.samples, dtype=torch.long, device=torch_device
    )
    output = torch.full(
        (len(validated), schedule.n_estimators, shape[1]),
        float("nan"),
        dtype=torch_dtype,
        device=torch_device,
    )
    bag_bs = int(bag_batch_size)
    tgt_bs = int(target_batch_size)

    for target_start in range(0, len(validated), tgt_bs):
        target_stop = min(target_start + tgt_bs, len(validated))
        X_device = X_all[target_start:target_stop]
        y_device = y_all[target_start:target_stop]
        n_targets = target_stop - target_start

        for bag_start in range(0, schedule.n_estimators, bag_bs):
            bag_stop = min(bag_start + bag_bs, schedule.n_estimators)
            features = feat_all[bag_start:bag_stop]
            samples = samp_all[bag_start:bag_stop]
            # Same per-target gather as 0.2.0; schedule tensors stay on device.
            X_boot = torch.stack(
                [
                    X_device[t][samples.unsqueeze(-1), features.unsqueeze(1)]
                    for t in range(n_targets)
                ]
            )
            y_boot = y_device[:, samples]
            X_centered = X_boot - X_boot.mean(dim=2, keepdim=True)
            y_centered = y_boot - y_boot.mean(dim=2, keepdim=True)
            flat_X = X_centered.flatten(0, 1)
            flat_y = y_centered.flatten(0, 1)
            gram = flat_X.transpose(1, 2) @ flat_X
            gram = gram + float(alpha) * identity.unsqueeze(0)
            rhs = flat_X.transpose(1, 2) @ flat_y.unsqueeze(-1)
            factor, info = torch.linalg.cholesky_ex(gram)
            if bool(torch.any(info != 0)):
                coefficients = torch.linalg.lstsq(
                    flat_X, flat_y.unsqueeze(-1)
                ).solution.squeeze(-1)
            else:
                coefficients = torch.cholesky_solve(rhs, factor).squeeze(-1)
            coef = coefficients.reshape(
                n_targets, bag_stop - bag_start, schedule.max_features
            )
            t_idx = torch.arange(
                target_start, target_stop, device=torch_device
            )[:, None, None]
            b_idx = torch.arange(bag_start, bag_stop, device=torch_device)[
                None, :, None
            ]
            output[t_idx, b_idx, features.unsqueeze(0)] = coef

    order = first_seen_feature_order(schedule)
    order_t = torch.as_tensor(order, dtype=torch.long, device=torch_device)
    output_cpu = output[:, :, order_t].detach().cpu().numpy()
    return [
        pd.DataFrame(output_cpu[i], columns=validated[i][2][order])
        for i in range(len(validated))
    ]


def bagging_ridge_gpu(
    X: np.ndarray,
    y: np.ndarray,
    *,
    feature_names: Sequence[str] | None = None,
    n_estimators: int = 200,
    alpha: float = 1.0,
    bag_batch_size: int = 32,
    device: str | int = "cuda",
    schedule: BaggingSchedule | None = None,
) -> pd.DataFrame:
    """Run CellOracle-equivalent bagging ridge with batched CUDA solves."""
    X_array, y_array, names = _validate_inputs(X, y, feature_names, n_estimators, alpha)
    if not cuda_available():
        raise RuntimeError("CUDA is unavailable")
    if int(bag_batch_size) < 1:
        raise ValueError("bag_batch_size must be >= 1")
    if schedule is None:
        schedule = generate_bagging_schedule(
            X_array.shape[0], X_array.shape[1], int(n_estimators)
        )
    expected = (
        int(n_estimators),
        max(1, int(0.8 * X_array.shape[1])),
    )
    if schedule.features.shape != expected:
        raise ValueError(
            f"schedule feature shape {schedule.features.shape} != {expected}"
        )
    if schedule.samples.shape != (int(n_estimators), X_array.shape[0]):
        raise ValueError("schedule sample shape does not match inputs")

    coefficients = _gpu_coefficients(
        X_array,
        y_array,
        schedule,
        alpha=float(alpha),
        bag_batch_size=int(bag_batch_size),
        device=device,
    )
    order = first_seen_feature_order(schedule)
    return pd.DataFrame(coefficients[:, order], columns=names[order])


def bagging_ridge(
    X: np.ndarray,
    y: np.ndarray,
    *,
    feature_names: Sequence[str] | None = None,
    n_estimators: int = 200,
    alpha: float = 1.0,
    backend: Backend = "auto",
    n_jobs: int | None = -1,
    bag_batch_size: int = 16,
    device: str | int = "cuda",
    auto_min_work: int = 1_000_000,
) -> tuple[pd.DataFrame, BackendInfo]:
    """Dispatch CellOracle bagging ridge to sklearn CPU or batched GPU."""
    X_array, y_array, names = _validate_inputs(X, y, feature_names, n_estimators, alpha)
    info = select_backend(
        backend,
        n_samples=X_array.shape[0],
        n_features=X_array.shape[1],
        n_estimators=int(n_estimators),
        auto_min_work=auto_min_work,
    )
    if info.selected == "gpu":
        result = bagging_ridge_gpu(
            X_array,
            y_array,
            feature_names=names,
            n_estimators=n_estimators,
            alpha=alpha,
            bag_batch_size=bag_batch_size,
            device=device,
        )
    else:
        result = _bagging_ridge_cpu_validated(
            X_array,
            y_array,
            names,
            n_estimators,
            alpha,
            n_jobs,
            "auto",
        )
    return result, info


def stats_from_coefficients(coefficients: pd.DataFrame) -> pd.DataFrame:
    """Reproduce CellOracle's bagging coefficient summary without column loops.

    ``scipy.stats.ttest_1samp(x.dropna(), 0)`` is algebraically
    ``t = mean / sqrt(sample_variance / n)`` followed by a two-sided
    Student-t survival probability.  Evaluating those sufficient statistics
    for every feature in one dense pass removes one pandas/SciPy dispatch per
    regulator while preserving the estimator and NaN omission semantics.
    """
    values = coefficients.to_numpy(copy=False)
    finite = np.isfinite(values)
    count = finite.sum(axis=0)
    # Keep the original array dtype for the reported mean; pandas mean on
    # float32 coefficients also accumulates to float32.
    with np.errstate(invalid="ignore", divide="ignore"):
        mean_values = np.nanmean(values, axis=0)
        work = values.astype(np.float64, copy=False)
        mean64 = np.asarray(mean_values, dtype=np.float64)
        centered = work - mean64[None, :]
        np.copyto(centered, 0.0, where=~finite)
        np.square(centered, out=centered)
        variance = np.sum(centered, axis=0) / (count - 1)
        statistic = mean64 / np.sqrt(variance / count)
        pvalue_values = 2.0 * stdtr(count - 1, -np.abs(statistic))
    pvalue_values = np.where(np.isfinite(pvalue_values), pvalue_values, 1.0)
    result = pd.DataFrame(
        {
            "coef_mean": mean_values,
            "coef_abs": np.abs(mean_values),
            "p": pvalue_values,
            "-logp": -np.log10(pvalue_values),
        },
        index=coefficients.columns,
    )
    return result
