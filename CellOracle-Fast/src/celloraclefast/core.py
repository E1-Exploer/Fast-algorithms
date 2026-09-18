"""Exact-algorithm bagging ridge backends."""

from __future__ import annotations

from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from typing import Literal

import numpy as np
import pandas as pd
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


def bagging_ridge_cpu_many(
    X: Sequence[np.ndarray],
    y: Sequence[np.ndarray],
    *,
    feature_names: Sequence[Sequence[str] | None] | None = None,
    n_estimators: int = 200,
    alpha: float = 1.0,
    n_jobs: int | None = -1,
    solver: str = "auto",
) -> list[pd.DataFrame]:
    """Fit independent targets with the sklearn CPU definition.

    Each target still uses CellOracle's ``random_state=123`` bagging ridge.
    A positive ``n_jobs`` threads over targets (capped at the host core count),
    with one sklearn/BLAS worker per target. ``None`` and ``-1`` keep sklearn's
    bag-level parallelism. Validation/casting happens only as a target runs.
    """
    if len(X) == 0:
        return []
    if feature_names is None:
        feature_names = [None] * len(X)
    if len(X) != len(y) or len(X) != len(feature_names):
        raise ValueError("X, y and feature_names must have equal lengths")
    # n_jobs=-1 keeps sklearn's bag-level parallelism (old Fast CPU).
    # A positive n_jobs means that many target threads, each with n_jobs=1.
    if n_jobs in (None, -1) or len(X) == 1:
        return [
            bagging_ridge_cpu(
                Xi,
                yi,
                feature_names=names,
                n_estimators=n_estimators,
                alpha=alpha,
                n_jobs=-1 if n_jobs in (None, -1) else 1,
                solver=solver,
            )
            for Xi, yi, names in zip(X, y, feature_names, strict=True)
        ]

    workers = min(max(1, int(n_jobs)), len(X), host_thread_count())

    def _one(item: tuple[np.ndarray, np.ndarray, np.ndarray]) -> pd.DataFrame:
        Xi, yi, names = item
        return bagging_ridge_cpu(
            Xi,
            yi,
            feature_names=names,
            n_estimators=n_estimators,
            alpha=alpha,
            n_jobs=1,
            solver=solver,
        )

    tasks = zip(X, y, feature_names, strict=True)
    try:
        from threadpoolctl import threadpool_limits
    except ImportError:
        if workers == 1:
            return [_one(item) for item in tasks]
        with ThreadPoolExecutor(max_workers=workers) as pool:
            return list(pool.map(_one, tasks))
    with threadpool_limits(limits=1):
        if workers == 1:
            return [_one(item) for item in tasks]
        with ThreadPoolExecutor(max_workers=workers) as pool:
            return list(pool.map(_one, tasks))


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
