"""Sampling utilities that reproduce scikit-learn BaggingRegressor."""

from __future__ import annotations

import inspect
import os
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

import numpy as np
from sklearn.ensemble import _bagging
from sklearn.utils import check_random_state

MAX_INT = np.iinfo(np.int32).max


def host_thread_count() -> int:
    """Logical host cores for Fast thread pools. Never a hardcoded 8."""
    return max(1, int(os.cpu_count() or 1))


@dataclass(frozen=True)
class BaggingSchedule:
    """Feature and sample indices for every bagging estimator."""

    features: np.ndarray
    samples: np.ndarray
    seeds: np.ndarray

    @property
    def n_estimators(self) -> int:
        return int(self.features.shape[0])

    @property
    def max_features(self) -> int:
        return int(self.features.shape[1])


def generate_bagging_schedule(
    n_samples: int,
    n_features: int,
    n_estimators: int,
    *,
    max_features: float = 0.8,
    random_state: int = 123,
) -> BaggingSchedule:
    """Generate the exact index schedule used by CellOracle's bagging ridge.

    CellOracle constructs a new ``BaggingRegressor(random_state=123)`` for
    every target. Its defaults imply bootstrap sampling of ``n_samples`` rows
    and feature sampling without replacement.
    """
    if n_samples < 1 or n_features < 1 or n_estimators < 1:
        raise ValueError("n_samples, n_features and n_estimators must be positive")

    if isinstance(max_features, (float, np.floating)):
        if not 0 < float(max_features) <= 1:
            raise ValueError("float max_features must be in (0, 1]")
        n_draw_features = max(1, int(float(max_features) * n_features))
    else:
        n_draw_features = int(max_features)
        if not 1 <= n_draw_features <= n_features:
            raise ValueError("integer max_features must be in [1, n_features]")

    rng = check_random_state(random_state)
    seeds = rng.randint(MAX_INT, size=n_estimators)
    generator = _bagging._generate_bagging_indices
    has_sample_weight = "sample_weight" in inspect.signature(generator).parameters

    def _indices_for_seed(seed: int) -> tuple[np.ndarray, np.ndarray]:
        args = (
            int(seed),
            False,  # bootstrap_features
            True,  # bootstrap_samples
            n_features,
            n_samples,
            n_draw_features,
            n_samples,
        )
        if has_sample_weight:
            feature_idx, sample_idx = generator(*args, None)
        else:
            feature_idx, sample_idx = generator(*args)
        return (
            np.asarray(feature_idx, dtype=np.int64),
            np.asarray(sample_idx, dtype=np.int64),
        )

    workers = min(host_thread_count(), int(n_estimators))
    if workers <= 1:
        pairs = [_indices_for_seed(int(seed)) for seed in seeds]
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            pairs = list(pool.map(_indices_for_seed, (int(seed) for seed in seeds)))

    return BaggingSchedule(
        features=np.stack([pair[0] for pair in pairs]),
        samples=np.stack([pair[1] for pair in pairs]),
        seeds=np.asarray(seeds),
    )


def first_seen_feature_order(schedule: BaggingSchedule) -> np.ndarray:
    """Return feature indices in pandas-concat first-seen order.

    Equivalent to a left-to-right scan of ``schedule.features``, but uses
    ``numpy.unique`` first-occurrence indices instead of a Python loop.
    """
    flat = np.asarray(schedule.features, dtype=np.int64).reshape(-1)
    if flat.size == 0:
        return np.asarray([], dtype=np.int64)
    values, first_idx = np.unique(flat, return_index=True)
    return values[np.argsort(first_idx, kind="stable")].astype(np.int64, copy=False)
