"""Adapters for mutating CellOracle Net objects in place."""

from __future__ import annotations

import time
import warnings
from collections.abc import Iterable
from dataclasses import dataclass

import numpy as np

from .core import (
    Backend,
    bagging_ridge_cpu_many,
    bagging_ridge_gpu_many,
    select_backend,
    stats_from_coefficients,
)
from .sampling import BaggingSchedule, generate_bagging_schedule


def _celloracle_intersect(list1: Iterable[object], list2: Iterable[object]) -> list:
    """Reproduce CellOracle's set-based ``utility.intersect``."""
    return list(set(list1).intersection(list2))


@dataclass(frozen=True)
class FitReport:
    elapsed_seconds: float
    fitted_genes: int
    failed_genes: int
    gpu_genes: int
    cpu_genes: int


def _prepare_target(net, target_gene: str, scaling: bool):
    if target_gene not in net.TFdict:
        return None
    reggenes = _celloracle_intersect(net.TFdict[target_gene], list(net.gem.columns))
    if target_gene in reggenes:
        reggenes.remove(target_gene)
    if not reggenes:
        return None

    reg_all = reggenes.copy()
    if net.cellstate is not None:
        reg_all += list(net.cellstate.columns)
    frame = net.gem_standerdized if scaling else net.gem
    X = np.asarray(frame[reg_all].values)
    y = np.asarray(net.gem[target_gene].values)
    return reggenes, reg_all, X, y


def fit_genes_fast(
    net,
    target_genes=None,
    *,
    bagging_number: int = 200,
    scaling: bool = True,
    alpha: float = 1.0,
    backend: Backend = "auto",
    save_coefs: bool = False,
    n_jobs: int | None = -1,
    bag_batch_size: int = 16,
    target_batch_size: int = 32,
    device: str | int = "cuda",
    auto_min_work: int = 1_000_000,
    verbose: bool = True,
) -> FitReport:
    """Fit CellOracle bagging-ridge GRNs with CPU/GPU dispatch.

    The supplied object is mutated through the same public attributes as
    ``Net.fit_genes``. Bayesian ridge is intentionally outside this function's
    scope.
    """
    required = (
        "gem",
        "gem_standerdized",
        "TFdict",
        "cellstate",
        "all_genes",
        "fitted_genes",
        "failed_genes",
        "stats_dict",
        "coefs_dict",
    )
    missing = [name for name in required if not hasattr(net, name)]
    if missing:
        raise TypeError(f"net is missing CellOracle attributes: {missing}")
    if int(bagging_number) < 1:
        raise ValueError("bagging_number must be >= 1")

    if target_genes is None:
        target_genes = net.all_genes
    genes = np.asarray(_celloracle_intersect(target_genes, net.TFdict.keys()))
    genes = np.asarray(_celloracle_intersect(genes, net.all_genes))

    schedule_cache: dict[tuple[int, int, int], BaggingSchedule] = {}
    gpu_genes = 0
    cpu_genes = 0
    failed_before = len(net.failed_genes)
    fitted_before = len(net.fitted_genes)
    started = time.perf_counter()
    records = []
    for target_gene in genes:
        prepared = _prepare_target(net, str(target_gene), scaling)
        if prepared is None:
            net.failed_genes.append(target_gene)
            continue
        reggenes, reg_all, X, y = prepared
        info = select_backend(
            backend,
            n_samples=X.shape[0],
            n_features=X.shape[1],
            n_estimators=int(bagging_number),
            auto_min_work=auto_min_work,
        )
        records.append(
            {
                "target": target_gene,
                "reggenes": reggenes,
                "reg_all": reg_all,
                "X": X,
                "y": y,
                "selected_backend": info.selected,
            }
        )

    results = {}
    gpu_buckets: dict[tuple[int, int, str], list[int]] = {}
    cpu_buckets: dict[tuple[int, int, str], list[int]] = {}
    for index, record in enumerate(records):
        X = record["X"]
        key = (X.shape[0], X.shape[1], X.dtype.str)
        if record["selected_backend"] == "gpu":
            gpu_buckets.setdefault(key, []).append(index)
        else:
            cpu_buckets.setdefault(key, []).append(index)

    for bucket_indices in cpu_buckets.values():
        cpu_results = bagging_ridge_cpu_many(
            [records[i]["X"] for i in bucket_indices],
            [records[i]["y"] for i in bucket_indices],
            feature_names=[records[i]["reg_all"] for i in bucket_indices],
            n_estimators=int(bagging_number),
            alpha=alpha,
            n_jobs=n_jobs,
        )
        for index, coefficients in zip(bucket_indices, cpu_results, strict=True):
            results[index] = coefficients
            cpu_genes += 1

    for bucket_indices in gpu_buckets.values():
        first = records[bucket_indices[0]]
        schedule_key = (
            first["X"].shape[0],
            first["X"].shape[1],
            int(bagging_number),
        )
        schedule = schedule_cache.get(schedule_key)
        if schedule is None:
            schedule = generate_bagging_schedule(*schedule_key)
            schedule_cache[schedule_key] = schedule
        try:
            bucket_results = bagging_ridge_gpu_many(
                [records[i]["X"] for i in bucket_indices],
                [records[i]["y"] for i in bucket_indices],
                feature_names=[records[i]["reg_all"] for i in bucket_indices],
                n_estimators=int(bagging_number),
                alpha=alpha,
                bag_batch_size=bag_batch_size,
                target_batch_size=target_batch_size,
                device=device,
                schedule=schedule,
            )
            for index, coefficients in zip(bucket_indices, bucket_results, strict=True):
                results[index] = coefficients
                gpu_genes += 1
        except (RuntimeError, MemoryError) as error:
            if str(backend).lower() == "gpu":
                raise
            warnings.warn(
                f"GPU bucket failed; falling back to sklearn: {error}",
                RuntimeWarning,
                stacklevel=2,
            )
            fallback = bagging_ridge_cpu_many(
                [records[i]["X"] for i in bucket_indices],
                [records[i]["y"] for i in bucket_indices],
                feature_names=[records[i]["reg_all"] for i in bucket_indices],
                n_estimators=int(bagging_number),
                alpha=alpha,
                n_jobs=n_jobs,
            )
            for index, coefficients in zip(bucket_indices, fallback, strict=True):
                results[index] = coefficients
                cpu_genes += 1

    iterator = enumerate(records)
    if verbose:
        try:
            from tqdm.auto import tqdm

            iterator = tqdm(iterator, total=len(records), desc="CellOracle-Fast")
        except ImportError:
            pass
    for index, record in iterator:
        target_gene = record["target"]
        coefficients = results[index]
        selected = _celloracle_intersect(
            record["reggenes"], coefficients.columns.values
        )
        coefficients = coefficients[selected]
        net.fitted_genes.append(target_gene)
        net.stats_dict[target_gene] = stats_from_coefficients(coefficients)
        if save_coefs:
            net.coefs_dict[target_gene] = coefficients

    return FitReport(
        elapsed_seconds=time.perf_counter() - started,
        fitted_genes=len(net.fitted_genes) - fitted_before,
        failed_genes=len(net.failed_genes) - failed_before,
        gpu_genes=gpu_genes,
        cpu_genes=cpu_genes,
    )
