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


def _prepare_target(net, target_gene: str, detected_genes):
    """Prepare names only; expression slices belong to the active batch."""
    if target_gene not in net.TFdict:
        return None
    reggenes = _celloracle_intersect(net.TFdict[target_gene], detected_genes)
    if target_gene in reggenes:
        reggenes.remove(target_gene)
    if not reggenes:
        return None

    reg_all = reggenes.copy()
    if net.cellstate is not None:
        reg_all += list(net.cellstate.columns)
    return reggenes, reg_all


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

    Identical ordered predictor/state lists share one CPU design across the
    entire fit, including targets outside the same target tile. CPU solves
    at most ``target_batch_size`` right-hand sides and ``bag_batch_size`` bags
    per tile. With ``save_coefs=False`` it merges coefficient blocks into
    summary tables instead of storing every bag coefficient. Duplicate names
    and the GPU path retain their reference coefficient-table behavior.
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
    if int(target_batch_size) < 1:
        raise ValueError("target_batch_size must be >= 1")
    if int(bag_batch_size) < 1:
        raise ValueError("bag_batch_size must be >= 1")

    if target_genes is None:
        target_genes = net.all_genes
    genes = np.asarray(_celloracle_intersect(target_genes, net.TFdict.keys()))
    genes = np.asarray(_celloracle_intersect(genes, net.all_genes))

    gpu_genes = 0
    cpu_genes = 0
    failed_before = len(net.failed_genes)
    fitted_before = len(net.fitted_genes)
    started = time.perf_counter()
    records = []
    detected_genes = list(net.gem.columns)
    for target_gene in genes:
        prepared = _prepare_target(net, str(target_gene), detected_genes)
        if prepared is None:
            net.failed_genes.append(target_gene)
            continue
        reggenes, reg_all = prepared
        records.append(
            {
                "target": target_gene,
                "reggenes": reggenes,
                "reg_all": reg_all,
            }
        )

    # Group metadata before slicing expression: a full ordered design stays
    # together even when its targets were separated in the input sequence.
    # The expression source, row order and scaling are fixed for this call.
    frame = net.gem_standerdized if scaling else net.gem
    schedule_cache: dict[tuple[int, int, int], BaggingSchedule] = {}
    summaries = {}
    saved_coefficients = {}
    groups = {}
    for index, record in enumerate(records):
        columns = record["reg_all"]
        shareable = frame.columns.is_unique and len(set(columns)) == len(columns)
        key = ("design", tuple(columns)) if shareable else ("independent", index)
        groups.setdefault(key, []).append(record)

    batches = []
    pending = []
    for group in groups.values():
        if pending and len(pending) + len(group) > int(target_batch_size):
            batches.append(pending)
            pending = []
        pending.extend(group)
    if pending:
        batches.append(pending)

    def fit_batch(batch):
        # One expression source and row order are fixed for this batch.
        # Reuse only exactly equal *ordered* predictor/state column lists:
        # changing column order would change the bagging feature draws.
        # Duplicate column names keep the original pandas/sklearn path.
        designs = {}
        matrices = []
        unique_frame_columns = frame.columns.is_unique
        for record in batch:
            columns = record["reg_all"]
            key = tuple(columns)
            can_share = unique_frame_columns and len(set(columns)) == len(columns)
            if not can_share:
                matrix = np.asarray(frame[columns].values)
            else:
                matrix = designs.get(key)
                if matrix is None:
                    matrix = np.ascontiguousarray(frame[columns].values)
                    designs[key] = matrix
            matrices.append(matrix)
        responses = [np.asarray(net.gem[r["target"]].values) for r in batch]
        results = {}
        gpu_buckets: dict[tuple[int, int, str], list[int]] = {}
        cpu_indices = []
        for index, X in enumerate(matrices):
            info = select_backend(
                backend, n_samples=X.shape[0], n_features=X.shape[1],
                n_estimators=int(bagging_number), auto_min_work=auto_min_work,
            )
            if info.selected == "gpu":
                key = (X.shape[0], X.shape[1], X.dtype.str)
                gpu_buckets.setdefault(key, []).append(index)
            else:
                cpu_indices.append(index)

        def fit_cpu(indices):
            return bagging_ridge_cpu_many(
                [matrices[i] for i in indices], [responses[i] for i in indices],
                feature_names=[batch[i]["reg_all"] for i in indices],
                n_estimators=int(bagging_number), alpha=alpha, n_jobs=n_jobs,
                schedule_cache=schedule_cache, target_batch_size=target_batch_size,
                summary_only=not save_coefs, bag_batch_size=bag_batch_size,
            )

        cpu_count = len(cpu_indices)
        gpu_count = 0
        summary_indices = set(cpu_indices) if not save_coefs else set()
        results.update(zip(cpu_indices, fit_cpu(cpu_indices), strict=True))
        for key, indices in gpu_buckets.items():
            schedule_key = (*key[:2], int(bagging_number))
            schedule = schedule_cache.get(schedule_key)
            if schedule is None:
                schedule = generate_bagging_schedule(*schedule_key)
                schedule_cache[schedule_key] = schedule
            try:
                coefficients = bagging_ridge_gpu_many(
                    [matrices[i] for i in indices], [responses[i] for i in indices],
                    feature_names=[batch[i]["reg_all"] for i in indices],
                    n_estimators=int(bagging_number), alpha=alpha,
                    bag_batch_size=bag_batch_size,
                    target_batch_size=target_batch_size, device=device,
                    schedule=schedule,
                )
                gpu_count += len(indices)
            except (RuntimeError, MemoryError) as error:
                if str(backend).lower() == "gpu":
                    raise
                warnings.warn(
                    f"GPU bucket failed; falling back to sklearn: {error}",
                    RuntimeWarning, stacklevel=2,
                )
                coefficients = fit_cpu(indices)
                if not save_coefs:
                    summary_indices.update(indices)
                cpu_count += len(indices)
            results.update(zip(indices, coefficients, strict=True))

        for index, record in enumerate(batch):
            coefficients = results.pop(index)
            target_gene = record["target"]
            if index in summary_indices:
                selected = _celloracle_intersect(record["reggenes"], coefficients.index.values)
                summaries[target_gene] = coefficients.loc[selected]
                continue
            selected = _celloracle_intersect(
                record["reggenes"], coefficients.columns.values
            )
            coefficients = coefficients[selected]
            target_gene = record["target"]
            summaries[target_gene] = stats_from_coefficients(coefficients)
            if save_coefs:
                saved_coefficients[target_gene] = coefficients
        return cpu_count, gpu_count

    iterator = batches
    if verbose:
        try:
            from tqdm.auto import tqdm

            iterator = tqdm(iterator, desc="CellOracle-Fast batches")
        except ImportError:
            pass
    for batch in iterator:
        cpu_count, gpu_count = fit_batch(batch)
        cpu_genes += cpu_count
        gpu_genes += gpu_count

    # As before, a fitting failure does not publish a partially fitted GRN.
    # Summary tables are required output; unsaved bag coefficients have already
    # been released when their batch returned.
    for record in records:
        target_gene = record["target"]
        net.fitted_genes.append(target_gene)
        net.stats_dict[target_gene] = summaries[target_gene]
        if save_coefs:
            net.coefs_dict[target_gene] = saved_coefficients[target_gene]

    return FitReport(
        elapsed_seconds=time.perf_counter() - started,
        fitted_genes=len(net.fitted_genes) - fitted_before,
        failed_genes=len(net.failed_genes) - failed_before,
        gpu_genes=gpu_genes,
        cpu_genes=cpu_genes,
    )
