"""Exact TOM from adjacency, matching WGCNA 1.74 ``TOMsimilarity``.

WGCNA already calls BLAS ``dsyrk`` for ``A Aᵀ``, then a C double loop
writes every pair. The cubic product is the whole algorithm; the C loop
is an ``O(n²)`` scalar walk that hides the closed form

    unsigned:  (A Aᵀ − A) / (min(k) − A)
    signed:    |A Aᵀ − A| / (min(k) − |A|)

with ``k_i = ∑_j |A_ij|`` after forcing ``diag(A) = 1``.

This module evaluates that formula with one GEMM and broadcasted
normalization. Complexity is the same ``O(n³)`` BLAS product, without
the interpreter/C pair loop and without an extra dense scratch copy
beyond the product itself.

Version 0.2.1 replaces the remaining Python row walk with chunked
broadcasts on ``os.cpu_count()`` workers (never a hardcoded 8). Extra
memory is ``chunk × n``, not another full ``n × n``.
"""

from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor
from typing import Literal

import numpy as np

TOMType = Literal[
    "unsigned",
    "signed",
    "signed Nowick",
    "unsigned 2",
    "signed 2",
    "signed Nowick 2",
]
TOMDenom = Literal["min", "mean"]


def tom_threadpool_workers(n: int) -> int:
    """Row-chunk workers for the in-place denominator fill.

    Host logical cores (``os.cpu_count()``), capped so each chunk has at
    least 32 rows. Never a hardcoded 8. ``WGCNAFAST_TOM_JOBS`` overrides.
    """
    n_i = int(n)
    if n_i <= 0:
        return 0
    raw = os.environ.get("WGCNAFAST_TOM_JOBS")
    if raw is not None and raw != "":
        try:
            host = int(raw)
        except (TypeError, ValueError):
            host = os.cpu_count() or 1
    else:
        host = os.cpu_count() or 1
    max_by_chunk = max(1, (n_i + 31) // 32)
    return max(1, min(int(host), max_by_chunk, n_i))


def _as_adjacency(adj: np.ndarray) -> np.ndarray:
    array = np.array(adj, dtype=np.float64, copy=True, order="C")
    if array.ndim != 2 or array.shape[0] != array.shape[1]:
        raise ValueError("adjacency must be a square matrix")
    array[np.isnan(array)] = 0.0
    np.fill_diagonal(array, 1.0)
    return array


def _fill_denom_block(
    adjacency: np.ndarray,
    connectivity: np.ndarray,
    tom_denom: str,
    family: str,
    start: int,
    stop: int,
) -> None:
    rows = adjacency[start:stop]
    k_block = connectivity[start:stop, None]
    if tom_denom == "min":
        base = np.minimum(k_block, connectivity)
    else:
        base = 0.5 * (k_block + connectivity)
    if family == "unsigned":
        np.subtract(base, rows, out=rows)
    else:
        np.subtract(base, np.abs(rows), out=rows)


def _write_denominator_inplace(
    adjacency: np.ndarray,
    connectivity: np.ndarray,
    tom_denom: str,
    family: str,
    n_jobs: int | None,
) -> None:
    n = adjacency.shape[0]
    workers = tom_threadpool_workers(n) if n_jobs is None else max(1, min(int(n_jobs), n))
    if workers <= 1 or n < 64:
        _fill_denom_block(adjacency, connectivity, tom_denom, family, 0, n)
        return
    bounds = np.linspace(0, n, workers + 1, dtype=np.int64)
    spans = [
        (int(bounds[i]), int(bounds[i + 1]))
        for i in range(workers)
        if int(bounds[i + 1]) > int(bounds[i])
    ]
    if len(spans) <= 1:
        _fill_denom_block(adjacency, connectivity, tom_denom, family, 0, n)
        return
    with ThreadPoolExecutor(max_workers=len(spans)) as pool:
        futs = [
            pool.submit(
                _fill_denom_block,
                adjacency,
                connectivity,
                tom_denom,
                family,
                start,
                stop,
            )
            for start, stop in spans
        ]
        for fut in futs:
            fut.result()


def tom_similarity(
    adj: np.ndarray,
    *,
    tom_type: TOMType = "unsigned",
    tom_denom: TOMDenom = "min",
    suppress_tom_for_zero_adjacencies: bool = False,
    suppress_negative_tom: bool = False,
    n_jobs: int | None = None,
) -> np.ndarray:
    """WGCNA-equivalent topological overlap from an adjacency matrix."""
    if tom_type not in {
        "unsigned",
        "signed",
        "signed Nowick",
        "unsigned 2",
        "signed 2",
        "signed Nowick 2",
    }:
        raise ValueError(f"invalid tom_type: {tom_type}")
    if tom_denom not in {"min", "mean"}:
        raise ValueError("tom_denom must be 'min' or 'mean'")

    adjacency = _as_adjacency(adj)
    connectivity = (
        np.abs(adjacency).sum(axis=0)
        if np.any(adjacency < 0.0)
        else adjacency.sum(axis=0)
    )
    gram = adjacency @ adjacency.T

    form2 = tom_type.endswith(" 2")
    family = tom_type.replace(" 2", "")

    reuse_adjacency = (
        not form2
        and (family == "unsigned" or not suppress_tom_for_zero_adjacencies)
    )
    if reuse_adjacency:
        # Once the numerator is formed, the private adjacency copy can become
        # the denominator. Chunked broadcasts replace the 0.2.0 Python row loop.
        gram -= adjacency
        if family == "signed":
            np.abs(gram, out=gram)
        _write_denominator_inplace(
            adjacency, connectivity, tom_denom, family, n_jobs
        )
        np.fill_diagonal(adjacency, 1.0)
        np.divide(gram, adjacency, out=gram)
        if family == "signed Nowick" and suppress_negative_tom:
            gram[gram < 0.0] = 0.0
        np.fill_diagonal(gram, 1.0)
        return gram

    if tom_denom == "min":
        denom = np.minimum.outer(connectivity, connectivity)
    else:
        denom = np.add.outer(connectivity, connectivity)
        denom *= 0.5

    if family == "unsigned":
        denom -= adjacency
        if form2:
            valid = denom > 1.0
            denom -= 1.0
            np.subtract(gram, 2.0 * adjacency, out=gram)
        else:
            gram -= adjacency
    else:
        denom -= np.abs(adjacency)
        if form2:
            valid = denom > 1.0
            denom -= 1.0
            np.subtract(gram, 2.0 * adjacency, out=gram)
        else:
            gram -= adjacency
            if family == "signed":
                np.abs(gram, out=gram)

    if form2:
        np.divide(gram, denom, out=gram, where=valid)
        np.logical_not(valid, out=valid)
        gram[valid] = 0.0
        gram += adjacency
        if family == "signed":
            np.abs(gram, out=gram)
        gram *= 0.5
    else:
        # With diag(A)=1, every off-diagonal denominator is >=1. Only an
        # isolated diagonal can be zero, and the diagonal is overwritten.
        np.fill_diagonal(denom, 1.0)
        np.divide(gram, denom, out=gram)

    if family != "unsigned":
        if suppress_tom_for_zero_adjacencies:
            gram[adjacency <= 0.0] = 0.0
        if family == "signed Nowick" and suppress_negative_tom:
            gram[gram < 0.0] = 0.0

    if family == "unsigned" and suppress_tom_for_zero_adjacencies:
        # C only applies this flag on signed / Nowick paths; keep unsigned exact.
        pass

    np.fill_diagonal(gram, 1.0)
    return gram
