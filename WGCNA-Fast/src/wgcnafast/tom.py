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

Version 0.2.2 bounds normalization scratch across all workers. Each block
retains the previous arithmetic order, including type-2 and suppression
semantics; the input and dense Gram remain separate owned arrays.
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
    """Worker limit for row-block normalization.

    Host logical cores (``os.cpu_count()``), capped so each chunk has at
    least 32 rows. Never a hardcoded 8. ``WGCNAFAST_TOM_JOBS`` overrides.
    The shared workspace may reduce the number of workers further.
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
    # Bound the boolean mask even for a large dense adjacency.
    rows = max(1, 1_048_576 // max(1, array.shape[1]))
    for start in range(0, array.shape[0], rows):
        block = array[start:start + rows]
        block[np.isnan(block)] = 0.0
    np.fill_diagonal(array, 1.0)
    return array


def _normalise_block(
    gram: np.ndarray,
    adjacency: np.ndarray,
    connectivity: np.ndarray,
    tom_denom: str,
    family: str,
    form2: bool,
    suppress_zero: bool,
    suppress_negative: bool,
    start: int,
    stop: int,
) -> None:
    """Write a disjoint output block with the original operation order."""
    rows = adjacency[start:stop]
    out = gram[start:stop]
    k_rows = connectivity[start:stop, None]
    if tom_denom == "min":
        denom = np.minimum(k_rows, connectivity)
    else:
        denom = np.add(k_rows, connectivity)
        denom *= 0.5
    if family == "unsigned":
        denom -= rows
    else:
        denom -= np.abs(rows)

    if form2:
        valid = denom > 1.0
        denom -= 1.0
        np.subtract(out, 2.0 * rows, out=out)
        np.divide(out, denom, out=out, where=valid)
        np.logical_not(valid, out=valid)
        out[valid] = 0.0
        out += rows
        if family == "signed":
            np.abs(out, out=out)
        out *= 0.5
    else:
        out -= rows
        if family == "signed":
            np.abs(out, out=out)
        local = np.arange(stop - start)
        denom[local, np.arange(start, stop)] = 1.0
        np.divide(out, denom, out=out)

    if family != "unsigned":
        if suppress_zero:
            out[rows <= 0.0] = 0.0
        if family == "signed Nowick" and suppress_negative:
            out[out < 0.0] = 0.0


def _normalise_chunks(
    gram, adjacency, connectivity, tom_denom, family, form2,
    suppress_zero, suppress_negative, n_jobs, working_bytes,
):
    n = adjacency.shape[0]
    if not n:
        return
    requested = tom_threadpool_workers(n) if n_jobs is None else max(1, min(int(n_jobs), n))
    # Denominator, elementwise operands and masks fit within this estimate.
    # Inputs and final dense output are excluded; one row is the minimum block.
    bytes_per_row = max(1, n * 32)
    workers = min(requested, max(1, working_bytes // bytes_per_row))
    block_rows = max(1, min((n + workers - 1) // workers,
                            working_bytes // (workers * bytes_per_row)))
    spans = [(start, min(n, start + block_rows)) for start in range(0, n, block_rows)]

    def run(span):
        _normalise_block(
            gram, adjacency, connectivity, tom_denom, family, form2,
            suppress_zero, suppress_negative, *span,
        )

    if workers <= 1 or len(spans) <= 1:
        for span in spans:
            run(span)
    else:
        with ThreadPoolExecutor(max_workers=min(workers, len(spans))) as pool:
            for _ in pool.map(run, spans):
                pass


def tom_similarity(
    adj: np.ndarray,
    *,
    tom_type: TOMType = "unsigned",
    tom_denom: TOMDenom = "min",
    suppress_tom_for_zero_adjacencies: bool = False,
    suppress_negative_tom: bool = False,
    n_jobs: int | None = None,
    working_memory_mb: float = 64.0,
) -> np.ndarray:
    """WGCNA-equivalent topological overlap from an adjacency matrix.

    ``working_memory_mb`` is shared normalization scratch in MiB, excluding
    the input, private adjacency, Gram/output, BLAS workspace and connectivity
    calculation. One row is the minimum block; it is not a process RSS cap.
    """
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

    if not np.isfinite(working_memory_mb) or working_memory_mb <= 0:
        raise ValueError("working_memory_mb must be positive and finite")
    working_bytes = max(1, int(float(working_memory_mb) * 1024 * 1024))
    adjacency = _as_adjacency(adj)
    n = adjacency.shape[0]
    check_rows = max(1, 1_048_576 // max(1, n))
    has_negative = any(
        np.any(adjacency[start:start + check_rows] < 0.0)
        for start in range(0, n, check_rows)
    )
    connectivity = np.abs(adjacency).sum(axis=0) if has_negative else adjacency.sum(axis=0)
    gram = adjacency @ adjacency.T
    _normalise_chunks(
        gram, adjacency, connectivity, tom_denom,
        tom_type.replace(" 2", ""), tom_type.endswith(" 2"),
        suppress_tom_for_zero_adjacencies, suppress_negative_tom,
        n_jobs, working_bytes,
    )
    np.fill_diagonal(gram, 1.0)
    return gram
