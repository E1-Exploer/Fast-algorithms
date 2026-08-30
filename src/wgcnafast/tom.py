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
"""

from __future__ import annotations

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


def _as_adjacency(adj: np.ndarray) -> np.ndarray:
    array = np.array(adj, dtype=np.float64, copy=True, order="C")
    if array.ndim != 2 or array.shape[0] != array.shape[1]:
        raise ValueError("adjacency must be a square matrix")
    array[np.isnan(array)] = 0.0
    np.fill_diagonal(array, 1.0)
    return array


def tom_similarity(
    adj: np.ndarray,
    *,
    tom_type: TOMType = "unsigned",
    tom_denom: TOMDenom = "min",
    suppress_tom_for_zero_adjacencies: bool = False,
    suppress_negative_tom: bool = False,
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
        # the denominator row by row. This removes another n x n allocation.
        gram -= adjacency
        if family == "signed":
            np.abs(gram, out=gram)
        for i in range(adjacency.shape[0]):
            row = adjacency[i]
            if tom_denom == "min":
                base = np.minimum(connectivity[i], connectivity)
            else:
                base = 0.5 * (connectivity[i] + connectivity)
            if family == "unsigned":
                row[:] = base - row
            else:
                row[:] = base - np.abs(row)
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
