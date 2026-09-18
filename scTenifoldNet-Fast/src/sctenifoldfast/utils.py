"""Shared helpers for scTenifoldNet-Fast."""

from __future__ import annotations

from typing import Literal

import numpy as np

Backend = Literal["auto", "direct", "loo", "secular", "gpu"]


def _take_rows(array: np.ndarray, indices: np.ndarray) -> np.ndarray:
    """Reuse an already ordered input, retaining the old C-contiguous layout."""
    if np.array_equal(indices, np.arange(array.shape[0])):
        return np.ascontiguousarray(array)
    return np.ascontiguousarray(array[indices])


def _take_square(array: np.ndarray, indices: np.ndarray) -> np.ndarray:
    if np.array_equal(indices, np.arange(array.shape[0])):
        return np.ascontiguousarray(array)
    return np.ascontiguousarray(array[np.ix_(indices, indices)])


def _max_abs(array: np.ndarray) -> float:
    """The same maximum without an array-sized absolute-value temporary."""
    if array.size == 0:
        return float(np.max(np.abs(array)))
    value = 0.0
    for start in range(0, array.shape[0], 256):
        value = float(np.maximum(value, np.max(np.abs(array[start:start + 256]))))
    return value


def _symmetrize_owned(array: np.ndarray) -> np.ndarray:
    """Apply 0.5 * (A + A.T) to an owned array with bounded scratch.

    Evaluate both operand orders before overwriting either block, exactly as
    the full expression does. This helper must not receive a caller's array.
    """
    n = array.shape[0]
    for i in range(0, n, 256):
        for j in range(i, n, 256):
            upper = array[i:i + 256, j:j + 256]
            lower = array[j:j + 256, i:i + 256]
            summed = upper + lower.T
            if i != j:
                lower[:] = 0.5 * (lower + upper.T)
            upper[:] = 0.5 * summed
    return array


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


def standardize_like_r(X: np.ndarray) -> np.ndarray:
    """Match R ``scale(t(X))``: cells × genes, column mean / sample sd."""
    cells_by_genes = np.asarray(X, dtype=np.float64).T
    if cells_by_genes.ndim != 2:
        raise ValueError("X must be two-dimensional (genes × cells)")
    mu = cells_by_genes.mean(axis=0)
    sd = cells_by_genes.std(axis=0, ddof=1)
    if np.any(sd == 0) or not np.all(np.isfinite(sd)):
        raise ValueError("at least one gene has zero or non-finite sample variance")
    return np.ascontiguousarray((cells_by_genes - mu) / sd, dtype=np.float64)


def validate_counts(X: np.ndarray, n_comp: int) -> np.ndarray:
    array = np.asarray(X)
    if array.ndim != 2:
        raise ValueError("X must be genes × cells")
    if array.shape[0] < 3 or array.shape[1] < 2:
        raise ValueError("X is too small for pcNet")
    if int(n_comp) < 2:
        raise ValueError(f"n_comp must be >= 2. Got: {n_comp}")
    if int(n_comp) >= array.shape[0]:
        raise ValueError(
            f"n_comp must be < number of genes ({array.shape[0]}). Got: {n_comp}"
        )
    row_sums = np.asarray(array.sum(axis=1)).reshape(-1)
    if not np.all(row_sums > 0):
        raise ValueError(
            "Input matrix contains genes with zero row sums. "
            "Please apply quality control to remove low-abundance genes."
        )
    return array
