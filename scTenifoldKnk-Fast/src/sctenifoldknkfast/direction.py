"""scTenifoldKnk 1.1 direction filter and virtual knockout.

``strictDirection`` keeps the larger-magnitude direction of each gene
pair and mixes it with the original matrix:

    S[|S| < |Sᵀ|] ← 0
    O = (1 − λ) X + λ S

The R implementation assigns element-wise. The same rule uses
block-local boolean masks on ``|X|`` versus ``|Xᵀ|``. Ties (equal magnitude,
including the diagonal) are kept, matching the strict ``<``.

Default Knk ``nc_lambda = 0`` returns ``X`` unchanged.
"""

from __future__ import annotations

import numpy as np


def strict_direction(network: np.ndarray, lambda_mix: float = 0.0) -> np.ndarray:
    """Vectorized ``scTenifoldKnk:::strictDirection``."""
    matrix = np.asarray(network, dtype=np.float64)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        raise ValueError("network must be square")
    lam = float(lambda_mix)
    if lam == 0.0:
        return np.array(matrix, dtype=np.float64, copy=True)
    if not (0.0 <= lam <= 1.0):
        raise ValueError("lambda_mix must be in [0, 1]")
    # Keep the original element-wise arithmetic, but bound its temporaries.
    # A whole-matrix abs / comparison / mixture otherwise needs several n²
    # buffers in addition to the returned network.
    result = np.empty_like(matrix)
    for start in range(0, matrix.shape[0], 128):
        rows = slice(start, start + 128)
        block = matrix[rows]
        kept = np.where(np.abs(block) < np.abs(matrix.T[rows]), 0.0, block)
        if lam == 1.0:
            result[rows] = kept
        else:
            result[rows] = (1.0 - lam) * block + lam * kept
    return result


def apply_knockout(
    wild_type: np.ndarray,
    gene_ko: str,
    gene_names: np.ndarray,
) -> np.ndarray:
    """Zero the knockout gene's outgoing row, as in Knk 1.1 ``KO[gKO,] <- 0``."""
    network = np.array(wild_type, dtype=np.float64, copy=True)
    names = [str(name) for name in np.asarray(gene_names)]
    if str(gene_ko) not in names:
        raise ValueError(f"{gene_ko} is not present in the gene names")
    if network.shape[0] != len(names):
        raise ValueError("gene_names length must match the network")
    network[names.index(str(gene_ko)), :] = 0.0
    return network
