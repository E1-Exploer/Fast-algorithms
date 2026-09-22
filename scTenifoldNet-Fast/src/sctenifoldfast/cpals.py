"""Sparse CANDECOMP/PARAFAC ALS matching scTenifoldNet 1.4.

The original ``tensorDecomposition`` materializes a dense
``genes × genes × n_net`` array and then reconstructs every slice only
to average them. ALS only needs MTTKRP products, and the averaged
network is

    A diag(lambda * mean(C)) B^T

so the dense tensor and the full reconstruction are both unnecessary.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import sparse

from .utils import _max_abs


@dataclass(frozen=True)
class CPResult:
    lambdas: np.ndarray
    factors: tuple[np.ndarray, np.ndarray, np.ndarray]
    iterations: int
    converged: bool
    norm_percent: float
    residual: float
    network: np.ndarray


def _as_csr_csc(matrix) -> tuple[sparse.csr_matrix, sparse.csc_matrix]:
    csr = sparse.csr_matrix(matrix, dtype=np.float64)
    return csr, csr.tocsc()


def _normalize_columns(matrix: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    lambdas = np.sum(np.abs(matrix), axis=0)
    lambdas = np.where(lambdas == 0.0, 1.0, lambdas)
    return matrix / lambdas, lambdas


def cp_als_sparse(
    networks: list,
    *,
    rank: int = 5,
    max_iter: int = 25,
    tol: float = 1e-5,
    init: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None,
    seed: int | None = None,
    reconstruct: str = "mean",
    reuse_products: bool = False,
) -> CPResult:
    """CP-ALS on a list of gene × gene (possibly sparse) networks.

    ``init`` should be the same ``rnorm`` factors that scTenifoldNet
    draws after ``set.seed(1)`` if iterate-level parity with R is required.

    ``reuse_products=True`` retains X_k @ B from the C update for the next
    A update. This is algebraically equivalent but changes floating-point
    multiplication order; it is opt-in because it can affect CP stopping
    and downstream decimal rounding. The default preserves the old order.
    """
    if not networks:
        raise ValueError("networks must be non-empty")
    n_net = len(networks)
    n_genes = int(networks[0].shape[0])
    if any(int(net.shape[0]) != n_genes or int(net.shape[1]) != n_genes for net in networks):
        raise ValueError("all networks must be square and the same size")
    if int(rank) < 1:
        raise ValueError("rank must be >= 1")

    pairs = [_as_csr_csc(net) for net in networks]
    tnsr_norm_sq = float(sum(float(csr.multiply(csr).sum()) for csr, _ in pairs))
    tnsr_norm = float(np.sqrt(tnsr_norm_sq))

    if init is None:
        rng = np.random.default_rng(seed)
        A = rng.standard_normal((n_genes, rank))
        B = rng.standard_normal((n_genes, rank))
        C = rng.standard_normal((n_net, rank))
    else:
        A, B, C = (np.array(item, dtype=np.float64, copy=True) for item in init)
        if A.shape != (n_genes, rank) or B.shape != (n_genes, rank) or C.shape != (n_net, rank):
            raise ValueError("init factor shapes do not match the tensor")

    lambdas = np.ones(rank, dtype=np.float64)
    prev_resid = np.inf
    residual = np.inf
    converged = False
    iterations = 0
    cached_products = None

    for iteration in range(int(max_iter)):
        iterations = iteration + 1
        # Mode-1 MTTKRP: sum_k C[k, r] X_k B[:, r]
        gram = (B.T @ B) * (C.T @ C)
        mttkrp = np.zeros((n_genes, rank), dtype=np.float64)
        for k, (csr, _) in enumerate(pairs):
            if cached_products is None:
                mttkrp += csr @ (B * C[k])
            else:
                mttkrp += cached_products[k] * C[k]
        cached_products = None
        tmp = np.linalg.solve(gram.T, mttkrp.T).T
        A, lambdas = _normalize_columns(tmp)

        gram = (A.T @ A) * (C.T @ C)
        mttkrp = np.zeros((n_genes, rank), dtype=np.float64)
        for k, (_, csc) in enumerate(pairs):
            mttkrp += csc.T @ (A * C[k])
        tmp = np.linalg.solve(gram.T, mttkrp.T).T
        B, lambdas = _normalize_columns(tmp)

        gram = (A.T @ A) * (B.T @ B)
        mttkrp = np.zeros((n_net, rank), dtype=np.float64)
        next_products = [] if reuse_products else None
        for k, (csr, _) in enumerate(pairs):
            product = csr @ B
            mttkrp[k] = np.sum(A * product, axis=0)
            if next_products is not None:
                next_products.append(product)
        cached_products = next_products
        del next_products, product
        tmp = np.linalg.solve(gram.T, mttkrp.T).T
        C, lambdas = _normalize_columns(tmp)

        inner = float(np.sum(lambdas * np.sum(C * mttkrp, axis=0)))
        gamma = (A.T @ A) * (B.T @ B) * (C.T @ C)
        est_norm_sq = float(np.sum(np.outer(lambdas, lambdas) * gamma))
        residual = float(np.sqrt(max(tnsr_norm_sq - 2.0 * inner + est_norm_sq, 0.0)))
        if iteration > 0 and tnsr_norm > 0 and abs(residual - prev_resid) / tnsr_norm < tol:
            converged = True
            break
        prev_resid = residual

    cached_products = None
    if reconstruct == "mean":
        mean_c = np.mean(C, axis=0)
        network = (A * (lambdas * mean_c)) @ B.T
    elif reconstruct == "full_mean":
        network = np.zeros((n_genes, n_genes), dtype=np.float64)
        for k in range(n_net):
            network += (A * (lambdas * C[k])) @ B.T
        network /= n_net
    else:
        raise ValueError("reconstruct must be 'mean' or 'full_mean'")

    scale = _max_abs(network)
    if np.isfinite(scale) and scale > 0.0:
        network /= scale
    norm_percent = (1.0 - (residual / tnsr_norm)) * 100.0 if tnsr_norm else 100.0
    return CPResult(
        lambdas=lambdas,
        factors=(A, B, C),
        iterations=iterations,
        converged=converged,
        norm_percent=norm_percent,
        residual=residual,
        network=network,
    )


def tensor_decomposition_fast(
    networks: list,
    *,
    rank: int = 5,
    max_iter: int = 25,
    tol: float = 1e-5,
    n_decimal: int = 1,
    init: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None,
    seed: int | None = None,
    reuse_products: bool = False,
) -> np.ndarray:
    """Drop-in replacement for the X-only branch of ``tensorDecomposition``."""
    result = cp_als_sparse(
        networks,
        rank=rank,
        max_iter=max_iter,
        tol=tol,
        init=init,
        seed=seed,
        reconstruct="mean",
        reuse_products=reuse_products,
    )
    return np.round(result.network, int(n_decimal), out=result.network)
