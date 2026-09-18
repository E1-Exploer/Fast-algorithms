"""Exact-equivalent pcNet backends.

scTenifoldNet 1.4 regresses each gene on the top ``n_comp`` principal
components of all other genes (principal-component regression). The
canonical implementation forms an ``n_cells × (n_genes - 1)`` design
matrix and computes a full economy SVD even when ``n_comp`` is 3.

Algebraically the leave-one-out Gram in *cell* space is a rank-1
downdate of a single precomputed Gram:

    G = X X^T
    G_k = G - x_k x_k^T

Top-``n_comp`` eigenpairs of ``G_k`` recover the same PCR coefficients.
The secular backend computes those eigenpairs from one eigendecomposition
of ``G`` in ``O(n^3 + g n r + n^2 g)`` instead of ``O(g n^2 g)`` SVDs.
"""

from __future__ import annotations

from typing import Literal

import numpy as np
from scipy.linalg import svd as scipy_svd

from .secular import secular_topr_batch
from .utils import (
    Backend,
    cuda_available,
    standardize_like_r,
    validate_counts,
    _max_abs,
    _symmetrize_owned,
)

PostFilter = Literal["none"]


def prior_mask_from_edges(
    prior_network,
    gene_names: np.ndarray,
    n_genes: int,
) -> np.ndarray:
    """Build the 1.4 ``priorGRN`` incidence (duplicate edges are summed)."""
    names = np.asarray(gene_names)
    if names.shape[0] != n_genes:
        raise ValueError("gene_names length must match the number of genes")
    index = {str(name): i for i, name in enumerate(names)}
    mask = np.zeros((n_genes, n_genes), dtype=np.float64)
    if prior_network is None:
        return mask
    array = np.asarray(prior_network)
    if array.ndim == 2 and array.shape == (n_genes, n_genes):
        return np.asarray(array, dtype=np.float64)
    if array.ndim != 2 or array.shape[1] != 2:
        raise ValueError(
            "prior_network must be a two-column edge list "
            "(regulators, targets) or a genes × genes mask"
        )
    for regulator, target in array:
        i = index.get(str(regulator))
        j = index.get(str(target))
        if i is not None and j is not None:
            mask[i, j] += 1.0
    return mask


def apply_prior_soft_constraint(
    network: np.ndarray,
    prior_mask: np.ndarray | None,
    q: float,
) -> np.ndarray:
    """Quantile filter with 1.4 prior-edge restore.

    After scaling, prior edges keep their PCR weight even if they fall
    below the quantile cutoff:

        prior_values = prior_mask * network
        network[abs < q] = 0
        network = network * (prior_values == 0) + prior_values
    """
    out = np.asarray(network, dtype=np.float64)
    if not (0.0 < float(q) < 1.0):
        np.fill_diagonal(out, 0.0)
        return out
    abs_network = np.abs(out)
    threshold = float(np.quantile(abs_network, q))
    prior_values = None
    if prior_mask is not None:
        prior_values = np.asarray(prior_mask, dtype=np.float64) * out
    out = np.where(abs_network < threshold, 0.0, out)
    if prior_values is not None:
        out = out * (prior_values == 0.0) + prior_values
    np.fill_diagonal(out, 0.0)
    return out


def _assemble_network(
    coefficients: np.ndarray,
    *,
    gene_names: np.ndarray | None,
    scale_scores: bool,
    symmetric: bool,
    q: float,
    prior_mask: np.ndarray | None = None,
) -> np.ndarray:
    network = np.asarray(coefficients, dtype=np.float64)
    np.fill_diagonal(network, 0.0)
    if symmetric:
        _symmetrize_owned(network)
    if scale_scores:
        max_abs = _max_abs(network)
        if np.isfinite(max_abs) and max_abs > 0.0:
            network /= max_abs
    # Coefficients are private to pcnet, unlike the public
    # apply_prior_soft_constraint input. Reuse them after finding the exact
    # global quantile; only the owned absolute-value buffer is partitioned.
    if 0.0 < float(q) < 1.0:
        absolute = np.empty(network.shape, dtype=np.float64, order="C")
        np.abs(network, out=absolute)
        threshold = float(np.quantile(absolute, q, overwrite_input=True))
        del absolute
        prior_array = (
            np.asarray(prior_mask, dtype=np.float64) if prior_mask is not None else None
        )
        for start in range(0, network.shape[0], 256):
            block = network[start:start + 256]
            prior_values = (
                prior_array[start:start + 256] * block
                if prior_array is not None else None
            )
            np.copyto(block, 0.0, where=np.abs(block) < threshold)
            if prior_values is not None:
                block *= prior_values == 0.0
                block += prior_values
        np.fill_diagonal(network, 0.0)
    if gene_names is not None:
        network = np.asarray(network)
    return network


def pcr_coefficients_direct(X: np.ndarray, n_comp: int) -> np.ndarray:
    """Per-gene truncated SVD PCR. Matches RSpectra / arma::svd_econ."""
    n_samples, n_genes = X.shape
    coefficients = np.zeros((n_genes, n_genes), dtype=np.float64)
    for k in range(n_genes):
        idx = np.ones(n_genes, dtype=bool)
        idx[k] = False
        design = X[:, idx]
        _u, _s, vt = scipy_svd(design, full_matrices=False, lapack_driver="gesdd")
        components = vt[:n_comp].T
        scores = design @ components
        sq_norms = np.sum(scores * scores, axis=0)
        pc_coef = scores.T @ X[:, k] / sq_norms
        coefficients[k, idx] = components @ pc_coef
    return coefficients


def pcr_coefficients_loo(X: np.ndarray, n_comp: int) -> np.ndarray:
    """Leave-one-out cell-space Gram + dense Hermitian eigensolve."""
    n_samples, n_genes = X.shape
    gram = X @ X.T
    coefficients = np.zeros((n_genes, n_genes), dtype=np.float64)
    for k in range(n_genes):
        xk = X[:, k]
        leave_one = gram - np.outer(xk, xk)
        values, vectors = np.linalg.eigh(leave_one)
        vectors = vectors[:, -n_comp:]
        values = values[-n_comp:]
        weights = (vectors.T @ xk) / values
        full = X.T @ (vectors @ weights)
        full[k] = 0.0
        coefficients[k] = full
    return coefficients


def pcr_coefficients_secular(
    X: np.ndarray,
    n_comp: int,
    *,
    n_jobs: int | None = None,
) -> np.ndarray:
    """One eigendecomposition of G, then secular rank-1 downdates."""
    gram = X @ X.T
    values, basis = np.linalg.eigh(gram)
    values = values[::-1].copy()
    basis = np.ascontiguousarray(basis[:, ::-1])
    coordinates = basis.T @ X
    mus, vecs = secular_topr_batch(values, coordinates, n_comp, n_jobs=n_jobs)
    # vecs: (n, r, g) in the eigenbasis of G
    # U_k = Q V_k ; alpha_k = (V_k^T z_k) / mu_k
    alpha = np.einsum("nrk,nk->rk", vecs, coordinates) / mus
    reduced = np.einsum("nrk,rk->nk", vecs, alpha)
    cells = basis @ reduced
    # Row k is the PCR coefficient vector of target gene k.
    coefficients = cells.T @ X
    np.fill_diagonal(coefficients, 0.0)
    return coefficients


def pcr_coefficients_gpu(
    X: np.ndarray,
    n_comp: int,
    *,
    chunk: int = 32,
    device: str | int = "cuda",
) -> np.ndarray:
    """Batched leave-one-out Gram eigensolve on CUDA (float64)."""
    if not cuda_available():
        raise RuntimeError("CUDA is unavailable")
    import torch

    torch_device = torch.device(device)
    data = torch.as_tensor(X, dtype=torch.float64, device=torch_device)
    gram = data @ data.T
    n_genes = data.shape[1]
    coefficients = np.zeros((n_genes, n_genes), dtype=np.float64)
    for start in range(0, n_genes, int(chunk)):
        stop = min(start + int(chunk), n_genes)
        ids = torch.arange(start, stop, device=torch_device)
        targets = data[:, ids].T
        leave_one = gram.unsqueeze(0) - targets.unsqueeze(2) * targets.unsqueeze(1)
        values, vectors = torch.linalg.eigh(leave_one)
        vectors = vectors[:, :, -n_comp:]
        values = values[:, -n_comp:]
        weights = (vectors.transpose(1, 2) @ targets.unsqueeze(-1)).squeeze(-1) / values
        full = torch.einsum("ng,bnr,br->bg", data, vectors, weights)
        full[torch.arange(stop - start, device=torch_device), ids] = 0.0
        coefficients[start:stop] = full.detach().cpu().numpy()
    return coefficients


def select_pcnet_backend(
    backend: Backend,
    *,
    n_samples: int,
    n_genes: int,
    n_comp: int,
    allow_gpu: bool = True,
) -> str:
    requested = str(backend).lower()
    if requested not in {"auto", "direct", "loo", "secular", "gpu"}:
        raise ValueError("backend must be auto, direct, loo, secular, or gpu")
    if requested != "auto":
        if requested == "gpu" and not cuda_available():
            raise RuntimeError("backend='gpu' requested but CUDA is unavailable")
        return requested
    # Secular wins when many genes share one small cell-space Gram.
    if n_genes >= 2 * n_samples and n_samples >= 16:
        return "secular"
    if (
        allow_gpu
        and cuda_available()
        and n_samples <= 800
        and n_genes >= 64
    ):
        return "gpu"
    # Official nCells=500: one 500×500 eigh + secular beats 400 leave-one
    # eigensolves, and avoids a ThreadPool×CUDA lazy-init race.
    if n_samples >= 16 and n_samples <= 800 and n_genes * n_samples >= 20_000:
        return "secular"
    if n_genes * n_samples >= 20_000:
        return "loo"
    return "direct"


def pcnet(
    X: np.ndarray,
    *,
    n_comp: int = 3,
    scale_scores: bool = True,
    symmetric: bool = False,
    q: float = 0.0,
    prior_network=None,
    backend: Backend = "auto",
    gene_names: np.ndarray | None = None,
    gpu_chunk: int = 32,
    device: str | int = "cuda",
    n_jobs: int | None = None,
    allow_gpu: bool = True,
) -> tuple[np.ndarray, str]:
    """scTenifoldNet-equivalent principal-component network.

    Parameters
    ----------
    X
        Count (or already non-negative) matrix, **genes × cells**, matching
        ``scTenifoldNet::pcNet``.
    prior_network
        Optional two-column edge list ``(regulator, target)`` or a genes ×
        genes mask. Used only when ``0 < q < 1``, as in 1.4: prior edges
        keep their scaled PCR weight through the quantile filter.
    """
    counts = validate_counts(X, n_comp)
    if gene_names is None and getattr(X, "index", None) is not None:
        gene_names = np.asarray(X.index)
    elif gene_names is None:
        try:
            import pandas as pd

            if isinstance(X, pd.DataFrame):
                gene_names = np.asarray(X.index)
        except ImportError:
            gene_names = None

    standardized = standardize_like_r(np.asarray(counts))
    selected = select_pcnet_backend(
        backend,
        n_samples=standardized.shape[0],
        n_genes=standardized.shape[1],
        n_comp=int(n_comp),
        allow_gpu=bool(allow_gpu),
    )
    if selected == "direct":
        coefficients = pcr_coefficients_direct(standardized, int(n_comp))
    elif selected == "loo":
        coefficients = pcr_coefficients_loo(standardized, int(n_comp))
    elif selected == "secular":
        coefficients = pcr_coefficients_secular(
            standardized, int(n_comp), n_jobs=n_jobs
        )
    else:
        coefficients = pcr_coefficients_gpu(
            standardized, int(n_comp), chunk=gpu_chunk, device=device
        )
    prior_mask = None
    if prior_network is not None:
        names = gene_names
        if names is None:
            names = np.array([f"g{i}" for i in range(counts.shape[0])], dtype=object)
        prior_mask = prior_mask_from_edges(prior_network, names, counts.shape[0])
    network = _assemble_network(
        coefficients,
        gene_names=gene_names,
        scale_scores=scale_scores,
        symmetric=symmetric,
        q=float(q),
        prior_mask=prior_mask,
    )
    return network, selected
