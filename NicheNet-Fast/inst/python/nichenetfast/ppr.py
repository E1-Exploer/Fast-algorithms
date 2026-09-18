"""Batched personalized PageRank for NicheNet ligand→TF construction.

Matches igraph `page_rank(algo='prpack', directed=TRUE, personalized=E,
damping=delta)` in the large-iteration limit. Dangling nodes teleport
according to the personalization vector (standard Google construction).

Not bit-identical to prpack (different linear solver). Validate by
Pearson / max relative error against igraph on the same adjacency.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse

_torch = None


def _torch_mod():
    global _torch
    if _torch is None:
        try:
            import torch

            _torch = torch
        except ImportError:
            _torch = False
    return None if _torch is False else _torch


def _row_normalize(adj: sparse.csr_matrix) -> tuple[sparse.csr_matrix, np.ndarray]:
    """Row-stochastic transition; returns (P, dangling_mask)."""
    adj = sparse.csr_matrix(adj, dtype=np.float64)
    out = np.asarray(adj.sum(axis=1)).ravel()
    dangling = out == 0
    out_safe = out.copy()
    out_safe[dangling] = 1.0
    P = sparse.diags(1.0 / out_safe) @ adj
    return P.tocsr(), dangling.astype(bool)


def ppr_batch(
    adj,
    seeds,
    *,
    damping: float = 0.5,
    tol: float = 1e-12,
    max_iter: int = 200,
    backend: str = "cpu",
) -> np.ndarray:
    """Personalized PageRank for many seeds.

    Parameters
    ----------
    adj : (n, n) scipy sparse, adj[i,j] = weight of directed edge i -> j
    seeds : (n, n_seeds) dense, non-negative personalization (will be L1-normalized)
    damping : igraph `damping` (probability of following an edge)

    Returns
    -------
    p : (n_seeds, n) dense PageRank vectors (rows sum to 1)
    """
    if backend == "gpu":
        return _ppr_gpu(adj, seeds, damping=damping, tol=tol, max_iter=max_iter)
    return _ppr_cpu(adj, seeds, damping=damping, tol=tol, max_iter=max_iter)


def _ppr_cpu(adj, seeds, *, damping, tol, max_iter) -> np.ndarray:
    P, dangling = _row_normalize(adj)
    PT = P.T.tocsr()
    V = np.asarray(seeds, dtype=np.float64)
    if V.ndim == 1:
        V = V[:, None]
    # L1 normalize columns
    col = V.sum(axis=0)
    col[col == 0] = 1.0
    V = V / col
    n, n_seeds = V.shape
    p = V.copy()
    d = float(damping)
    # Reuse one temporary instead of materializing each dense expression.
    scratch = np.empty_like(V)
    has_dangling = bool(dangling.any())
    dang = dangling.astype(np.float64)
    for _ in range(max_iter):
        p_new = PT @ p
        if has_dangling:
            dang_mass = dang @ p
            np.multiply(V, dang_mass, out=scratch)
            scratch *= d
        else:
            scratch.fill(0.0)
        p_new *= d
        p_new += scratch
        np.multiply(V, 1.0 - d, out=scratch)
        p_new += scratch
        np.subtract(p_new, p, out=scratch)
        np.abs(scratch, out=scratch)
        delta = scratch.max()
        p = p_new
        if delta < tol:
            break
    return p.T.copy()


def _ppr_gpu(adj, seeds, *, damping, tol, max_iter) -> np.ndarray:
    torch = _torch_mod()
    if torch is None or not torch.cuda.is_available():
        raise RuntimeError("GPU backend requested but torch.cuda is not available")
    P, dangling = _row_normalize(adj)
    device = torch.device("cuda")
    # coalesced COO for torch.sparse
    coo = P.T.tocoo()
    idx = torch.as_tensor(
        np.vstack([coo.row, coo.col]), dtype=torch.int64, device=device
    )
    val = torch.as_tensor(coo.data, dtype=torch.float64, device=device)
    n = P.shape[0]
    PT = torch.sparse_coo_tensor(idx, val, (n, n), dtype=torch.float64, device=device)
    PT = PT.coalesce()
    V = torch.as_tensor(np.array(seeds, dtype=np.float64, copy=True), dtype=torch.float64, device=device)
    if V.ndim == 1:
        V = V.unsqueeze(1)
    col = V.sum(dim=0)
    col = torch.where(col == 0, torch.ones_like(col), col)
    V = V / col
    p = V.clone()
    d = float(damping)
    dang = torch.as_tensor(dangling.astype(np.float64), dtype=torch.float64, device=device)
    for _ in range(max_iter):
        walk = torch.sparse.mm(PT, p)
        dang_mass = dang @ p
        p_new = d * walk + d * (V * dang_mass) + (1.0 - d) * V
        delta = (p_new - p).abs().max().item()
        p = p_new
        if delta < tol:
            break
    return p.T.detach().cpu().numpy()
