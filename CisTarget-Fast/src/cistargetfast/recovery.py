"""pySCENIC / ctxcore cisTarget recovery AUC and NES.

Official Φ (``ctxcore.recovery.aucs`` / ``enrichment4features``):

    cutoff = round(auc_threshold * total_genes) - 1
    AUC    = Σ_g w_g · max(cutoff − rank_g, 0) / ((cutoff + 1) · Σ w)
    NES    = (AUC − mean AUC) / sd(AUC)   # NumPy default ddof=0 over features

Rankings are 0-based (0 = best / most expressed). This is the motif-ranking
kernel of pySCENIC cisTarget, not GENIE3. Cell-wise AUCell is
``aucellfast`` (same recovery identity on a cell × gene rank matrix).

Operators: **A** padded gather / clip across features; **B** closed-form
AUC (the recovery curve is not stored); **C** feature tiles.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def derive_rank_cutoff(
    auc_threshold: float,
    total_genes: int,
    rank_threshold: int | None = None,
) -> int:
    """ctxcore ``derive_rank_cutoff`` (R-SCENIC rounding, then minus one)."""
    if not (0.0 < float(auc_threshold) <= 1.0):
        raise ValueError("auc_threshold must be in (0, 1]")
    total_genes = int(total_genes)
    if total_genes < 2:
        raise ValueError("need at least 2 genes")
    if rank_threshold is None:
        rank_threshold = total_genes - 1
    rank_threshold = int(rank_threshold)
    if not (0 < rank_threshold < total_genes):
        raise ValueError("rank_threshold must be in (1, total_genes)")
    rank_cutoff = int(round(float(auc_threshold) * total_genes)) - 1
    if not (0 < rank_cutoff <= rank_threshold):
        raise ValueError("auc_threshold yields a cutoff outside rank_threshold")
    return rank_cutoff


def recovery_auc(
    rankings: np.ndarray,
    weights: np.ndarray,
    *,
    total_genes: int,
    auc_threshold: float = 0.05,
    rank_threshold: int | None = None,
) -> np.ndarray:
    """ctxcore ``aucs``: ``(n_features,)`` normalized recovery AUC."""
    rankings = np.asarray(rankings, dtype=np.float64)
    weights = np.asarray(weights, dtype=np.float64)
    if rankings.ndim != 2:
        raise ValueError("rankings must be features × genes-in-signature")
    if weights.shape != (rankings.shape[1],):
        raise ValueError("weights length must match ranking columns")
    cutoff = derive_rank_cutoff(auc_threshold, total_genes, rank_threshold)
    y_max = float(weights.sum())
    if y_max <= 0.0:
        raise ValueError("weight sum must be > 0")
    max_auc = float(cutoff + 1) * y_max
    clipped = np.clip(cutoff - rankings, 0.0, None)
    return (clipped * weights[None, :]).sum(axis=1) / max_auc


@dataclass(frozen=True)
class CisTargetResult:
    auc: np.ndarray
    nes: np.ndarray
    rank_cutoff: int


def cistarget_auc_nes(
    rankings: np.ndarray,
    weights: np.ndarray,
    *,
    total_genes: int,
    auc_threshold: float = 0.05,
    rank_threshold: int | None = None,
) -> CisTargetResult:
    """``enrichment4features`` AUC + NES without the ranking database I/O."""
    auc = recovery_auc(
        rankings,
        weights,
        total_genes=total_genes,
        auc_threshold=auc_threshold,
        rank_threshold=rank_threshold,
    )
    std = float(auc.std())
    if std == 0.0:
        nes = np.zeros_like(auc)
    else:
        nes = (auc - auc.mean()) / std
    cutoff = derive_rank_cutoff(auc_threshold, total_genes, rank_threshold)
    return CisTargetResult(auc=auc, nes=nes, rank_cutoff=cutoff)
