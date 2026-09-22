"""pySCENIC / ctxcore cisTarget recovery AUC and NES.

Official Φ (``ctxcore.recovery.aucs`` / ``enrichment4features``):

    cutoff = round(auc_threshold * total_genes) - 1
    AUC    = Σ_g w_g · max(cutoff − rank_g, 0) / ((cutoff + 1) · Σ w)
    NES    = (AUC − mean AUC) / sd(AUC)   # NumPy default ddof=0 over features

Rankings are 0-based (0 = best motif/track rank). This is the motif-ranking
kernel of pySCENIC cisTarget, not GENIE3. Cell-wise AUCell is
``aucellfast`` (same recovery identity on a cell × gene rank matrix).

The single-signature entry points retain their original behavior. A
``CisTargetPlan`` shares clipping across overlapping signatures and processes
motif/track rows in bounded blocks. Neither path constructs a recovery curve.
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


class CisTargetPlan:
    """Prepare several signatures against one motif-ranking column order.

    ``gene_sets`` contains one integer column-index vector per signature.
    Optional ``weights`` contains equally sized weight vectors; the default
    is one per member. Repeated members remain separate weighted terms, and
    the denominator uses the original sum of those weights, just as in
    ``recovery_auc``. Input vectors are copied during preparation.

    ``total_genes`` is the ORIGINAL ranking database universe, even when the
    supplied ranking matrix contains only a subset of its columns. It must
    not be replaced by the number of matched or unique signature members.
    """

    def __init__(
        self,
        gene_sets,
        weights=None,
        *,
        total_genes: int,
        auc_threshold: float = 0.05,
        rank_threshold: int | None = None,
    ):
        self.rank_cutoff = derive_rank_cutoff(auc_threshold, total_genes, rank_threshold)
        self.total_genes = int(total_genes)
        sets = list(gene_sets)
        if not sets:
            raise ValueError("at least one gene set is required")
        supplied_weights = None if weights is None else list(weights)
        if supplied_weights is not None and len(supplied_weights) != len(sets):
            raise ValueError("weights must contain one vector per gene set")
        members, member_weights, normalizers = [], [], []
        for index, genes in enumerate(sets):
            genes = np.asarray(genes)
            if genes.ndim != 1 or genes.size == 0 or genes.dtype.kind not in "iu":
                raise ValueError("gene sets must contain nonempty integer index vectors")
            if np.any(genes < 0):
                raise ValueError("gene indices must be nonnegative")
            if int(genes.max()) > np.iinfo(np.intp).max:
                raise ValueError("gene indices exceed the native index range")
            values = (np.ones(genes.size, dtype=np.float64) if supplied_weights is None
                      else np.asarray(supplied_weights[index], dtype=np.float64))
            if values.shape != genes.shape:
                raise ValueError("weights length must match each gene set")
            weight_sum = float(values.sum())
            if weight_sum <= 0.0:
                raise ValueError("weight sum must be > 0")
            members.append(genes.astype(np.intp, copy=True))
            member_weights.append(values.copy())
            normalizers.append(float(self.rank_cutoff + 1) * weight_sum)
        flat = np.concatenate(members)
        self.targets = np.unique(flat)
        self.members = np.searchsorted(self.targets, flat)
        self.offsets = np.r_[0, np.cumsum([len(part) for part in members])]
        self.weights = np.concatenate(member_weights)
        self.normalizers = np.asarray(normalizers)
        for values in (self.targets, self.members, self.offsets, self.weights, self.normalizers):
            values.flags.writeable = False

    def score(self, rankings, *, block_size: int = 256, preselected: bool = False) -> CisTargetResult:
        """Return AUC and NES arrays of shape ``motifs × signatures``.

        By default, rankings retain the column order used by ``gene_sets``.
        With ``preselected=True``, their columns must instead correspond
        exactly to ``self.targets``, in that order. This permits database I/O
        to read only the union of signature genes. Rankings must retain their
        original zero-based database ranks; this function never reranks them.

        A NumPy memmap is supported. At most ``block_size`` motif rows are
        converted to float64 at once. Temporary recovery storage is bounded
        by that block size times the unique and actual member counts. The
        final motif-by-signature AUC and NES arrays remain resident; their
        normalization also uses output-sized temporary storage. NES is
        normalized over ALL motif rows after scoring, never within blocks.
        """
        rankings = np.asanyarray(rankings)
        if rankings.ndim != 2:
            raise ValueError("rankings must be motifs x genes")
        if not isinstance(block_size, (int, np.integer)) or block_size < 1:
            raise ValueError("block_size must be a positive integer")
        if preselected:
            if rankings.shape[1] != self.targets.size:
                raise ValueError("preselected columns must match plan.targets")
        elif self.targets[-1] >= rankings.shape[1]:
            raise ValueError("gene index outside the ranking matrix")
        # Each complete motif column must be contiguous, just as the original
        # single-signature result. A strided motif-axis mean/std can accumulate
        # differently and turn a nonzero constant's zero NES into +/-1.
        auc = np.empty((rankings.shape[0], self.normalizers.size), dtype=np.float64, order="F")
        for start in range(0, rankings.shape[0], block_size):
            stop = min(start + block_size, rankings.shape[0])
            selected = (rankings[start:stop] if preselected
                        else rankings[start:stop, self.targets])
            clipped = np.array(selected, dtype=np.float64, copy=True)
            np.subtract(self.rank_cutoff, clipped, out=clipped)
            np.clip(clipped, 0.0, None, out=clipped)
            contributions = clipped[:, self.members]
            contributions *= self.weights
            auc[start:stop] = (np.add.reduceat(contributions, self.offsets[:-1], axis=1)
                               / self.normalizers)
        # Keep the motif axis complete for each signature's normalization.
        std = auc.std(axis=0)
        nes = np.zeros_like(auc)
        np.divide(auc - auc.mean(axis=0), std, out=nes, where=std != 0.0)
        return CisTargetResult(auc=auc, nes=nes, rank_cutoff=self.rank_cutoff)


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
