"""AUCell-Fast: batched recovery AUC matching pySCENIC / ctxcore."""

from .auc import (
    AUCellPlan,
    aucell,
    aucell_from_ranks,
    aucell_thread_count,
    derive_rank_cutoff,
    rank_expression,
)

__all__ = [
    "AUCellPlan",
    "aucell",
    "aucell_from_ranks",
    "aucell_thread_count",
    "derive_rank_cutoff",
    "rank_expression",
]
__version__ = "0.2.1"
