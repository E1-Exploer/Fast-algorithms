"""Arboreto-Fast: batched stump importances plus GENIE3 / GRNBoost2 backends.

``backend='stumps'`` is the historical depth-1 ExtraTrees-style shared plan.
``backend='genie3'`` is a random-forest regression per target (author defaults:
1000 trees, sqrt features). ``backend='grnboost2'`` is depth-3 subsampled
gradient boosting with arboreto's early-stop window (author default: 5000
trees). ``infer_grn`` still defaults ``n_estimators=100`` for stump callers;
pass 1000 / 5000 explicitly for author-matched GENIE3 / GRNBoost2.
"""

from .ensembles import genie3_importance, grnboost2_importance
from .et import (
    GRNLinks,
    StumpPlan,
    batched_stump_importance,
    extra_trees_stump_importance,
    genie3_et,
    infer_grn,
    make_stump_plan,
    stump_threadpool_workers,
)

__all__ = [
    "GRNLinks",
    "StumpPlan",
    "batched_stump_importance",
    "extra_trees_stump_importance",
    "genie3_et",
    "genie3_importance",
    "grnboost2_importance",
    "infer_grn",
    "make_stump_plan",
    "stump_threadpool_workers",
]
__version__ = "0.2.2"
