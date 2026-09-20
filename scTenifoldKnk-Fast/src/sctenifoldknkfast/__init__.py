"""scTenifoldKnk-Fast public API."""

from .direction import apply_knockout, strict_direction
from .manifold_knk import manifold_alignment_knk
from .pipeline import (
    KnkResult,
    knockout_tensor_network,
    knockout_threadpool_workers,
    sc_tenifold_knk,
    sc_tenifold_knk_many,
)
from .preprocess import (
    cpm_normalization,
    make_networks,
    make_networks_threadpool_workers,
    sc_qc,
)

__all__ = [
    "KnkResult",
    "apply_knockout",
    "cpm_normalization",
    "knockout_threadpool_workers",
    "knockout_tensor_network",
    "make_networks",
    "make_networks_threadpool_workers",
    "manifold_alignment_knk",
    "sc_qc",
    "sc_tenifold_knk",
    "sc_tenifold_knk_many",
    "strict_direction",
]

__version__ = "0.2.1"
