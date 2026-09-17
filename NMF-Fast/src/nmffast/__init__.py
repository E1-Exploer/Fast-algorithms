"""NMF-Fast: exact and explicit approximate NNDSVD backends."""

from .nndsvd import (
    gram_svd,
    nndsvd,
    nndsvd_blas_threads,
    nndsvd_from_svd,
    randomized_svd,
)

__all__ = [
    "gram_svd",
    "nndsvd",
    "nndsvd_blas_threads",
    "nndsvd_from_svd",
    "randomized_svd",
]
__version__ = "0.2.1"
