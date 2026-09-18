"""WGCNA-Fast: GEMM topological overlap matching WGCNA 1.74."""

from .tom import tom_similarity, tom_threadpool_workers

__all__ = ["tom_similarity", "tom_threadpool_workers"]
__version__ = "0.2.2"
