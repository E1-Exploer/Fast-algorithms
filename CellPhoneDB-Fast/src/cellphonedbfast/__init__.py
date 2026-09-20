"""CellPhoneDB-Fast: official mean + permutation p-values, operators A–D."""

from .statistical import (
    StatisticalResult,
    cluster_means,
    communication_means,
    statistical_analysis,
)

__all__ = [
    "StatisticalResult",
    "cluster_means",
    "communication_means",
    "statistical_analysis",
]
__version__ = "0.1.0"
