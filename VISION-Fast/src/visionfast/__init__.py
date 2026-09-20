"""VISION's rank-based consistency statistic, not the complete VISION pipeline."""

from .geary import GearyGraph, geary_reference, weights_from_distances

__all__ = ["GearyGraph", "geary_reference", "weights_from_distances"]
