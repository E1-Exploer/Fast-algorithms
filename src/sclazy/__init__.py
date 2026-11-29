"""scLazy: exact-equivalent acceleration and intermediate-result sharing for single-cell analysis."""

from __future__ import annotations

import sys
from pathlib import Path


def _ensure_monorepo_subpackages() -> None:
    root = Path(__file__).resolve().parents[2]
    for sub in (
        "AUCell-Fast/src",
        "AddModuleScore-Fast/src",
        "GSVA-Fast/src",
        "singscore-Fast/src",
        "VAM-Fast/src",
        "VIPER-Fast/src",
        "VISION-Fast/src",
        "CisTarget-Fast/src",
        "scTenifoldNet-Fast/src",
        "scTenifoldKnk-Fast/src",
        "CellWorkflow/src",
    ):
        cand = root / sub
        if cand.is_dir() and str(cand) not in sys.path:
            sys.path.insert(0, str(cand))


_ensure_monorepo_subpackages()

from .graph_stats import SharedCellGraph, weights_from_distances  # noqa: E402
from .jasmine import jasmine, jasmine_from_ranks  # noqa: E402
from .session import Session  # noqa: E402
from .vam_full import vam_full  # noqa: E402

__version__ = "1.0.0"

__all__ = [
    "Session",
    "SharedCellGraph",
    "weights_from_distances",
    "jasmine",
    "jasmine_from_ranks",
    "vam_full",
    "__version__",
]
