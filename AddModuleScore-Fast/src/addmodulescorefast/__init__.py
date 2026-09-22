"""AddModuleScore-Fast: Seurat / Tirosh module scores, operators A–D."""

from .score import (
    ModuleScorePlan,
    prepare_module_score,
    add_module_score,
    cut_number,
    module_score_from_indices,
    sample_control_genes,
)

__all__ = [
    "ModuleScorePlan",
    "prepare_module_score",
    "add_module_score",
    "cut_number",
    "module_score_from_indices",
    "sample_control_genes",
]
__version__ = "0.1.0"
