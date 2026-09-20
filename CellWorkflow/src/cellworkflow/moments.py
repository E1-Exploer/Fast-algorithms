"""Share gene means/variances and standardized expression across programs.

These continuations are explicit and local to one call. There is no global
cache and no hash-based identity check. Callers keep expression values, gene
order, and selected cells fixed while a bundle is running.
"""
import numpy as np

from addmodulescorefast import add_module_score
from gsvafast import (plage, plage_from_scaled, prepare_gene_scaling, zscore,
                      zscore_from_scaled)
from vamfast import vam_distance


def run_moment_bundle(expression, gene_sets, *, nbin=24, ctrl=50, seed=1,
                      include_plage=True):
    """AMS + VAM + GSVA z-score/PLAGE from one genes × cells matrix.

    Outputs all use programs × cells. Numerical differences in VAM can occur
    because its standalone variance sums cell blocks, whereas this path reuses
    GSVA's whole-vector sum. Constant-gene filtering remains VAM-specific.
    """
    x = np.asarray(expression, dtype=np.float64)
    means, variances, scaled = prepare_gene_scaling(x)
    result = {"zscore": zscore_from_scaled(scaled, gene_sets)}
    if include_plage:
        result["plage"] = plage_from_scaled(scaled, gene_sets)
    del scaled  # Its last consumer has finished; do not retain it during VAM.
    # VAM removes mathematically constant genes, while GSVA keeps its historical
    # scale() floating-point behavior. Do not change either method's convention.
    variances = variances.copy()
    variances[np.ptp(x, axis=1) == 0] = 0
    result["vam"] = vam_distance(x.T, gene_sets, gene_means=means,
                                  gene_variances=variances).T
    result["addmodulescore"] = add_module_score(
        x.T, gene_sets, nbin=nbin, ctrl=ctrl, seed=seed, gene_means=means).T
    return result


def run_moment_separate(expression, gene_sets, *, nbin=24, ctrl=50, seed=1,
                        include_plage=True):
    """Current independently optimized package calls, with the same inputs."""
    x = np.asarray(expression, dtype=np.float64)
    result = {"zscore": zscore(x, gene_sets)}
    if include_plage:
        result["plage"] = plage(x, gene_sets)
    result["vam"] = vam_distance(x.T, gene_sets).T
    result["addmodulescore"] = add_module_score(
        x.T, gene_sets, nbin=nbin, ctrl=ctrl, seed=seed).T
    return result
