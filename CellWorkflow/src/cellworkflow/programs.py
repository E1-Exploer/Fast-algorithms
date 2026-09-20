"""One expression object -> program/TF scores -> one supplied state graph."""

from .moments import run_moment_bundle, run_moment_separate
from .ranking import run_rank_bundle, run_rank_separate


def run_program_workflow(expression, gene_sets, area_plan, graph, *, shared=True,
                         moment_options=None, rank_options=None, vision_block_size=64):
    """Combine score families without treating their values as a common unit.

    Expression is genes × cells. The AreaPlan uses this exact gene order;
    graph nodes follow the cell order. The graph is prepared by the caller
    once, with the same graph used by the independent execution baseline.
    Scores are returned as cells × programs, separately for each method.
    Each consistency vector is VISION's 1 - Geary C of within-program cell
    ranks, without a null distribution or empirical p values.
    """
    if graph.matrix.shape[0] != expression.shape[1]:
        raise ValueError("graph nodes must match expression columns in cell order")
    moments = run_moment_bundle if shared else run_moment_separate
    ranking = run_rank_bundle if shared else run_rank_separate
    values = moments(expression, gene_sets, **(moment_options or {}))
    scores = {name: value.T for name, value in values.items()}
    ranked = ranking(expression, gene_sets, area_plan, **(rank_options or {}))
    scores.update(aucell=ranked["auc"], ssgsea=ranked["ssgsea"].T,
                  viper_nes=ranked["viper_nes"].T)
    # Evaluate score blocks against the same prepared graph. No concatenated
    # copy, cross-method averaging, or duplicate ES/NES consistency analysis.
    consistency = {
        name: graph.consistency(value, rank_scores=True, block_size=vision_block_size)
        for name, value in scores.items()
    }
    return {"scores": scores, "consistency": consistency,
            "viper_es": ranked["viper_es"].T, "ranking_work": ranked["work"]}
