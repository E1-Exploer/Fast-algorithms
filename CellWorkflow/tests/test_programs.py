import numpy as np
import pytest

from cellworkflow.programs import run_program_workflow
from viperfast import AreaPlan, Regulon
from visionfast import GearyGraph


def test_shared_scores_continue_into_one_graph(monkeypatch):
    rng = np.random.default_rng(21)
    expression = np.log1p(rng.poisson(2, (64, 33))).astype(float)
    sets = [np.arange(12), np.arange(8, 28), np.arange(29, 60)]
    genes = np.array([f"g{i}" for i in range(64)])
    area = AreaPlan(genes, {"TF": Regulon(genes[:20], np.ones(20), np.ones(20))}, minsize=20)
    neighbors = (np.arange(33)[:, None] + np.array([1, 2, 3])) % 33
    graph = GearyGraph.from_neighbors(neighbors, np.full((33, 3), 1 / 3))
    options = dict(moment_options={"nbin": 4, "ctrl": 4, "seed": 21},
                   rank_options={"aucell_seed": 21, "aucell_backend": "numpy"})
    seen = []
    original = GearyGraph.consistency

    def counted(self, *args, **kwargs):
        seen.append(id(self))
        return original(self, *args, **kwargs)

    monkeypatch.setattr(GearyGraph, "consistency", counted)
    separate = run_program_workflow(expression, sets, area, graph, shared=False, **options)
    shared = run_program_workflow(expression, sets, area, graph, **options)
    assert seen == [id(graph)] * 14
    assert set(shared["scores"]) == {"zscore", "plage", "vam", "addmodulescore", "aucell", "ssgsea", "viper_nes"}
    for group in ("scores", "consistency"):
        for key in shared[group]:
            np.testing.assert_allclose(shared[group][key], separate[group][key], atol=2e-12, rtol=2e-12)
    assert shared["ranking_work"]["expression_vectors_sorted"] == 33
    assert separate["ranking_work"] is None
    with pytest.raises(ValueError, match="graph nodes"):
        run_program_workflow(expression[:, :10], sets, area, graph)
