"""One isolated benchmark arm, importing the selected archived/current source."""
from __future__ import annotations
import argparse
import importlib
import json
import resource
import sys
import time
from pathlib import Path
import numpy as np


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--source", required=True)
    p.add_argument("--slice", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--arm", required=True)
    args = p.parse_args()
    sys.path.insert(0, str(Path(args.source) / "src"))
    from cellchatfast import commun_prob
    prob_module = importlib.import_module("cellchatfast.prob")
    expr_module = importlib.import_module("cellchatfast.expr")
    with np.load(args.slice) as f:
        expression, labels = f["expression"], f["labels"]
        genes, clusters = f["gene_names"], f["cluster_levels"]
    params = json.loads(Path(args.slice).with_suffix(".json").read_text())
    pairs = params["interactions"]
    column = lambda name: np.array([r[name] or "" for r in pairs], dtype=str)
    kwargs = dict(complex_subunits=params["complex_subunits"], cofactor_genes=params["cofactor_genes"],
        co_a=column("co_A_receptor"), co_i=column("co_I_receptor"),
        agonists=column("agonist"), antagonists=column("antagonist"), n_boot=100, seed=1)
    ligand, receptor = column("ligand"), column("receptor")
    settings = {}
    if args.arm == "fast_off_cluster_means_pool":
        prob_module.cluster_means_threadpool_workers = lambda n_boot: min(n_boot, 1)
        settings["cluster_means_workers"] = 1
    if args.arm == "fast_off_boot_tile":
        original_bootstrap = prob_module.bootstrap_pvalues
        def no_probability_tile(*a, **kw):
            kw["boot_batch_size"] = 100
            return original_bootstrap(*a, **kw)
        prob_module.bootstrap_pvalues = no_probability_tile
        prob_module._boot_batch_size = lambda *a, **kw: 100
        # Disables gene tiling as well; this is a budget, not an allocation.
        kwargs["working_memory_mb"] = 8192
        settings.update(probability_boot_batch_size=100, cluster_boot_batch_size=100,
                        working_memory_mb=8192, gene_tiling="disabled by sufficiently large budget")
    if args.arm == "fast_off_needed_genes":
        original_plan = expr_module._ExpressionPlan
        class AllGenesPlan(original_plan):
            def __init__(self, *a, **kw):
                super().__init__(*a, **kw)
                self._terms = [(kind, self.gene_rows[rows]) for kind, rows in self._terms]
                self.gene_rows = np.arange(len(a[0]))
        expr_module._ExpressionPlan = AllGenesPlan
        settings["necessary_gene_filter"] = False
    if args.arm == "fast_off_private_quantile":
        prob_module._tri_mean_axis = lambda arr, axis: np.quantile(arr, prob_module._TRI_PROBS, axis=axis).mean(axis=0)
        settings["quantile_overwrite_input"] = False
    # Package imports, NPZ loading and benchmark-only argument preparation excluded.
    t0 = time.perf_counter()
    result = commun_prob(expression, labels, ligand, receptor, genes, **kwargs)
    wall_s = time.perf_counter() - t0
    if not np.array_equal(result.cluster_names, clusters):
        raise ValueError("Unexpected cluster order")
    np.savez_compressed(args.output + ".npz", prob=result.prob, pval=result.pval,
        cluster_names=result.cluster_names, lr_names=column("lr_name"))
    stats = dict(wall_s=wall_s, n_boot=100, algorithm_seed=1,
        peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        cluster_names=result.cluster_names.tolist(), lr_names=column("lr_name").tolist(),
        source_path=args.source, settings=settings,
        timing_scope="commun_prob only; package/file loading and benchmark argument preparation excluded",
        cluster_means_workers=prob_module.cluster_means_threadpool_workers(100),
        numpy_version=np.__version__, python_version=sys.version.split()[0])
    Path(args.output + ".stats.json").write_text(json.dumps(stats, indent=2))
    print(json.dumps({k: v for k, v in stats.items() if k not in ("lr_names", "cluster_names")}), flush=True)


if __name__ == "__main__":
    main()
