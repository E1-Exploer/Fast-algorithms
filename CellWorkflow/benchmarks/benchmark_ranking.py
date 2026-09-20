"""Fresh-process comparison of independent versus shared expression sorting.

Run with the Python environment containing NumPy/SciPy and the input files.
The driver alternates three new processes per arm; each worker instruments
actual NumPy argsort calls, without changing either algorithm implementation.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path
import platform
import resource
import statistics
import subprocess
import sys
from time import perf_counter


ROOT = Path(__file__).resolve().parents[1]
REPO = ROOT.parent
WORKSPACE = REPO.parent
THREAD_ENV = ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
              "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS",
              "AUCELLFAST_NUM_THREADS", "GSVAFAST_NUM_THREADS", "NUMBA_NUM_THREADS")
for name in THREAD_ENV:
    os.environ[name] = "1"
for package in ("CellWorkflow", "AUCell-Fast", "GSVA-Fast", "VIPER-Fast"):
    sys.path.insert(0, str(REPO / package / "src"))


def read_inputs(args):
    import numpy as np
    from viperfast import AreaPlan, Regulon

    with np.load(args.slice, allow_pickle=False) as saved:
        expression = np.asarray(saved["expression"], dtype=np.float64)
        genes = saved["gene_names"].astype(str)
        barcodes = saved["cell_barcodes"].astype(str)
        identities = {key: saved[key] for key in ("cell_indices", "gene_indices") if key in saved}
    lookup = {gene: i for i, gene in enumerate(genes)}
    names, sets = [], []
    for line in args.gmt.read_text().splitlines():
        fields = line.split("\t")
        matched = np.array(sorted({lookup[g] for g in fields[2:] if g in lookup}), dtype=np.int64)
        if matched.size >= 2:
            names.append(fields[0])
            sets.append(matched)
    groups, confidence_counts = {}, {level: 0 for level in "ABC"}
    with args.network.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["confidence"] not in confidence_counts:
                continue
            confidence_counts[row["confidence"]] += 1
            groups.setdefault(row["tf"], []).append((row["target"], float(row["mor"])))
    regulons = {
        name: Regulon([pair[0] for pair in edges], [pair[1] for pair in edges], np.ones(len(edges)))
        for name, edges in sorted(groups.items())
    }
    plan = AreaPlan(genes, regulons, minsize=20)
    source = json.loads(args.slice.with_suffix(".json").read_text())
    metadata = {
        "slice": str(args.slice.resolve()), "gmt": str(args.gmt.resolve()),
        "network": str(args.network.resolve()), "genes": len(genes), "cells": len(barcodes),
        "normalization": source.get("normalization"), "source_rds": source.get("data_path"),
        "slice_seed": source.get("seed"), "gene_selection": source.get("gene_selection"),
        "cell_selection": "all 800 cells of the existing seed-21 slice, in saved order",
        "hallmark_sets": len(sets), "hallmark_min_overlap_genes": 2,
        "hallmark_gene_policy": "exact-name intersection with the saved gene universe; all three methods receive these matched subsets",
        "aucell_overlap_policy": "n_signature_genes=None: matched subsets are the scored signatures; no original-Hallmark coverage filter is applied",
        "hallmark_matched_sizes": [len(x) for x in sets],
        "regulators": len(plan.names), "matched_target_union": len(plan.targets),
        "network_source_edges_by_confidence": confidence_counts,
    }
    arrays = dict(gene_names=genes, cell_barcodes=barcodes, hallmark_names=np.asarray(names),
                  viper_names=np.asarray(plan.names), **identities)
    return expression, sets, plan, arrays, metadata


class ExpressionSortCounter:
    """Observe actual calls reaching NumPy; SciPy rankdata reaches these too."""
    def __init__(self, n_genes):
        self.n_genes = n_genes
        self.calls = []

    def __enter__(self):
        import numpy as np
        self.original = np.argsort

        def measured(array, *args, **kwargs):
            axis = kwargs.get("axis", args[0] if args else -1)
            if getattr(array, "ndim", None) == 2 and axis is not None:
                axis = axis % 2
                if array.shape[axis] == self.n_genes:
                    frame = sys._getframe(1)
                    origin = "other"
                    while frame is not None:
                        file = Path(frame.f_code.co_filename)
                        if file.name == "ranking.py":
                            origin = "shared_expression_ranks"
                            break
                        if file.parent.name in ("aucellfast", "gsvafast", "viperfast"):
                            origin = file.parent.name
                            break
                        frame = frame.f_back
                    self.calls.append({"origin": origin, "vectors": int(array.size // self.n_genes),
                                       "gene_axis_length": int(array.shape[axis])})
            return self.original(array, *args, **kwargs)

        np.argsort = measured
        return self

    def __exit__(self, *unused):
        import numpy as np
        np.argsort = self.original

    def result(self):
        origins = {}
        for call in self.calls:
            record = origins.setdefault(call["origin"], {"calls": 0, "vectors": 0})
            record["calls"] += 1
            record["vectors"] += call["vectors"]
        return {"calls": len(self.calls), "expression_vectors_sorted": sum(x["vectors"] for x in self.calls),
                "by_origin": origins}


def worker(args):
    import numpy as np
    import scipy
    from threadpoolctl import threadpool_info, threadpool_limits
    from cellworkflow.ranking import run_rank_bundle, run_rank_separate
    import cellworkflow.ranking as ranking_impl
    from aucellfast import auc as auc_impl

    expression, sets, plan, arrays, metadata = read_inputs(args)
    options = dict(aucell_seed=21, auc_threshold=.05, min_overlap=.8, alpha=.25,
                   normalize=True, area_method="auto", sample_chunk=64,
                   aucell_backend="auto", n_jobs=1)
    function = run_rank_separate if args.arm == "separate" else run_rank_bundle
    with threadpool_limits(limits=1):
        pools = threadpool_info()
        counter = ExpressionSortCounter(expression.shape[0])
        # Imports, identical input/plan preparation and saving are excluded
        # from kernel time. Sample process RSS before output serialization.
        with counter:
            start = perf_counter()
            result = function(expression, sets, plan, **options)
            seconds = perf_counter() - start
    rss_raw = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    args.array_output.parent.mkdir(parents=True, exist_ok=True)
    np.savez(args.array_output, **arrays,
             **{name: result[name] for name in ("auc", "ssgsea", "viper_es", "viper_nes")})
    output = {
        "arm": args.arm, "kernel_seconds": seconds,
        "whole_process_peak_rss_bytes": int(rss_raw if sys.platform == "darwin" else rss_raw * 1024),
        "arrays": str(args.array_output.resolve()), "measured_sort_work": counter.result(),
        "bundle_work": result["work"], "actual_area_method": result["area_method"],
        "input": metadata, "options": options,
        "environment": {
            "python_executable": sys.executable, "python": platform.python_version(),
            "platform": platform.platform(), "machine": platform.machine(),
            "numpy": np.__version__, "scipy": scipy.__version__,
            "threads": {name: os.environ[name] for name in THREAD_ENV},
            "threadpools": pools,
            "aucell_backend": "numba" if auc_impl._HAS_NUMBA else "numpy",
            "rank_derivation_backend": "numba" if ranking_impl.njit is not None else "numpy-scipy-linear-grouping",
        },
    }
    print(json.dumps(output))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--slice", type=Path, default=WORKSPACE / "outputs/cellchat-validation/_slices/gse131907_seed21_g2000_c800.npz")
    parser.add_argument("--gmt", type=Path, default=WORKSPACE / "work/multi-algorithm-optimization/resources/h.all.v7.5.symbols.gmt")
    parser.add_argument("--network", type=Path, default=WORKSPACE / "work/new-methods/source/dorothea_abc.tsv")
    parser.add_argument("--output", type=Path, default=ROOT / "benchmarks/results/ranking.json")
    parser.add_argument("--arrays-dir", type=Path, default=WORKSPACE / "outputs/shared-computation-validation/ranking")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--arm", choices=("separate", "bundle"))
    parser.add_argument("--array-output", type=Path)
    args = parser.parse_args()
    if args.arm:
        worker(args)
        return
    rows = []
    for repeat in range(args.repeats):
        for arm in (("separate", "bundle") if repeat % 2 == 0 else ("bundle", "separate")):
            array_path = args.arrays_dir / f"{args.slice.stem}-{arm}-{repeat + 1}.npz"
            command = [sys.executable, str(Path(__file__).resolve()), "--slice", str(args.slice),
                       "--gmt", str(args.gmt), "--network", str(args.network), "--arm", arm,
                       "--array-output", str(array_path)]
            start = perf_counter()
            completed = subprocess.run(command, text=True, capture_output=True, check=True)
            row = json.loads(completed.stdout)
            row["process_wall_seconds"] = perf_counter() - start
            row["repeat"] = repeat + 1
            rows.append(row)
            print(f"{arm} {repeat + 1}: {row['kernel_seconds']:.6f} s; "
                  f"RSS {row['whole_process_peak_rss_bytes'] / 1024**2:.2f} MiB", flush=True)
    import numpy as np
    reference_path = next(row["arrays"] for row in rows if row["arm"] == "separate")
    errors = {name: 0.0 for name in ("auc", "ssgsea", "viper_es", "viper_nes")}
    equivalent = True
    with np.load(reference_path) as reference:
        for row in rows:
            with np.load(row["arrays"]) as actual:
                for name in errors:
                    errors[name] = max(errors[name], float(np.max(np.abs(actual[name] - reference[name]))))
                    equivalent &= bool(np.allclose(actual[name], reference[name], atol=1e-12, rtol=1e-12))
                for name in ("gene_names", "cell_barcodes", "hallmark_names", "viper_names"):
                    equivalent &= bool(np.array_equal(actual[name], reference[name]))
    summaries = {}
    for arm in ("separate", "bundle"):
        arm_rows = [row for row in rows if row["arm"] == arm]
        summaries[arm] = {
            "median_kernel_seconds": statistics.median(row["kernel_seconds"] for row in arm_rows),
            "median_process_wall_seconds": statistics.median(row["process_wall_seconds"] for row in arm_rows),
            "median_whole_process_peak_rss_bytes": statistics.median(row["whole_process_peak_rss_bytes"] for row in arm_rows),
        }
    report = {
        "scope": "AUCell recovery + GSVA ssGSEA + direct VIPER aREA; identical existing normalized expression and named priors",
        "protocol": {
            "repeats_per_arm": args.repeats, "fresh_process_per_run": True, "order": "alternating arm order each repeat",
            "warmup": "none; selected runtime and backends are recorded below",
            "kernel_time": "includes ranking and all three score calculations; excludes imports, identical input/plan preparation and output writing",
            "rss": "whole-process ru_maxrss after scoring and before output serialization; bytes on macOS, includes interpreter, imports, inputs and score arrays; not isolated working memory",
            "sort_counter": "actual NumPy argsort calls, including those invoked by SciPy rankdata; counts full gene vectors, independent of blocking",
            "cpu_threads": 1, "data_replicated": False,
        },
        "input": rows[0]["input"], "options": rows[0]["options"], "environment": rows[0]["environment"],
        "correctness": {"all_runs_equivalent": equivalent, "atol": 1e-12, "rtol": 1e-12,
                        "max_abs_difference_across_all_runs": errors},
        "summary": summaries,
        "kernel_speedup": summaries["separate"]["median_kernel_seconds"] / summaries["bundle"]["median_kernel_seconds"],
        "runs": [{key: value for key, value in row.items() if key not in ("input", "options", "environment")} for row in rows],
        "reproduce": [sys.executable, str(Path(__file__).resolve()), "--slice", str(args.slice.resolve()),
                      "--gmt", str(args.gmt.resolve()), "--network", str(args.network.resolve()),
                      "--output", str(args.output.resolve()), "--arrays-dir", str(args.arrays_dir.resolve()),
                      "--repeats", str(args.repeats)],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"output": str(args.output), "speedup": report["kernel_speedup"],
                      "correctness": report["correctness"]}, indent=2))
    if not equivalent:
        raise SystemExit("Output equivalence failed")


if __name__ == "__main__":
    main()
