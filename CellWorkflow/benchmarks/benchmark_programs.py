"""Fresh-process comparison on a saved genes × 800 cells expression slice.

Imports, loading and prior matching are outside the timed region. In programs
mode both arms prepare the supplied graph exactly once inside that region.
Peak RSS is the whole process high-water mark through computation, including
imports and input loading. Result serialization is excluded.
"""
import argparse
from collections import Counter
import csv
import importlib
import json
import os
from pathlib import Path
import platform
import resource
import subprocess
import sys
from time import perf_counter
from unittest.mock import patch
from contextlib import ExitStack

THREADS = ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "GSVAFAST_NUM_THREADS",
           "AUCELLFAST_NUM_THREADS", "NUMBA_NUM_THREADS")
for key in THREADS:
    os.environ[key] = "1"
ROOT = Path(__file__).resolve().parents[2]
for package in ("CellWorkflow", "AddModuleScore-Fast", "VAM-Fast", "GSVA-Fast",
                "AUCell-Fast", "VIPER-Fast", "VISION-Fast"):
    sys.path.insert(0, str(ROOT / package / "src"))

import numpy as np
import scipy
from threadpoolctl import threadpool_info
from cellworkflow import moments


def peak_bytes():
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(value if sys.platform == "darwin" else value * 1024)


def load_sets(path, genes):
    lookup = {name: i for i, name in enumerate(genes)}
    names, sets = [], []
    for line in path.read_text().splitlines():
        fields = line.split("\t")
        members = sorted({lookup[g] for g in fields[2:] if g in lookup})
        if len(members) >= 2:
            names.append(fields[0])
            sets.append(np.array(members, dtype=np.int64))
    return np.array(names), sets


def statistics_counter(stack):
    counts = Counter()
    gsva = importlib.import_module("gsvafast.gsva")
    vam = importlib.import_module("vamfast.core")
    original_scaling = gsva.prepare_gene_scaling
    original_ams = moments.add_module_score
    original_stats = vam._expression_and_stats

    def scaling(*args, **kwargs):
        counts.update(mean=1, variance=1, standardization=1)
        return original_scaling(*args, **kwargs)

    def ams(*args, **kwargs):
        if kwargs.get("gene_means") is None:
            counts.update(mean=1)
        return original_ams(*args, **kwargs)

    def stats(expression, block_size, gene_means=None, gene_variances=None):
        if gene_means is None and gene_variances is None:
            counts.update(mean=1, variance=1)
        return original_stats(expression, block_size, gene_means, gene_variances)

    stack.enter_context(patch.object(gsva, "prepare_gene_scaling", scaling))
    stack.enter_context(patch.object(moments, "prepare_gene_scaling", scaling))
    stack.enter_context(patch.object(moments, "add_module_score", ams))
    stack.enter_context(patch.object(vam, "_expression_and_stats", stats))
    return counts


def worker(args):
    with np.load(args.slice, allow_pickle=False) as saved:
        expression = saved["expression"]
        identity = {key: saved[key] for key in
                    ("gene_names", "cell_barcodes", "gene_indices", "cell_indices")}
    genes = identity["gene_names"].astype(str)
    names, sets = load_sets(args.gmt, genes)
    assert expression.shape == (len(genes), len(identity["cell_barcodes"]))
    if args.workload == "programs":
        from cellworkflow.programs import run_program_workflow
        from viperfast import AreaPlan, Regulon
        from visionfast import GearyGraph
        groups = {}
        with args.network.open(newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                if row["confidence"] in ("A", "B", "C"):
                    groups.setdefault(row["tf"], []).append((row["target"], float(row["mor"])))
        regulons = {name: Regulon([r[0] for r in rows], [r[1] for r in rows], np.ones(len(rows)))
                    for name, rows in sorted(groups.items())}
        area = AreaPlan(genes, regulons, minsize=20)
        with np.load(args.graph, allow_pickle=False) as saved:
            for key in identity:
                np.testing.assert_array_equal(identity[key], saved[key])
            indices = saved["neighbor_indices"]
            weights = saved["neighbor_weights"]
        # Preserve the regulator column identities alongside the score arrays.
        identity["viper_names"] = np.asarray(area.names)
    input_peak = peak_bytes()
    with ExitStack() as stack:
        counts = statistics_counter(stack)
        start = perf_counter()
        if args.workload == "moments":
            fn = moments.run_moment_bundle if args.mode == "shared" else moments.run_moment_separate
            outputs = fn(expression, sets, nbin=24, ctrl=50, seed=21)
            work = {}
        else:
            graph = GearyGraph.from_neighbors(indices, weights)
            counts["graph_preparation"] += 1
            result = run_program_workflow(
                expression, sets, area, graph, shared=args.mode == "shared",
                moment_options={"nbin": 24, "ctrl": 50, "seed": 21},
                rank_options={"aucell_seed": 21, "sample_chunk": 64, "n_jobs": 1})
            outputs = {f"score_{k}": v for k, v in result["scores"].items()}
            outputs.update({f"consistency_{k}": v for k, v in result["consistency"].items()})
            outputs["viper_es"] = result["viper_es"]
            work = result["ranking_work"]
        seconds = perf_counter() - start
    memory = peak_bytes()
    record = {"seconds": seconds, "peak_rss_bytes": memory,
              "precompute_peak_rss_bytes": input_peak, "actual_statistics_calls": dict(counts),
              "ranking_work": work, "shape": list(expression.shape), "hallmark_sets": len(sets),
              "mode": args.mode, "workload": args.workload,
              "environment": {"python": platform.python_version(), "numpy": np.__version__,
                              "scipy": scipy.__version__, "platform": platform.platform(),
                              "shared_rank_backend": ("numba" if "numba" in sys.modules else "numpy_scipy")
                              if args.workload == "programs" else None,
                              "thread_env": {key: os.environ[key] for key in THREADS},
                              "threadpools": threadpool_info()}}
    args.output.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output / "scores.npz", **outputs)
    np.savez_compressed(args.output / "identity.npz", **identity, hallmark_names=names,
                        member_indices=np.concatenate(sets),
                        member_offsets=np.r_[0, np.cumsum([len(s) for s in sets])])
    (args.output / "measurement.json").write_text(json.dumps(record, indent=2) + "\n")


def compare(reference_path, actual_path):
    errors = {}
    with np.load(reference_path) as reference, np.load(actual_path) as actual:
        assert reference.files == actual.files
        for key in reference.files:
            left, right = reference[key], actual[key]
            # No sign correction is applied to downstream consistency: this
            # experiment compares the actual returned values, including ties.
            np.testing.assert_allclose(right, left, atol=2e-10, rtol=2e-12, equal_nan=True)
            finite = np.isfinite(left) & np.isfinite(right)
            errors[key] = {"max_absolute_error": float(np.max(np.abs(left[finite] - right[finite]), initial=0)),
                           "nan_count": int(np.isnan(left).sum()), "shape": list(left.shape)}
    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("slice", "gmt", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    for name in ("network", "graph", "report"):
        parser.add_argument("--" + name, type=Path)
    parser.add_argument("--workload", choices=("moments", "programs"), default="moments")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--mode", choices=("separate", "shared"))
    args = parser.parse_args()
    if args.workload == "programs" and (args.network is None or args.graph is None):
        parser.error("programs requires --network and --graph")
    if args.mode:
        worker(args)
        return
    if args.repeats < 1:
        parser.error("repeats must be positive")
    runs = {"separate": [], "shared": []}
    for repetition in range(args.repeats):
        for mode in (("separate", "shared") if repetition % 2 == 0 else ("shared", "separate")):
            output = args.output / f"{mode}_{repetition}"
            command = [sys.executable, str(Path(__file__).resolve()), "--mode", mode,
                       "--slice", str(args.slice.resolve()), "--gmt", str(args.gmt.resolve()),
                       "--output", str(output.resolve()), "--workload", args.workload]
            for option in ("network", "graph"):
                if getattr(args, option) is not None:
                    command += ["--" + option, str(getattr(args, option).resolve())]
            subprocess.run(command, check=True)
            runs[mode].append(json.loads((output / "measurement.json").read_text()))
    errors = []
    reference = args.output / "separate_0" / "scores.npz"
    for mode in runs:
        for repetition in range(args.repeats):
            errors.append(compare(reference, args.output / f"{mode}_{repetition}" / "scores.npz"))
    summary = {mode: {key: float(np.median([run[key] for run in measurements]))
                       for key in ("seconds", "peak_rss_bytes", "precompute_peak_rss_bytes")}
               for mode, measurements in runs.items()}
    source_path = args.slice.with_suffix(".json")
    source = json.loads(source_path.read_text()) if source_path.exists() else {}
    report = {"workload": args.workload, "input": {"slice": str(args.slice.resolve()),
               "gmt": str(args.gmt.resolve()), "shape": runs["shared"][0]["shape"],
               "selection": "all rows and all columns of the fixed seed-21 slice; no resampling",
               **{k: source.get(k) for k in ("seed", "normalization", "gene_selection", "data_path")}},
              "parameters": {"nbin": 24, "ctrl": 50, "seed": 21, "include_plage": True,
                 "area_minsize": 20 if args.workload == "programs" else None,
                 "hallmark_policy": "exact-name intersection, >=2 genes; score matched subsets, no original-set coverage filter",
                 "area_likelihood": "uniform 1 on DoRothEA confidence A/B/C" if args.workload == "programs" else None,
                 "sample_chunk": 64, "aucell_seed": 21,
                 "graph": str(args.graph.resolve()) if args.graph else None,
                 "network": str(args.network.resolve()) if args.network else None},
              "timing": "three fresh processes per arm by default; alternating order; one call per process; imports, loading, matching, writes excluded; no warmup",
              "memory": "whole-process ru_maxrss through compute; includes imports and loading; not isolated allocation; macOS bytes / Linux KiB converted to bytes",
              "counter_scope": "instrumented function calls that actually compute each statistic, not raw memory-pass counts",
              "runs": runs, "medians": summary,
              "speedup": summary["separate"]["seconds"] / summary["shared"]["seconds"],
              "peak_rss_ratio_shared_over_separate": summary["shared"]["peak_rss_bytes"] / summary["separate"]["peak_rss_bytes"],
              "equivalence": {"all_runs_passed": True, "atol": 2e-10, "rtol": 2e-12,
                              "maximum_errors": {key: max(error[key]["max_absolute_error"] for error in errors) for key in errors[0]},
                              "output_shapes_and_nan_counts": errors[0]},
              "artifacts": str(args.output.resolve())}
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"workload": args.workload, "medians": summary,
                      "speedup": report["speedup"], "equivalent": True}, indent=2))


if __name__ == "__main__":
    main()
