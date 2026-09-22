"""Compare frozen old Fast versus current prepared program kernels on 800 cells.

Includes AddModuleScore and the existing shared AUCell/ssGSEA/VIPER bundle.
Both arms include their own preparation; expression I/O and regulator parsing
are outside timing. Each repeat runs in a fresh, single-thread process.
"""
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

REPO = Path(__file__).resolve().parents[3]
WORKSPACE = REPO.parent
THREADS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "NUMBA_NUM_THREADS",
           "AUCELLFAST_NUM_THREADS", "GSVAFAST_NUM_THREADS")
for variable in THREADS:
    os.environ[variable] = "1"


def worker(args):
    source = args.baseline if args.arm == "old" else REPO
    for package in ("CellWorkflow", "AUCell-Fast", "GSVA-Fast", "VIPER-Fast", "AddModuleScore-Fast"):
        sys.path.insert(0, str(source / package / "src"))
    import numpy as np
    import scipy
    from threadpoolctl import threadpool_limits, threadpool_info
    from viperfast import AreaPlan, Regulon
    from addmodulescorefast import add_module_score
    import addmodulescorefast.score as ams
    import aucellfast.auc as auc
    import gsvafast.gsva as gsva
    from cellworkflow.ranking import run_rank_bundle

    with np.load(args.slice, allow_pickle=False) as saved:
        expression = np.asarray(saved["expression"], dtype=np.float64)
        genes = saved["gene_names"].astype(str)
        cells = saved["cell_barcodes"].astype(str)
        identities = {key: saved[key] for key in ("gene_indices", "cell_indices") if key in saved}
    if expression.shape[1] != 800:
        raise ValueError("this experiment is fixed to the existing 800-cell slice")
    lookup = {gene: i for i, gene in enumerate(genes)}
    names, sets = [], []
    for line in args.gmt.read_text().splitlines():
        fields = line.split("\t")
        matched = np.asarray(sorted({lookup[g] for g in fields[2:] if g in lookup}), dtype=np.int64)
        if len(matched) >= 2:
            names.append(fields[0])
            sets.append(matched)
    groups = {}
    with args.network.open() as stream:
        for edge in csv.DictReader(stream, delimiter="\t"):
            if edge["confidence"] in "ABC":
                groups.setdefault(edge["tf"], []).append((edge["target"], float(edge["mor"])))
    regulons = {name: Regulon([g for g, m in edges], [m for g, m in edges], np.ones(len(edges)))
                for name, edges in sorted(groups.items())}
    plan = AreaPlan(genes, regulons, minsize=20)
    work = {"aucell_member_preparations": 0, "ssgsea_set_preparations": 0,
            "ams_bin_pool_scans": 0, "ams_sampling_calls": 0,
            "ssgsea_weight_transform_values": 0}
    controls = []
    original_sample = ams.sample_control_genes

    def sample(*pos, **kwargs):
        output = original_sample(*pos, **kwargs)
        controls.append(output.copy())
        work["ams_sampling_calls"] += 1
        return output

    ams.sample_control_genes = sample
    original_flatnonzero = np.flatnonzero

    def flatnonzero(values):
        frame = sys._getframe(1)
        if (frame.f_code.co_filename == ams.__file__ and
                frame.f_code.co_name in ("sample_control_genes", "<dictcomp>", "prepare_module_score") and
                values.shape == (len(genes),)):
            work["ams_bin_pool_scans"] += 1
        return original_flatnonzero(values)

    np.flatnonzero = flatnonzero
    original_abs = np.abs

    def measured_abs(values, *pos, **kwargs):
        frame = sys._getframe(1)
        if (frame.f_code.co_filename == gsva.__file__ and
                frame.f_code.co_name == "_ssgsea_rank_block"):
            work["ssgsea_weight_transform_values"] += int(values.size)
        return original_abs(values, *pos, **kwargs)

    np.abs = measured_abs
    original_sets = gsva._validate_sets

    def validate_sets(*pos, **kwargs):
        work["ssgsea_set_preparations"] += 1
        return original_sets(*pos, **kwargs)

    gsva._validate_sets = validate_sets
    if hasattr(auc, "AUCellPlan"):
        original_prepare = auc.AUCellPlan.__init__

        def prepare(self, *pos, **kwargs):
            work["aucell_member_preparations"] += 1
            original_prepare(self, *pos, **kwargs)

        auc.AUCellPlan.__init__ = prepare
    else:
        original_prepare = auc._pad_regulons

        def prepare(*pos, **kwargs):
            work["aucell_member_preparations"] += 1
            return original_prepare(*pos, **kwargs)

        auc._pad_regulons = prepare
    with threadpool_limits(limits=1):
        pools = threadpool_info()
        start = perf_counter()
        ams_scores = add_module_score(expression.T, sets, nbin=24, ctrl=50, seed=1)
        ams_seconds = perf_counter() - start
        stage = perf_counter()
        ranked = run_rank_bundle(expression, sets, plan, aucell_seed=21, sample_chunk=64,
                                 n_jobs=1, aucell_backend="auto")
        rank_seconds = perf_counter() - stage
        seconds = perf_counter() - start
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    rss_bytes = int(rss if sys.platform == "darwin" else rss * 1024)
    np.flatnonzero = original_flatnonzero
    np.abs = original_abs
    args.array_output.parent.mkdir(parents=True, exist_ok=True)
    np.savez(args.array_output, gene_names=genes, cell_barcodes=cells, **identities,
             hallmark_names=np.asarray(names), viper_names=np.asarray(plan.names),
             addmodulescore=ams_scores,
             control_members=np.concatenate(controls), control_offsets=np.r_[0, np.cumsum([len(x) for x in controls])],
             **{name: ranked[name] for name in ("auc", "ssgsea", "viper_es", "viper_nes")})
    source_metadata = json.loads(args.slice.with_suffix(".json").read_text())
    print(json.dumps({
        "arm": args.arm, "source_root": str(source.resolve()), "kernel_seconds": seconds,
        "stage_seconds": {"addmodulescore": ams_seconds, "rank_bundle": rank_seconds},
        "whole_process_peak_rss_bytes": rss_bytes, "work": work, "ranking_work": ranked["work"],
        "arrays": str(args.array_output.resolve()),
        "input": {"slice": str(args.slice.resolve()), "gmt": str(args.gmt.resolve()),
                  "network": str(args.network.resolve()), "genes": len(genes), "cells": len(cells),
                  "seed": source_metadata.get("seed"), "normalization": source_metadata.get("normalization"),
                  "hallmark_sets": len(sets), "member_entries": sum(map(len, sets)),
                  "padded_member_entries": len(sets) * max(map(len, sets)),
                  "member_union": len(np.unique(np.concatenate(sets))), "regulators": len(plan.names),
                  "set_policy": "exact-name matched subsets, at least two members; AUCell original-Hallmark coverage filter not applied"},
        "environment": {"python": platform.python_version(), "executable": sys.executable,
                        "platform": platform.platform(), "numpy": np.__version__, "scipy": scipy.__version__,
                        "numba_available": auc._HAS_NUMBA, "threads": {v: os.environ[v] for v in THREADS},
                        "threadpools": pools},
    }))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--slice", type=Path, default=WORKSPACE / "outputs/cellchat-validation/_slices/gse131907_seed21_g2000_c800.npz")
    parser.add_argument("--gmt", type=Path, default=WORKSPACE / "work/multi-algorithm-optimization/resources/h.all.v7.5.symbols.gmt")
    parser.add_argument("--network", type=Path, default=WORKSPACE / "work/new-methods/source/dorothea_abc.tsv")
    parser.add_argument("--baseline", type=Path, default=WORKSPACE / "work/shared-optimization-round2/baseline")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "results/programs.json")
    parser.add_argument("--arrays-dir", type=Path, default=WORKSPACE / "outputs/shared-optimization-round2/programs")
    parser.add_argument("--arm", choices=("old", "new"))
    parser.add_argument("--array-output", type=Path)
    args = parser.parse_args()
    if args.arm:
        worker(args)
        return
    rows = []
    for repeat in range(3):
        for arm in (("old", "new") if repeat % 2 == 0 else ("new", "old")):
            target = args.arrays_dir / f"{arm}-{repeat + 1}.npz"
            command = [sys.executable, str(Path(__file__).resolve()), "--arm", arm,
                       "--array-output", str(target), "--slice", str(args.slice), "--gmt", str(args.gmt),
                       "--network", str(args.network), "--baseline", str(args.baseline)]
            start = perf_counter()
            process = subprocess.run(command, text=True, capture_output=True, check=True)
            row = json.loads(process.stdout)
            row["process_wall_seconds"] = perf_counter() - start
            row["repeat"] = repeat + 1
            rows.append(row)
            print(f"{arm} {repeat + 1}: {row['kernel_seconds']:.6f}s "
                  f"{row['whole_process_peak_rss_bytes'] / 1024**2:.2f}MiB", flush=True)
    import numpy as np
    errors = {name: 0.0 for name in ("addmodulescore", "auc", "ssgsea", "viper_es", "viper_nes")}
    equivalent, same_controls, same_identity = True, True, True
    with np.load(rows[0]["arrays"]) as reference:
        for row in rows:
            with np.load(row["arrays"]) as actual:
                for name in errors:
                    errors[name] = max(errors[name], float(np.max(np.abs(actual[name] - reference[name]))))
                    equivalent &= bool(np.allclose(actual[name], reference[name], atol=1e-12, rtol=1e-12))
                for name in ("control_members", "control_offsets"):
                    same_controls &= bool(np.array_equal(actual[name], reference[name]))
                for name in ("gene_names", "cell_barcodes", "hallmark_names", "viper_names"):
                    same_identity &= bool(np.array_equal(actual[name], reference[name]))
    summary = {}
    for arm in ("old", "new"):
        subset = [r for r in rows if r["arm"] == arm]
        summary[arm] = {"median_kernel_seconds": statistics.median(r["kernel_seconds"] for r in subset),
                        "median_whole_process_peak_rss_bytes": statistics.median(r["whole_process_peak_rss_bytes"] for r in subset),
                        "median_stage_seconds": {name: statistics.median(r["stage_seconds"][name] for r in subset)
                                                 for name in ("addmodulescore", "rank_bundle")}}
    report = {"scope": "Existing AddModuleScore + shared AUCell/ssGSEA/VIPER, old Fast versus new prepared Fast; fixed 800-cell experiment",
              "baseline_revision": "adb0d82", "input": rows[0]["input"], "environment": rows[0]["environment"],
              "protocol": {"fresh_processes_per_arm": 3, "threads": 1, "ordering": "alternating",
                           "timing": "includes each arm's AMS and gene-set preparation plus scoring; excludes imports, common input/AreaPlan preparation and output serialization",
                           "rss": "whole-process ru_maxrss sampled after scoring and before serialization; macOS bytes; includes runtime, inputs and score outputs",
                           "warmup": "none; available backend recorded", "instrumentation": "both arms count actual membership preparations, AMS bin scans and ssGSEA abs(rank)**alpha input values"},
              "settings": {"ams": {"nbin": 24, "ctrl": 50, "seed": 1}, "ranking": {"seed": 21, "chunk": 64, "n_jobs": 1, "aucell_threshold": .05,
                            "ssgsea_alpha": .25, "ssgsea_normalize": True, "viper_method": "auto", "viper_minsize": 20}},
              "correctness": {"equivalent": equivalent, "identical_controls": same_controls, "identical_identity": same_identity,
                              "max_abs_errors": errors, "atol": 1e-12, "rtol": 1e-12},
              "summary": summary, "speedup": summary["old"]["median_kernel_seconds"] / summary["new"]["median_kernel_seconds"],
              "runs": [{k: v for k, v in r.items() if k not in ("input", "environment")} for r in rows],
              "reproduce": [sys.executable, str(Path(__file__).resolve()), "--slice", str(args.slice.resolve()),
                            "--gmt", str(args.gmt.resolve()), "--network", str(args.network.resolve()),
                            "--baseline", str(args.baseline.resolve()), "--output", str(args.output.resolve()), "--arrays-dir", str(args.arrays_dir.resolve())]}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"speedup": report["speedup"], "summary": summary, "correctness": report["correctness"]}, indent=2))
    if not (equivalent and same_controls and same_identity):
        raise SystemExit("Output or sampling equivalence failed")


if __name__ == "__main__":
    main()
