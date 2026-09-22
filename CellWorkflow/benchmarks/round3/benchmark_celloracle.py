#!/usr/bin/env python3
"""Compare CellOracle's adapter before/after whole-fit sharing and block summaries.

Uses the saved GSE131907 seed-21 800-cell slice and the existing human
DoRothEA A/B/C edge table. No random TF network or new cell sample is used.
Each arm runs in three fresh processes with one numerical/sampling worker.
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import importlib.util
import json
import os
from pathlib import Path
import platform
import resource
import statistics
import subprocess
import sys
import time
from types import SimpleNamespace

REPO = Path(__file__).resolve().parents[3]
WORKSPACE = REPO.parent
ENV = {key: "1" for key in (
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS",
)}
ENV["PYTHONHASHSEED"] = "21"  # Both versions retain CellOracle's set ordering.
SETTINGS = dict(
    bagging_number=200, scaling=True, alpha=1.0, backend="cpu", n_jobs=1,
    target_batch_size=32, bag_batch_size=16, verbose=False,
)


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=WORKSPACE / "outputs/cellchat-validation/_slices/gse131907_seed21_g2000_c800.npz")
    parser.add_argument("--prior", type=Path, default=WORKSPACE / "work/new-methods/source/dorothea_abc.tsv")
    parser.add_argument("--baseline-root", type=Path, default=WORKSPACE / "work/shared-optimization-round3/baseline")
    parser.add_argument("--runtime-extra", type=Path, default=WORKSPACE / "work/new-methods/runtime")
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--summary", type=Path)
    parser.add_argument("--save-coefs", action=argparse.BooleanOptionalAction, default=False)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--worker", choices=("baseline", "optimized"), help=argparse.SUPPRESS)
    parser.add_argument("--repeat-index", type=int, default=0, help=argparse.SUPPRESS)
    args = parser.parse_args()
    mode = "saved" if args.save_coefs else "summary"
    if args.output_dir is None:
        args.output_dir = WORKSPACE / f"outputs/shared-optimization-round3/celloracle/{mode}"
    if args.summary is None:
        args.summary = Path(__file__).resolve().parent / f"results/celloracle_{mode}.json"
    return args


def dependencies(args):
    # Append the existing optional runtime, so its NumPy cannot replace the
    # interpreter's native NumPy/SciPy. Nothing is installed or downloaded.
    if importlib.util.find_spec("pandas") is None:
        sys.path.append(str(args.runtime_extra.resolve()))


def read_data(args):
    import numpy as np
    import pandas as pd

    with np.load(args.input, allow_pickle=False) as source:
        expression = np.ascontiguousarray(source["expression"].T)
        names = source["gene_names"].copy()
        cells = source["cell_barcodes"].copy()
        source_cell_indices = source["cell_indices"].copy()
    if expression.shape != (800, 2000):
        raise ValueError("expected the saved 800-cell, 2000-gene slice")
    available = set(names)
    tf_dict = {}
    retained_edges = []
    input_edges = 0
    with args.prior.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            input_edges += 1
            tf, target = row["tf"], row["target"]
            if row["confidence"] not in {"A", "B", "C"}:
                continue
            if tf not in available or target not in available or tf == target:
                continue
            tf_dict.setdefault(target, [])
            if tf not in tf_dict[target]:
                tf_dict[target].append(tf)
                retained_edges.append((tf, target, row["confidence"]))
    gem = pd.DataFrame(expression, columns=names, index=cells)
    std = gem.std(axis=0, ddof=0).replace(0, 1)
    standardized = (gem - gem.mean(axis=0)) / std
    net = SimpleNamespace(
        gem=gem, gem_standerdized=standardized, TFdict=tf_dict,
        cellstate=None, all_genes=names, fitted_genes=[], failed_genes=[],
        stats_dict={}, coefs_dict={},
    )
    source = {
        "dataset": "GSE131907", "cell_seed": 21, "cells": 800, "genes": 2000,
        "cell_selection": "all 800 saved cells in their original order; no new sampling",
        "expression": "saved expression: log1p(counts/all-gene library*10000), divided by slice maximum",
        "predictor_scaling": "subtract whole-slice gene mean, divide by population SD; zero SD replaced by 1",
        "responses": "unstandardized saved expression for each target",
        "prior": "local DoRothEA human A/B/C-confidence TF-target edges; self edges and absent genes removed",
        "prior_role": "edge membership forms TFdict; mor/confidence are not coefficient constraints or regression weights",
        "prior_input_edges": input_edges, "retained_edges": len(retained_edges),
        "retained_tfs": len({edge[0] for edge in retained_edges}),
        "target_genes": len(tf_dict),
        "predictor_count_histogram": dict(sorted(Counter(map(len, tf_dict.values())).items())),
        "unique_predictor_sets": len({tuple(sorted(value)) for value in tf_dict.values()}),
        "cellstate": None,
    }
    return net, source, retained_edges, source_cell_indices


def instrument(core):
    import numpy as np

    counts = Counter()
    shared_target_sizes = []
    originals = {}
    schedules = {}

    def wrap(name, observed):
        original = getattr(core, name)
        originals[name] = original

        def call(*args, **kwargs):
            observed(*args, **kwargs)
            result = original(*args, **kwargs)
            if name == "generate_bagging_schedule":
                schedules[tuple(map(int, args[:3]))] = result
            return result

        setattr(core, name, call)

    def shared(X, responses, *args, **kwargs):
        counts["shared_design_calls"] += 1
        counts["targets_in_shared_calls"] += len(responses)
        shared_target_sizes.append(len(responses))

    wrap("_cpu_shared_X_many", shared)
    counts["summary_overflow_replays"] = 0
    if hasattr(core, "_replay_summary_target"):
        wrap("_replay_summary_target", lambda *a, **k: counts.update(["summary_overflow_replays"]))
    wrap("generate_bagging_schedule", lambda *a, **k: counts.update(["schedule_generations"]))
    wrap("_cpu_coefficients", lambda *a, **k: counts.update(["individual_target_calls"]))
    wrap("_gather_bootstrap", lambda *a, **k: counts.update(["bootstrap_design_gathers"]))
    if hasattr(core, "_solve_shared_cholesky"):
        def triangular(factor, rhs):
            counts["triangular_factor_batches"] += int(factor.shape[0])
            counts["triangular_target_rhs"] += int(factor.shape[0] * rhs.shape[2])
        wrap("_solve_shared_cholesky", triangular)
    cholesky = np.linalg.cholesky
    solve = np.linalg.solve

    def counted_cholesky(matrix, *args, **kwargs):
        counts["cholesky_factorizations"] += int(np.prod(matrix.shape[:-2], dtype=int))
        return cholesky(matrix, *args, **kwargs)

    def counted_solve(matrix, rhs, *args, **kwargs):
        shape = np.broadcast_shapes(matrix.shape[:-2], rhs.shape[:-2])
        counts["general_linear_systems"] += int(np.prod(shape, dtype=int))
        return solve(matrix, rhs, *args, **kwargs)

    np.linalg.cholesky = counted_cholesky
    np.linalg.solve = counted_solve
    full = np.full
    def counted_full(shape, fill_value, *args, **kwargs):
        result = full(shape, fill_value, *args, **kwargs)
        if np.ndim(fill_value) == 0 and np.isnan(fill_value) and result.ndim in (2, 3):
            counts["coefficient_working_allocations"] += 1
            counts["largest_coefficient_working_array_bytes"] = max(
                counts["largest_coefficient_working_array_bytes"], result.nbytes)
        return result
    np.full = counted_full
    if hasattr(core, "_CoefficientSummary"):
        original_init = core._CoefficientSummary.__init__
        def summary_init(self, *args, **kwargs):
            original_init(self, *args, **kwargs)
            state_bytes = sum(v.nbytes for v in vars(self).values() if isinstance(v, np.ndarray))
            state_bytes += sum(v.nbytes for v in vars(self.mean_sum).values() if isinstance(v, np.ndarray))
            counts["largest_summary_state_bytes"] = max(counts["largest_summary_state_bytes"], state_bytes)
        core._CoefficientSummary.__init__ = summary_init
    return counts, shared_target_sizes, schedules


def rss_bytes():
    native = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(native if sys.platform == "darwin" else native * 1024)


def worker(args):
    os.environ.update(ENV)
    dependencies(args)
    selected_root = args.baseline_root if args.worker == "baseline" else REPO
    sys.path.insert(0, str(selected_root / "CellOracle-Fast/src"))
    import numpy as np
    import pandas as pd
    import scipy
    import sklearn
    from threadpoolctl import threadpool_info, threadpool_limits
    import celloraclefast.core as core
    import celloraclefast.sampling as sampling
    from celloraclefast import fit_genes_fast

    # n_jobs=1 covers target fits; these two bindings also make the unchanged
    # schedule generator serial. Index generation and RNG order are unchanged.
    sampling.host_thread_count = lambda: 1
    core.host_thread_count = lambda: 1
    net, source, _, _ = read_data(args)
    counts, shared_sizes, schedules = instrument(core)
    peak_before = rss_bytes()
    with threadpool_limits(limits=1):
        pools = threadpool_info()
        started_at = datetime.now(timezone.utc).isoformat()
        started = time.perf_counter()
        fit_report = fit_genes_fast(net, **SETTINGS, save_coefs=args.save_coefs)
        elapsed = time.perf_counter() - started
        peak = rss_bytes()
        ended_at = datetime.now(timezone.utc).isoformat()
    arrays = {
        "target_order": np.asarray(net.fitted_genes, dtype=str),
        "failed_order": np.asarray(net.failed_genes, dtype=str),
        "stats_dictionary_order": np.asarray(list(net.stats_dict), dtype=str),
        "coefs_dictionary_order": np.asarray(list(net.coefs_dict), dtype=str),
        "report_counts": np.asarray([fit_report.fitted_genes, fit_report.failed_genes,
                                     fit_report.cpu_genes, fit_report.gpu_genes]),
    }
    for key, schedule in sorted(schedules.items()):
        prefix = "schedule_" + "_".join(map(str, key))
        arrays[prefix + ".features"] = schedule.features
        arrays[prefix + ".samples"] = schedule.samples
        arrays[prefix + ".seeds"] = schedule.seeds
    for index, target in enumerate(net.fitted_genes):
        prefix = f"target_{index}"
        stats = net.stats_dict[target]
        arrays[prefix + ".regulators"] = np.asarray(stats.index, dtype=str)
        arrays[prefix + ".stats_columns"] = np.asarray(stats.columns, dtype=str)
        arrays[prefix + ".stats"] = stats.to_numpy()
        if args.save_coefs:
            coefficients = net.coefs_dict[target]
            arrays[prefix + ".coefficient_columns"] = np.asarray(coefficients.columns, dtype=str)
            arrays[prefix + ".coefficients"] = coefficients.to_numpy()
    base = args.output_dir / f"{args.worker}_{args.repeat_index + 1}"
    np.savez_compressed(base.with_suffix(".npz"), **arrays)
    report = {
        "arm": args.worker, "save_coefs": args.save_coefs,
        "repeat": args.repeat_index + 1, "pid": os.getpid(),
        "started_at_utc": started_at, "ended_at_utc": ended_at,
        "elapsed_seconds": elapsed, "peak_rss_bytes": peak,
        "peak_rss_before_compute_bytes": peak_before, "operations": dict(counts),
        "shared_target_group_sizes": shared_sizes,
        "fitted_genes": fit_report.fitted_genes, "failed_genes": fit_report.failed_genes,
        "source": source,
        "runtime": {
            "python": platform.python_version(), "numpy": np.__version__,
            "scipy": scipy.__version__, "pandas": pd.__version__, "sklearn": sklearn.__version__,
            "platform": platform.platform(), "source_file": str(Path(core.__file__).resolve()),
            "rss_native_unit": "bytes" if sys.platform == "darwin" else "KiB",
            "threadpools": [{key: pool.get(key) for key in (
                "internal_api", "prefix", "num_threads", "version",
            )} for pool in pools],
        },
    }
    base.with_suffix(".json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({key: report[key] for key in (
        "arm", "repeat", "elapsed_seconds", "peak_rss_bytes", "operations",
    )}), flush=True)


def compare(reference_path, candidate_path):
    import numpy as np

    errors = {"coefficients": 0.0, "stats": 0.0}
    mismatches = []
    exact = 0
    missing = 0
    infinite = 0
    with np.load(reference_path) as reference, np.load(candidate_path) as candidate:
        keys = reference.files
        if set(keys) != set(candidate.files):
            raise AssertionError("output fields differ")
        for key in keys:
            left, right = reference[key], candidate[key]
            if left.dtype.kind in "USOiu":
                same = np.array_equal(left, right)
                exact += int(same)
                if not same:
                    mismatches.append(key)
                continue
            exact += int(np.array_equal(left, right, equal_nan=True))
            if not (np.array_equal(np.isnan(left), np.isnan(right))
                    and np.array_equal(np.isposinf(left), np.isposinf(right))
                    and np.array_equal(np.isneginf(left), np.isneginf(right))):
                mismatches.append(key + ":nonfinite_pattern")
            finite = np.isfinite(left) & np.isfinite(right)
            missing += int(np.isnan(left).sum())
            infinite += int(np.isinf(left).sum())
            error = float(np.max(np.abs(left[finite] - right[finite]))) if finite.any() else 0.0
            group = "coefficients" if key.endswith("coefficients") else "stats"
            errors[group] = max(errors[group], error)
            tol = 1e-10 if group == "coefficients" else 1e-8
            if not np.allclose(left, right, atol=tol, rtol=tol, equal_nan=True):
                mismatches.append(key)
    return {
        "reference": reference_path.name, "candidate": candidate_path.name,
        "arrays_checked": len(keys), "arrays_exact": exact,
        "max_abs": errors, "missing_bag_coefficients": missing,
        "infinite_values": infinite, "mismatched_arrays": mismatches,
    }


def driver(args):
    dependencies(args)
    import numpy as np

    if args.repeats < 1:
        raise ValueError("repeats must be positive")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.summary.parent.mkdir(parents=True, exist_ok=True)
    net, source, edges, cell_indices = read_data(args)
    np.savez_compressed(
        args.output_dir / "input.npz", expression=net.gem.to_numpy(),
        standardized=net.gem_standerdized.to_numpy(),
        gene_names=np.asarray(net.gem.columns, dtype=str),
        cell_barcodes=np.asarray(net.gem.index, dtype=str), cell_indices=cell_indices,
    )
    (args.output_dir / "tf_dict.json").write_text(json.dumps(net.TFdict, indent=2) + "\n")
    with (args.output_dir / "retained_prior.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(("tf", "target", "confidence"))
        writer.writerows(edges)
    del net
    order = []
    for index in range(args.repeats):
        arms = ("baseline", "optimized") if index % 2 == 0 else ("optimized", "baseline")
        for arm in arms:
            command = [sys.executable, str(Path(__file__).resolve()), "--worker", arm,
                       "--repeat-index", str(index),
                       "--save-coefs" if args.save_coefs else "--no-save-coefs"]
            for flag, value in (
                ("--input", args.input), ("--prior", args.prior),
                ("--baseline-root", args.baseline_root), ("--runtime-extra", args.runtime_extra),
                ("--output-dir", args.output_dir),
            ):
                command.extend([flag, str(value.resolve())])
            subprocess.run(command, env={**os.environ, **ENV}, check=True)
            order.append(f"{arm}_{index + 1}")
    runs = {arm: [json.loads((args.output_dir / f"{arm}_{i + 1}.json").read_text())
                  for i in range(args.repeats)] for arm in ("baseline", "optimized")}
    comparisons = [compare(args.output_dir / "baseline_1.npz", args.output_dir / f"{name}.npz")
                   for name in order if name != "baseline_1"]
    aggregates = {}
    for arm, records in runs.items():
        seconds = [r["elapsed_seconds"] for r in records]
        rss = [r["peak_rss_bytes"] for r in records]
        operations = records[0]["operations"]
        if any(r["operations"] != operations for r in records):
            raise AssertionError("operation counts are not repeatable")
        aggregates[arm] = dict(
            seconds=seconds, median_seconds=statistics.median(seconds),
            peak_rss_bytes=rss, median_peak_rss_bytes=statistics.median(rss),
            operations_per_run=operations,
            shared_target_group_sizes=records[0]["shared_target_group_sizes"],
            fitted_genes=records[0]["fitted_genes"], failed_genes=records[0]["failed_genes"],
        )
    report = {
        "experiment": "CellOracle fit_genes_fast, real expression and DoRothEA prior",
        "input_path": str(args.input.resolve()), "prior_path": str(args.prior.resolve()),
        "baseline_snapshot": "frozen working tree after round2, including then-uncommitted changes", "baseline_root": str(args.baseline_root.resolve()),
        "source": source, "settings": {**SETTINGS, "save_coefs": args.save_coefs},
        "measurement": {
            "fresh_processes_per_arm": args.repeats, "order": order,
            "timed_scope": "fit_genes_fast complete adapter, including feature extraction/schedules/fits/stats; imports, input preparation and writes excluded",
            "peak_rss_scope": "whole worker process before serialization, including imports and input/standardized frames",
            "coefficient_working_memory_scope": "largest single NaN-initialized 2D/3D coefficient work ndarray; excludes subsequent DataFrame copies",
            "summary_state_scope": "sum of persistent NumPy arrays in one summary group: finite/non-NaN counts, origin, shifted sum/squared sum, native-mean lanes/tree/progress; excludes Python reduction metadata, update/finalization temporaries, input/schedule/design/response arrays and final tables",
            "environment": ENV, "threadpoolctl_limit": 1,
            "sampling_workers": "host_thread_count patched to return 1 identically for both snapshots",
            "sampling_random_state": 123,
            "worker_windows_utc": [{key: r[key] for key in (
                "arm", "repeat", "pid", "started_at_utc", "ended_at_utc",
            )} for arm in runs for r in runs[arm]],
        },
        "runtimes": {arm: records[0]["runtime"] for arm, records in runs.items()},
        "results": aggregates,
        "median_speedup": aggregates["baseline"]["median_seconds"] / aggregates["optimized"]["median_seconds"],
        "median_peak_rss_ratio_baseline_over_optimized": aggregates["baseline"]["median_peak_rss_bytes"] / aggregates["optimized"]["median_peak_rss_bytes"],
        "equivalence": {
            "coefficient_atol_rtol": 1e-10, "stats_atol_rtol": 1e-8,
            "all_passed": all(not item["mismatched_arrays"] for item in comparisons),
            "comparisons": comparisons,
            "nonfinite_rule": "NaN means a regulator not drawn in that bag; matching infinity in -logp can result from p-value underflow. Patterns must match exactly.",
        },
        "raw_directory": str(args.output_dir.resolve()),
        "limits": [
            "This validates the existing bagging-ridge adapter, not the complete CellOracle biological workflow.",
            "DoRothEA supplies a real generic human TF prior, not a lung-sample-specific chromatin-derived CellOracle prior.",
            "Optimized sharing spans the fit but only identical ordered predictors from the same expression source; different designs are not merged.",
            "Run both --save-coefs and --no-save-coefs; the latter compares all summary tables, state/order and unchanged bootstrap schedules without creating unsaved output coefficients.",
            "largest_coefficient_working_array_bytes is the largest allocated NaN-filled coefficient work array, not total process memory; summary state is separately reported. Required saved outputs and pandas copies also consume memory.",
            "Whole-process RSS includes imports, expression frames and required outputs; it may not decline when coefficient working buffers become smaller.",
            "Extreme streaming-statistic overflow replays only affected targets through full coefficient tables and original statistics, sacrificing the coefficient-memory bound for those targets; no final real-data run triggered it.",
            "Only 800 cells and one 2000-gene slice are measured; timings do not predict larger datasets or GPU performance.",
        ],
    }
    args.summary.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"summary": str(args.summary), "median_speedup": report["median_speedup"],
                      "equivalence_passed": report["equivalence"]["all_passed"]}), flush=True)
    if not report["equivalence"]["all_passed"]:
        raise AssertionError("equivalence failed; inspect saved arrays and JSON")


if __name__ == "__main__":
    args = arguments()
    if args.worker:
        args.output_dir.mkdir(parents=True, exist_ok=True)
        worker(args)
    else:
        driver(args)
