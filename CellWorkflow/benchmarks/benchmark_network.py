#!/usr/bin/env python3
"""Fresh-process comparison of independent Net + batched Knk versus shared GRN.

Run from any directory with an environment containing NumPy, SciPy and
threadpoolctl. Sibling source packages are loaded directly from this checkout.
No installations or network access are needed. All raw arrays stay outside
the repository by default; only the compact JSON report is checked in.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import importlib
import json
import os
from pathlib import Path
import platform
import resource
import statistics
import subprocess
import sys
import time


REPO = Path(__file__).resolve().parents[2]
WORKSPACE = REPO.parent
DEFAULT_INPUT = WORKSPACE / "outputs/cellchat-validation/_slices/gse131907_seed21_g2000_c800.npz"
DEFAULT_RAW = WORKSPACE / "outputs/shared-computation-validation/network"
DEFAULT_SUMMARY = Path(__file__).resolve().parent / "results/network.json"
THREAD_ENV = {
    key: "1" for key in (
        "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS",
        "SCTENIFOLD_NET_JOBS", "SCTENIFOLDKNK_NET_JOBS", "SCTENIFOLDKNK_KO_JOBS",
    )
}
SETTINGS = dict(
    pcnet_q=0.9, td_n_decimal=3, nc_n_net=3, nc_n_cells=200,
    nc_n_comp=3, td_k=3, td_max_iter=50, td_max_error=1e-5,
    nc_lambda=0.0, net_ma_n_dim=2, knk_ma_n_dim=2,
    pcnet_backend="secular", manifold_backend="dense", seed=21, n_jobs=1,
)


def _args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_RAW)
    parser.add_argument("--summary", type=Path, default=DEFAULT_SUMMARY)
    parser.add_argument("--genes", type=int, default=128)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--worker", choices=("separate", "shared"), help=argparse.SUPPRESS)
    parser.add_argument("--repeat-index", type=int, default=0, help=argparse.SUPPRESS)
    return parser.parse_args()


def _sources():
    for package in ("CellWorkflow", "scTenifoldNet-Fast", "scTenifoldKnk-Fast"):
        sys.path.insert(0, str(REPO / package / "src"))


def _read_input(path, genes):
    import numpy as np

    with np.load(path, allow_pickle=False) as data:
        full = data["counts"]
        if full.shape[1] != 800 or not 3 <= genes <= full.shape[0]:
            raise ValueError("expected the fixed 800-cell input and a valid gene count")
        counts = np.ascontiguousarray(full[:genes])
        arrays = dict(
            counts=counts,
            gene_names=data["gene_names"][:genes].copy(),
            cell_barcodes=data["cell_barcodes"].copy(),
            gene_indices=data["gene_indices"][:genes].copy(),
            cell_indices=data["cell_indices"].copy(),
        )
        source_shape = list(full.shape)
    return arrays, source_shape


def _instrument():
    counts = Counter()
    stage_seconds = defaultdict(float)
    quantiles = []
    for module_name in (
        "cellworkflow.network", "sctenifoldfast.pipeline", "sctenifoldknkfast.pipeline",
    ):
        module = importlib.import_module(module_name)
        for name in ("cpm_normalization", "make_networks", "tensor_decomposition_fast"):
            original = getattr(module, name)

            def observed(*args, _original=original, _name=name, **kwargs):
                counts[_name] += 1
                if _name == "make_networks":
                    quantiles.append(float(kwargs["q"]))
                started = time.perf_counter()
                result = _original(*args, **kwargs)
                stage_seconds[_name] += time.perf_counter() - started
                return result

            setattr(module, name, observed)
    for module_name in ("sctenifoldfast.networks", "sctenifoldknkfast.preprocess"):
        module = importlib.import_module(module_name)
        original = module.pcnet

        def observed_pcnet(*args, _original=original, **kwargs):
            counts["pcnet_replicates"] += 1
            return _original(*args, **kwargs)

        module.pcnet = observed_pcnet
    return counts, stage_seconds, quantiles


def _flatten(result):
    import numpy as np

    arrays = {}

    def regulation(prefix, value):
        arrays[prefix + ".gene"] = np.asarray(value.gene, dtype=str)
        for name in ("distance", "z", "fc", "p_value", "p_adj"):
            arrays[prefix + "." + name] = getattr(value, name)
        arrays[prefix + ".lambda_boxcox"] = np.array(
            np.nan if value.lambda_boxcox is None else value.lambda_boxcox
        )

    comparison = result.comparison
    arrays["comparison.tensor_x"] = comparison.tensor_x
    arrays["comparison.tensor_y"] = comparison.tensor_y
    arrays["comparison.manifold"] = comparison.manifold
    arrays["comparison.eigenvalues"] = comparison.manifold_info["eigenvalues"]
    arrays["comparison.genes"] = np.asarray(comparison.gene_names, dtype=str)
    regulation("comparison.regulation", comparison.regulation)
    for index, knockout in enumerate(result.knockouts):
        prefix = f"knockout{index}"
        for name in ("wild_type", "knockout", "manifold"):
            arrays[prefix + "." + name] = getattr(knockout, name)
        arrays[prefix + ".eigenvalues"] = knockout.manifold_info["eigenvalues"]
        arrays[prefix + ".genes"] = np.asarray(knockout.gene_names, dtype=str)
        regulation(prefix + ".regulation", knockout.regulation)
    return arrays


def _rss_bytes():
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(value if sys.platform == "darwin" else value * 1024)


def _worker(args):
    # Set before importing either NumPy or SciPy, including direct worker use.
    os.environ.update(THREAD_ENV)
    _sources()
    import numpy as np
    import scipy
    from threadpoolctl import threadpool_info, threadpool_limits
    from cellworkflow.network import run_network_separate, run_network_workflow

    arrays, _ = _read_input(args.input, args.genes)
    counts = arrays["counts"]
    names = arrays["gene_names"]
    knockouts = names[:3].tolist()
    observed, stage_seconds, quantiles = _instrument()
    run = run_network_separate if args.worker == "separate" else run_network_workflow
    rss_before = _rss_bytes()
    with threadpool_limits(limits=1):
        pools = threadpool_info()
        started = time.perf_counter()
        result = run(counts[:, :400], counts[:, 400:], names, knockouts, **SETTINGS)
        seconds = time.perf_counter() - started
        rss_peak = _rss_bytes()
    expected = 3 if args.worker == "separate" else 2
    expected_counts = {
        "cpm_normalization": expected, "make_networks": expected,
        "tensor_decomposition_fast": expected, "pcnet_replicates": expected * 3,
    }
    if dict(observed) != expected_counts or quantiles != [0.9] * expected:
        raise AssertionError((dict(observed), quantiles))
    flattened = _flatten(result)
    base = args.output_dir / f"{args.worker}_{args.repeat_index + 1}"
    np.savez_compressed(base.with_suffix(".npz"), **flattened)
    report = {
        "arm": args.worker, "repeat": args.repeat_index + 1,
        "elapsed_seconds": seconds, "peak_rss_bytes": rss_peak,
        "peak_rss_before_compute_bytes": rss_before,
        "operations": dict(observed), "stage_seconds": dict(stage_seconds),
        "effective_pcnet_quantiles": quantiles,
        "shared_wild_type_object": all(
            item.wild_type is result.knockouts[0].wild_type for item in result.knockouts
        ),
        "nonzero_tensor_x": int(np.count_nonzero(result.comparison.tensor_x)),
        "nonzero_tensor_y": int(np.count_nonzero(result.comparison.tensor_y)),
        "nonzero_wild_type": int(np.count_nonzero(result.knockouts[0].wild_type)),
        "numeric_arrays": sum(value.dtype.kind not in "USO" for value in flattened.values()),
        "nonfinite_arrays_excluding_optional_lambda": [
            key for key, value in flattened.items()
            if value.dtype.kind not in "USO" and not key.endswith("lambda_boxcox")
            and not np.all(np.isfinite(value))
        ],
        "runtime": {
            "python": platform.python_version(), "numpy": np.__version__,
            "scipy": scipy.__version__, "platform": platform.platform(),
            "machine": platform.machine(), "host_cpu_count": os.cpu_count(),
            "rss_native_unit": "bytes" if sys.platform == "darwin" else "KiB",
            "threadpools": [
                {key: item.get(key) for key in (
                    "internal_api", "prefix", "num_threads", "version", "architecture",
                )} for item in pools
            ],
        },
    }
    base.with_suffix(".json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({key: report[key] for key in (
        "arm", "repeat", "elapsed_seconds", "peak_rss_bytes", "operations",
    )}), flush=True)


def _compare(reference_path, candidate_path):
    import numpy as np

    max_abs = dict(networks=0.0, regulation=0.0, manifold_sign_aligned=0.0, eigenvalues=0.0)
    mismatches = []
    raw_manifold_error = 0.0
    sign_flips = 0
    exact = 0
    with np.load(reference_path) as reference, np.load(candidate_path) as candidate:
        if set(reference.files) != set(candidate.files):
            raise AssertionError("output fields differ")
        for key in reference.files:
            left, right = reference[key], candidate[key]
            if left.shape != right.shape:
                mismatches.append(key)
                continue
            if left.dtype.kind in "USO":
                if not np.array_equal(left, right):
                    mismatches.append(key)
                else:
                    exact += 1
                continue
            if np.array_equal(left, right, equal_nan=True):
                exact += 1
            if key.endswith(".manifold"):
                raw_manifold_error = max(raw_manifold_error, float(np.max(np.abs(left - right))))
                right = right.copy()
                for column in range(right.shape[1]):
                    if np.dot(left[:, column], right[:, column]) < 0:
                        right[:, column] *= -1
                        sign_flips += 1
                group = "manifold_sign_aligned"
            elif ".regulation." in key:
                group = "regulation"
            elif key.endswith(".eigenvalues"):
                group = "eigenvalues"
            else:
                group = "networks"
            finite = np.isfinite(left) & np.isfinite(right)
            error = float(np.max(np.abs(left[finite] - right[finite]))) if finite.any() else 0.0
            max_abs[group] = max(max_abs[group], error)
            if not np.allclose(left, right, rtol=1e-10, atol=1e-10, equal_nan=True):
                mismatches.append(key)
    return {
        "reference": reference_path.name, "candidate": candidate_path.name,
        "arrays_checked": len(reference.files), "arrays_exact_before_sign_alignment": exact,
        "max_abs_by_group": max_abs, "manifold_max_abs_before_sign_alignment": raw_manifold_error,
        "manifold_sign_flips": sign_flips, "mismatched_arrays": mismatches,
    }


def _run(args):
    if args.repeats < 1:
        raise ValueError("repeats must be positive")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.summary.parent.mkdir(parents=True, exist_ok=True)
    # Inputs are loaded and saved in the driver; each measurement process
    # independently reloads the original source before its compute timer.
    import numpy as np

    arrays, source_shape = _read_input(args.input, args.genes)
    np.savez_compressed(args.output_dir / "selected_input.npz", **arrays)
    order = []
    for index in range(args.repeats):
        arms = ("separate", "shared") if index % 2 == 0 else ("shared", "separate")
        for arm in arms:
            command = [
                sys.executable, str(Path(__file__).resolve()), "--worker", arm,
                "--repeat-index", str(index), "--input", str(args.input.resolve()),
                "--output-dir", str(args.output_dir.resolve()), "--genes", str(args.genes),
            ]
            subprocess.run(command, env={**os.environ, **THREAD_ENV}, check=True)
            order.append(f"{arm}_{index + 1}")
    runs = {
        arm: [json.loads((args.output_dir / f"{arm}_{index + 1}.json").read_text())
              for index in range(args.repeats)]
        for arm in ("separate", "shared")
    }
    comparisons = [
        _compare(args.output_dir / "separate_1.npz", args.output_dir / f"{run}.npz")
        for run in order if run != "separate_1"
    ]
    aggregates = {}
    for arm, records in runs.items():
        elapsed = [item["elapsed_seconds"] for item in records]
        rss = [item["peak_rss_bytes"] for item in records]
        aggregates[arm] = {
            "seconds": elapsed, "median_seconds": statistics.median(elapsed),
            "min_seconds": min(elapsed), "max_seconds": max(elapsed),
            "peak_rss_bytes": rss, "median_peak_rss_bytes": statistics.median(rss),
            "operations_per_run": records[0]["operations"],
            "median_stage_seconds": {
                key: statistics.median(item["stage_seconds"][key] for item in records)
                for key in records[0]["stage_seconds"]
            },
            "all_runs_share_wild_type_across_knockouts": all(
                item["shared_wild_type_object"] for item in records
            ),
        }
    report = {
        "experiment": "scTenifoldNet plus three batched scTenifoldKnk knockouts",
        "source": {
            "path": str(args.input.resolve()), "dataset": "GSE131907", "seed": 21,
            "source_counts_shape": source_shape,
            "selected_counts_shape": list(arrays["counts"].shape),
            "gene_selection": f"first {args.genes} rows of the saved 2000-gene slice",
            "cell_selection": "all saved 800 cells, same order; no new sampling of source cells",
            "groups": {"x": "columns 0:400", "y": "columns 400:800"},
            "group_interpretation": "computational split only; not biological conditions",
            "normalization": "per-cell CPM over the selected gene rows in each group",
            "knockout_genes": arrays["gene_names"][:3].tolist(),
        },
        "settings": SETTINGS,
        "measurement": {
            "fresh_processes_per_arm": args.repeats, "execution_order": order,
            "timed_scope": "complete in-memory public calls; imports, input load, output writes excluded",
            "peak_rss_scope": "whole worker process before output serialization, including imports and input loading",
            "thread_environment": THREAD_ENV, "threadpoolctl_limit": 1,
            "baseline": "existing sc_tenifold_net + sc_tenifold_knk_many, with the same common parameters",
            "shared": "construct X/Y once; directed X CP output serves comparison and all knockouts",
        },
        "runtime": runs["separate"][0]["runtime"],
        "results": aggregates,
        "median_speedup": aggregates["separate"]["median_seconds"] / aggregates["shared"]["median_seconds"],
        "median_peak_rss_ratio_separate_over_shared": aggregates["separate"]["median_peak_rss_bytes"] / aggregates["shared"]["median_peak_rss_bytes"],
        "equivalence": {
            "rtol": 1e-10, "atol": 1e-10,
            "optional_missing_boxcox_lambda": "None stored as NaN and compared with equal_nan=True",
            "all_passed": all(not item["mismatched_arrays"] for item in comparisons),
            "comparisons": comparisons,
            "nonzero_network_entries": {key: runs["separate"][0][key] for key in (
                "nonzero_tensor_x", "nonzero_tensor_y", "nonzero_wild_type",
            )},
            "nonfinite_arrays_excluding_optional_lambda": [
                {"arm": arm, "repeat": item["repeat"], "arrays": item["nonfinite_arrays_excluding_optional_lambda"]}
                for arm, records in runs.items() for item in records
                if item["nonfinite_arrays_excluding_optional_lambda"]
            ],
        },
        "artifacts": {
            "raw_directory": str(args.output_dir.resolve()),
            "selected_input": "selected_input.npz",
            "run_outputs": [f"{name}.npz" for name in order],
            "run_measurements": [f"{name}.json" for name in order],
        },
        "limits": [
            "128 genes (or the explicit --genes subset) are a computation check, not a full transcriptome result.",
            "Common q and CP rounding are explicitly chosen; neither independent package default is changed.",
            "A fixed-seed three-run observation on this machine does not establish other scales, biological accuracy or original-R equivalence.",
            "Whole-process peak RSS includes the Python/SciPy runtime and may be dominated by input loading.",
        ],
    }
    args.summary.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({
        "summary": str(args.summary), "median_speedup": report["median_speedup"],
        "equivalence_passed": report["equivalence"]["all_passed"],
    }), flush=True)
    if not report["equivalence"]["all_passed"]:
        raise AssertionError("shared output differs; inspect saved measurements")


if __name__ == "__main__":
    arguments = _args()
    if arguments.worker:
        arguments.output_dir.mkdir(parents=True, exist_ok=True)
        _worker(arguments)
    else:
        _run(arguments)
