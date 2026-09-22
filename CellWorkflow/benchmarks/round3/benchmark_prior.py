"""Sparse prior-edge representation versus the frozen complete round-2 tree.

Uses the existing GSE131907 seed-21 2000-gene/800-cell slice and local real
DoRothEA A/B/C edges. Three fresh processes per arm, one thread, alternating
order; no synthetic edges, larger cell samples, warmup or inferred baseline.
"""
from __future__ import annotations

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
import time

REPO = Path(__file__).resolve().parents[3]
WORKSPACE = REPO.parent
THREADS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS",
           "SCTENIFOLD_NET_JOBS")
for name in THREADS:
    os.environ[name] = "1"


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, default=WORKSPACE / "work/shared-optimization-round3/baseline")
    parser.add_argument("--slice", type=Path, default=WORKSPACE / "outputs/cellchat-validation/_slices/gse131907_seed21_g2000_c800.npz")
    parser.add_argument("--prior", type=Path, default=WORKSPACE / "work/new-methods/source/dorothea_abc.tsv")
    parser.add_argument("--output", type=Path, default=WORKSPACE / "outputs/shared-optimization-round3/prior")
    parser.add_argument("--report", type=Path, default=Path(__file__).parent / "results/prior.json")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--workloads", nargs="+", choices=("filter", "pcnet", "make_networks"),
                        default=["filter", "pcnet", "make_networks"])
    parser.add_argument("--worker", choices=("prepare", "baseline", "current"))
    parser.add_argument("--workload")
    parser.add_argument("--run", type=Path)
    return parser.parse_args()


def source_root(args):
    return args.baseline if args.worker in ("prepare", "baseline") else REPO


def read_inputs(args):
    import numpy as np
    with np.load(args.slice, allow_pickle=False) as data:
        counts = data["counts"]
        if counts.shape != (2000, 800):
            raise ValueError("requires the unchanged saved 2000-gene/800-cell slice")
        identity = {key: data[key] for key in
                    ("gene_names", "gene_indices", "cell_barcodes", "cell_indices")}
    edges, input_rows = [], 0
    with args.prior.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            input_rows += 1
            if row["confidence"] in {"A", "B", "C"}:
                edges.append((row["tf"], row["target"]))
    available = set(map(str, identity["gene_names"]))
    retained = [edge for edge in edges if edge[0] in available and edge[1] in available]
    metadata = {"input_rows": input_rows, "abc_rows": len(edges),
                "retained_rows": len(retained), "retained_unique_edges": len(set(retained)),
                "retained_self_rows": sum(a == b for a, b in retained),
                "retained_tfs": len({a for a, b in retained}),
                "retained_targets": len({b for a, b in retained}),
                "role": "two-column incidence only; mor/confidence are not numeric edge weights; repeated rows count repeatedly"}
    return counts, identity, np.asarray(edges, dtype=str).reshape(-1, 2), metadata


def prepare(args):
    import numpy as np
    from sctenifoldfast import standardize_like_r
    from sctenifoldfast.pcnet import pcr_coefficients_secular
    counts, identity, _edges, prior = read_inputs(args)
    coefficients = pcr_coefficients_secular(standardize_like_r(counts), 3, n_jobs=1)
    args.output.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output / "prepared.npz", coefficients=coefficients, **identity)
    (args.output / "preparation.json").write_text(json.dumps({
        "source_repository": str(source_root(args)), "source_slice": str(args.slice),
        "coefficients": "baseline secular PCR, 3 components; before scaling, symmetrization and quantile",
        "prior": prior,
    }, indent=2) + "\n")


def instrument(pc, networks, counters):
    import numpy as np
    if hasattr(pc, "_index_prior"):
        prepare_original, index_original = pc._prepare_prior_edges, pc._index_prior

        def observe_prepare(prior, genes, **kwargs):
            if prior is not None and not isinstance(prior, pc._PriorEdges):
                counters["edge_list_parses"] += 1
            return prepare_original(prior, genes, **kwargs)

        def observe_index(*args, **kwargs):
            value = index_original(*args, **kwargs)
            if isinstance(value, pc._IndexedPrior):
                counters["sparse_index_maps"] += 1
                counters["indexed_edge_occurrences"] += len(value.weights)
                counters["max_prior_array_bytes"] = max(counters["max_prior_array_bytes"],
                    value.rows.nbytes + value.columns.nbytes + value.weights.nbytes)
            return value

        pc._prepare_prior_edges = networks._prepare_prior_edges = observe_prepare
        pc._index_prior = observe_index
        counters["dense_prior_masks"] = 0
    else:
        original = pc.prior_mask_from_edges

        def observe_dense(*args, **kwargs):
            value = original(*args, **kwargs)
            counters["edge_list_parses"] += 1
            counters["dense_prior_masks"] += 1
            counters["max_prior_array_bytes"] = max(counters["max_prior_array_bytes"], value.nbytes)
            counters["indexed_edge_occurrences"] += int(np.count_nonzero(value))
            return value

        pc.prior_mask_from_edges = observe_dense


def worker(args):
    import numpy as np
    import scipy
    from threadpoolctl import threadpool_info, threadpool_limits
    from sctenifoldfast import make_networks, pcnet
    pc = importlib.import_module("sctenifoldfast.pcnet")
    networks = importlib.import_module("sctenifoldfast.networks")
    counts, identity, edges, prior_metadata = read_inputs(args)
    names = identity["gene_names"]
    coefficients = None
    if args.workload == "filter":
        with np.load(args.output / "prepared.npz", allow_pickle=False) as fixture:
            for name, values in identity.items():
                np.testing.assert_array_equal(values, fixture[name])
            coefficients = fixture["coefficients"]
    counters = Counter()
    instrument(pc, networks, counters)
    common = dict(gene_names=names, scale_scores=True, symmetric=False, q=.9)
    with threadpool_limits(limits=1):
        started = time.perf_counter()
        if args.workload == "filter":
            if args.worker == "baseline":
                prior = pc.prior_mask_from_edges(edges, names, 2000)
            else:
                prior = pc._index_prior(edges, names, 2000)
            result = pc._assemble_network(coefficients, prior_mask=prior, **common)
            settings = {"scale_scores": True, "symmetric": False, "q": .9,
                        "includes": "edge preparation plus postprocessing, PCR coefficient construction excluded"}
        elif args.workload == "pcnet":
            result, selected = pcnet(counts, n_comp=3, prior_network=edges,
                                      backend="secular", n_jobs=1, **common)
            settings = {"n_comp": 3, "scale_scores": True, "symmetric": False,
                        "q": .9, "backend": selected, "n_jobs": 1}
        else:
            result = make_networks(counts, names, n_net=3, n_cells=400, n_comp=3,
                scale_scores=True, symmetric=False, q=.9, prior_network=edges,
                backend="secular", seed=21, n_jobs=1, pcnet_n_jobs=1, as_sparse=True)
            settings = {"n_net": 3, "n_cells": 400, "n_comp": 3, "scale_scores": True,
                        "symmetric": False, "q": .9, "backend": "secular", "seed": 21,
                        "n_jobs": 1, "pcnet_n_jobs": 1, "as_sparse": True}
        seconds = time.perf_counter() - started
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        pools = threadpool_info()
    arrays = dict(identity)
    if isinstance(result, list):
        for i, net in enumerate(result):
            arrays.update({f"network{i}_data": net.data, f"network{i}_indices": net.indices,
                           f"network{i}_indptr": net.indptr, f"network{i}_shape": np.asarray(net.shape)})
    else:
        arrays["network"] = result
    args.run.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.run / "values.npz", **arrays)
    record = {"arm": args.worker, "workload": args.workload, "seconds": seconds,
              "peak_rss_bytes": int(rss if sys.platform == "darwin" else rss * 1024),
              "counters": dict(counters), "settings": settings, "prior": prior_metadata,
              "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                          "scipy": scipy.__version__, "threadpools": pools,
                          "source_repository": str(source_root(args))}}
    (args.run / "measurement.json").write_text(json.dumps(record, indent=2) + "\n")


def compare(reference, candidate):
    import numpy as np
    comparisons = {}
    with np.load(reference) as left, np.load(candidate) as right:
        assert set(left.files) == set(right.files)
        for key in left.files:
            a, b = left[key], right[key]
            np.testing.assert_array_equal(a, b)
            comparisons[key] = {"shape": list(a.shape), "exact": bool(np.array_equal(a, b))}
            if a.dtype.kind in "fiu":
                comparisons[key]["max_absolute_error"] = float(np.max(np.abs(a - b), initial=0))
                comparisons[key]["changed_entries"] = int(np.count_nonzero(a != b))
    return comparisons


def driver(args):
    import numpy as np
    if args.repeats < 1:
        raise ValueError("repeats must be positive")
    base = [sys.executable, str(Path(__file__).resolve()), "--baseline", str(args.baseline.resolve()),
            "--slice", str(args.slice.resolve()), "--prior", str(args.prior.resolve()),
            "--output", str(args.output.resolve())]
    if "filter" in args.workloads:
        subprocess.run(base + ["--worker", "prepare"], check=True)
    cases = {}
    for workload in args.workloads:
        runs = {"baseline": [], "current": []}
        for repeat in range(args.repeats):
            for arm in (("baseline", "current") if repeat % 2 == 0 else ("current", "baseline")):
                run = args.output / workload / f"{arm}_{repeat}"
                subprocess.run(base + ["--worker", arm, "--workload", workload,
                                      "--run", str(run.resolve())], check=True)
                runs[arm].append(json.loads((run / "measurement.json").read_text()))
        differences = {f"{arm}_{i}": compare(args.output / workload / "baseline_0/values.npz",
                                args.output / workload / f"{arm}_{i}/values.npz")
                       for arm in runs for i in range(args.repeats)}
        medians = {arm: {field: float(np.median([row[field] for row in rows]))
                         for field in ("seconds", "peak_rss_bytes")} for arm, rows in runs.items()}
        cases[workload] = {"runs": runs, "medians": medians, "comparisons": differences,
                           "all_arrays_exact": all(row["exact"] for run in differences.values()
                                                   for row in run.values()),
                           "speedup": medians["baseline"]["seconds"] / medians["current"]["seconds"]}
        print(json.dumps({"case": workload, "medians": medians,
                          "speedup": cases[workload]["speedup"]}), flush=True)
    report = {"baseline": "complete frozen round-2 working tree at round-3 start; includes uncommitted round-2 changes, not git HEAD alone",
              "baseline_export": str(args.baseline.resolve()), "source_slice": str(args.slice.resolve()),
              "prior": str(args.prior.resolve()), "shape": [2000, 800],
              "cell_scope": "same saved seed-21 cells and order; three network replicates draw 400 columns with replacement from these 800",
              "repeats_per_arm": args.repeats,
              "timing": "fresh process per arm/repeat, alternating order; one timed call; imports/input loading/PCR fixture construction/output writes excluded",
              "memory": "whole-process ru_maxrss after computation, before output serialization; includes imports and loading; prior-array counters exclude Python edge-name objects",
              "prior_scope": "real generic human DoRothEA A/B/C edges, not lung-specific experimental GRN; membership only, not mor weights",
              "thread_environment": {key: os.environ[key] for key in THREADS},
              "cases": cases, "raw_artifacts": str(args.output.resolve())}
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    args = arguments()
    if args.worker:
        sys.path.insert(0, str(source_root(args) / "scTenifoldNet-Fast/src"))
        prepare(args) if args.worker == "prepare" else worker(args)
    else:
        driver(args)
