"""Round-2 Tenifold checks against an exported, immutable repository baseline.

Each measured arm runs in a fresh single-thread process. Input loading,
fixture preparation and serialization are excluded from compute time. Process
peak RSS is read before output serialization and includes imports/input load.
CP reuse is explicitly experimental; its stopping and decimal rounding are
checked separately from the default-compatible PCR and score-only changes.
"""
from __future__ import annotations

import argparse
from collections import Counter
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
           "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS",
           "SCTENIFOLD_NET_JOBS", "SCTENIFOLDKNK_NET_JOBS", "SCTENIFOLDKNK_KO_JOBS")
for name in THREADS:
    os.environ[name] = "1"


def args_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--slice", type=Path, default=WORKSPACE / "outputs/cellchat-validation/_slices/gse131907_seed21_g2000_c800.npz")
    parser.add_argument("--output", type=Path, default=WORKSPACE / "outputs/shared-optimization-round2/tenifold")
    parser.add_argument("--report", type=Path, default=Path(__file__).parent / "results/tenifold.json")
    parser.add_argument("--pcr-genes", type=int, default=2000)
    parser.add_argument("--network-genes", type=int, default=128)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--workloads", nargs="+", choices=("pcr", "cp_reuse", "knk_scores", "workflow"),
                        default=["pcr", "cp_reuse", "knk_scores", "workflow"])
    parser.add_argument("--prepare-only", action="store_true")
    parser.add_argument("--worker", choices=("baseline", "current", "prepare"))
    parser.add_argument("--workload")
    parser.add_argument("--run", type=Path)
    return parser.parse_args()


def source_root(args):
    return args.baseline if args.worker in ("baseline", "prepare") else REPO


def configure_sources(args):
    for package in ("scTenifoldNet-Fast", "scTenifoldKnk-Fast", "CellWorkflow"):
        sys.path.insert(0, str(source_root(args) / package / "src"))


def read_slice(args):
    import numpy as np
    with np.load(args.slice, allow_pickle=False) as data:
        counts = data["counts"]
        if counts.shape[1] != 800 or not 3 <= args.pcr_genes <= counts.shape[0]:
            raise ValueError("requires the saved 800 cells and an available PCR gene range")
        if not 3 <= args.network_genes <= counts.shape[0]:
            raise ValueError("network gene range exceeds the saved input")
        identity = {key: data[key] for key in
                    ("gene_names", "gene_indices", "cell_barcodes", "cell_indices")}
    return counts, identity


def prepare(args):
    import numpy as np
    from sctenifoldfast import cpm_normalization, make_networks, tensor_decomposition_fast
    counts, identity = read_slice(args)
    names = identity["gene_names"][:args.network_genes]
    selected = counts[:args.network_genes, :400]
    networks = make_networks(cpm_normalization(selected), names, n_net=3, n_cells=200,
                             n_comp=3, q=.9, seed=21, n_jobs=1, backend="secular", as_sparse=True)
    wild = tensor_decomposition_fast(networks, rank=3, max_iter=50, tol=1e-5,
                                     n_decimal=3, seed=21)
    args.output.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output / "prepared.npz", raw_tensor=wild,
                         **{f"network_{i}": net.toarray() for i, net in enumerate(networks)},
                         **identity)
    (args.output / "preparation.json").write_text(json.dumps({
        "source_repository": str(source_root(args)), "source_slice": str(args.slice),
        "network_shape": [args.network_genes, 400], "all_source_cells": 800,
        "pcnet": {"n_net": 3, "n_cells": 200, "n_comp": 3, "q": .9, "seed": 21},
        "cp": {"rank": 3, "max_iter": 50, "tol": 1e-5, "n_decimal": 3, "seed": 21},
    }, indent=2) + "\n")


def retained_bytes(results):
    seen, total = set(), 0
    for result in results:
        for name in ("wild_type", "knockout", "manifold"):
            value = getattr(result, name)
            if value is not None and id(value) not in seen:
                total += value.nbytes
                seen.add(id(value))
    return total


def regulation_arrays(prefix, result):
    import numpy as np
    arrays = {prefix + "genes": np.asarray(result.regulation.gene, dtype=str)}
    for name in ("distance", "z", "fc", "p_value", "p_adj"):
        arrays[prefix + name] = getattr(result.regulation, name)
    arrays[prefix + "eigenvalues"] = result.manifold_info["eigenvalues"]
    return arrays


def worker(args):
    import numpy as np
    import scipy
    from scipy import sparse
    from threadpoolctl import threadpool_info, threadpool_limits
    from sctenifoldfast import cp_als_sparse, standardize_like_r
    import sctenifoldknkfast.pipeline as knk
    pc = importlib.import_module("sctenifoldfast.pcnet")
    counts, identity = read_slice(args)
    counters = Counter()
    settings = {}
    with np.load(args.output / "prepared.npz", allow_pickle=False) as fixture:
        for key in identity:
            np.testing.assert_array_equal(identity[key], fixture[key])
        networks = [sparse.csr_matrix(fixture[f"network_{i}"]) for i in range(3)]
        raw_tensor = fixture["raw_tensor"]
    if args.workload == "pcr":
        expression = standardize_like_r(counts[:args.pcr_genes])
        original = pc.secular_topr_batch

        def observe(values, coordinates, components, **kwargs):
            counters["secular_calls"] += 1
            counters["largest_gene_block"] = max(counters["largest_gene_block"], coordinates.shape[1])
            return original(values, coordinates, components, **kwargs)

        pc.secular_topr_batch = observe
    elif args.workload == "cp_reuse":
        original = sparse.csr_matrix.__matmul__

        def observe(self, other):
            if getattr(other, "shape", None) == (args.network_genes, 3):
                counters["sparse_matrix_products"] += 1
            return original(self, other)

        sparse.csr_matrix.__matmul__ = observe
    elif args.workload == "knk_scores":
        # Same explicit start in both arms: otherwise ARPACK's random start
        # can hide exact equality of the structured operators themselves.
        manifold = importlib.import_module("sctenifoldknkfast.manifold_knk")
        for name in ("eigs", "eigsh"):
            eigensolver = getattr(manifold, name)

            def fixed_start(operator, *values, _solver=eigensolver, **kwargs):
                kwargs["v0"] = np.random.default_rng(21).standard_normal(operator.shape[0])
                return _solver(operator, *values, **kwargs)

            setattr(manifold, name, fixed_start)
        counters["dense_knockout_matrices"] = 0
        original = knk.apply_knockout

        def observe(*values, **kwargs):
            counters["dense_knockout_matrices"] += 1
            return original(*values, **kwargs)

        knk.apply_knockout = observe
    else:
        from cellworkflow.network import run_network_workflow
    names = identity["gene_names"][:args.network_genes]
    kos = list(map(str, names[:3]))
    with threadpool_limits(limits=1):
        start = time.perf_counter()
        if args.workload == "pcr":
            coefficients = pc.pcr_coefficients_secular(expression, 3, n_jobs=1)
            settings = {"genes": args.pcr_genes, "cells": 800, "components": 3,
                        "current_gene_chunk": 256}
        elif args.workload == "cp_reuse":
            cp_kwargs = {"reuse_products": True} if args.worker == "current" else {}
            result = cp_als_sparse(networks, rank=3, max_iter=50, tol=1e-5, seed=21, **cp_kwargs)
            settings = {"genes": args.network_genes, "networks": 3, "rank": 3,
                        "max_iter": 50, "tol": 1e-5, "seed": 21,
                        "reuse_products": args.worker == "current"}
        elif args.workload == "knk_scores":
            ko_kwargs = {"scores_only": True} if args.worker == "current" else {}
            results = knk.knockout_tensor_network(raw_tensor, kos, gene_names=names,
                                                  manifold_backend="structured", n_jobs=1, **ko_kwargs)
            settings = {"genes": args.network_genes, "kos": kos, "scores_only": args.worker == "current",
                        "manifold_backend": "structured", "ma_n_dim": 2,
                        "arpack_start": "same explicit standard-normal v0, seed 21, both arms"}
        else:
            settings = dict(pcnet_q=.9, td_n_decimal=3, nc_n_net=3, nc_n_cells=200,
                            nc_n_comp=3, td_k=3, td_max_iter=50, td_max_error=1e-5,
                            net_ma_n_dim=2, knk_ma_n_dim=2, pcnet_backend="secular",
                            manifold_backend="dense", seed=21, n_jobs=1)
            result = run_network_workflow(counts[:args.network_genes, :400],
                                          counts[:args.network_genes, 400:], names, kos, **settings)
        seconds = time.perf_counter() - start
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        pools = threadpool_info()
    arrays, extra = {}, {}
    if args.workload == "pcr":
        arrays["coefficients"] = coefficients
        arrays["filtered_network"] = pc._assemble_network(coefficients.copy(), gene_names=identity["gene_names"][:args.pcr_genes],
                                                           scale_scores=True, symmetric=False, q=.9)
    elif args.workload == "cp_reuse":
        arrays = {"network": result.network, "rounded_1": np.round(result.network, 1),
                  "rounded_3": np.round(result.network, 3), "lambdas": result.lambdas}
        extra = {"iterations": result.iterations, "converged": result.converged,
                 "residual": result.residual}
    elif args.workload == "knk_scores":
        for i, item in enumerate(results):
            arrays.update(regulation_arrays(f"ko{i}_", item))
        extra["retained_network_and_coordinate_bytes"] = retained_bytes(results)
    else:
        arrays.update(regulation_arrays("comparison_", result.comparison))
        arrays.update(tensor_x=result.comparison.tensor_x, tensor_y=result.comparison.tensor_y)
        for i, item in enumerate(result.knockouts):
            arrays.update(regulation_arrays(f"ko{i}_", item))
            arrays[f"ko{i}_wild"] = item.wild_type
            arrays[f"ko{i}_knockout"] = item.knockout
    args.run.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.run / "values.npz", **arrays)
    record = {"arm": args.worker, "workload": args.workload, "seconds": seconds,
              "peak_rss_bytes": int(rss if sys.platform == "darwin" else rss * 1024),
              "counters": dict(counters), "settings": settings, **extra,
              "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                          "scipy": scipy.__version__, "threadpools": pools,
                          "source_repository": str(source_root(args))}}
    (args.run / "measurement.json").write_text(json.dumps(record, indent=2) + "\n")


def compare(reference, candidate, workload):
    import numpy as np
    errors, exact, changed = {}, {}, {}
    with np.load(reference) as left, np.load(candidate) as right:
        assert set(left.files) == set(right.files)
        for key in left.files:
            a, b = left[key], right[key]
            assert a.shape == b.shape
            exact[key] = bool(np.array_equal(a, b))
            if a.dtype.kind in "USO":
                assert exact[key]
                continue
            errors[key] = float(np.max(np.abs(a - b), initial=0))
            changed[key] = int(np.count_nonzero(a != b))
            if workload != "cp_reuse":
                tolerance = 1e-12 if workload == "pcr" else 1e-10
                np.testing.assert_allclose(b, a, rtol=tolerance, atol=tolerance)
                if key == "filtered_network":
                    np.testing.assert_array_equal(a == 0, b == 0)
    return {"max_absolute_errors": errors, "exact_arrays": exact, "changed_entries": changed}


def driver(args):
    import numpy as np
    if args.repeats < 1:
        raise ValueError("repeats must be positive")
    base = [sys.executable, str(Path(__file__).resolve()), "--baseline", str(args.baseline.resolve()),
            "--slice", str(args.slice.resolve()), "--output", str(args.output.resolve()),
            "--pcr-genes", str(args.pcr_genes), "--network-genes", str(args.network_genes)]
    subprocess.run(base + ["--worker", "prepare"], check=True)
    if args.prepare_only:
        return
    cases = {}
    for workload in args.workloads:
        runs = {"baseline": [], "current": []}
        for repeat in range(args.repeats):
            for arm in (("baseline", "current") if repeat % 2 == 0 else ("current", "baseline")):
                run = args.output / workload / f"{arm}_{repeat}"
                subprocess.run(base + ["--worker", arm, "--workload", workload, "--run", str(run.resolve())], check=True)
                runs[arm].append(json.loads((run / "measurement.json").read_text()))
        differences = [compare(args.output / workload / "baseline_0/values.npz",
                               args.output / workload / f"{arm}_{i}/values.npz", workload)
                       for arm in runs for i in range(args.repeats)]
        medians = {arm: {field: float(np.median([row[field] for row in rows]))
                         for field in ("seconds", "peak_rss_bytes")} for arm, rows in runs.items()}
        compatibility = {"all_arrays_bit_identical": all(all(item["exact_arrays"].values()) for item in differences)}
        if workload == "cp_reuse":
            reference_stop = (runs["baseline"][0]["iterations"], runs["baseline"][0]["converged"])
            compatibility.update(
                all_runs_same_stopping=all((row["iterations"], row["converged"]) == reference_stop
                                          for records in runs.values() for row in records),
                rounded_1_unchanged=all(item["exact_arrays"]["rounded_1"] for item in differences),
                rounded_3_unchanged=all(item["exact_arrays"]["rounded_3"] for item in differences),
                default_enabled=False,
            )
        cases[workload] = {"runs": runs, "medians": medians, "comparisons": differences,
                           "compatibility": compatibility,
                           "speedup": medians["baseline"]["seconds"] / medians["current"]["seconds"]}
        print(json.dumps({"case": workload, "medians": medians, "speedup": cases[workload]["speedup"]}), flush=True)
    report = {"baseline_commit": "adb0d82", "baseline_export": str(args.baseline.resolve()),
              "source_slice": str(args.slice.resolve()), "pcr_shape": [args.pcr_genes, 800],
              "network_shape": [args.network_genes, 800],
              "source_cells": "same saved seed-21 800 cells; no reselection",
              "network_scope": "first selected gene rows; X first 400 cells/Y last 400, computational groups only",
              "timing": "3 fresh processes per arm by default, alternating; one call, no warmup; imports/load/preparation/writes excluded",
              "memory": "whole-process ru_maxrss after computation, before output serialization; includes runtime and loading",
              "cp_scope": "opt-in reuse_products=True; raw differences, rounded edge changes, stopping reported; default remains False",
              "knk_scope": "both arms requested for regulation comparison; baseline retains default network outputs, current explicitly scores_only=True",
              "thread_environment": {key: os.environ[key] for key in THREADS},
              "cases": cases, "raw_artifacts": str(args.output.resolve())}
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    args = args_parser()
    if args.worker:
        configure_sources(args)
        prepare(args) if args.worker == "prepare" else worker(args)
    else:
        driver(args)
