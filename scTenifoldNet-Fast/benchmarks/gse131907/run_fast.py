"""One complete Net pipeline arm; instrumentation excludes artifact I/O time."""
from __future__ import annotations

import argparse
import importlib
import json
import os
import resource
import sys
import time
from pathlib import Path

import numpy as np
from scipy import sparse


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", required=True)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--arm", required=True)
    args = parser.parse_args()
    root = Path(args.output)
    root.mkdir(parents=True, exist_ok=True)
    source = Path(args.source).resolve()
    sys.path.insert(0, str(source / "src"))
    package = importlib.import_module("sctenifoldfast")
    pipeline = importlib.import_module("sctenifoldfast.pipeline")
    cp_module = importlib.import_module("sctenifoldfast.cpals")
    params = json.loads((Path(args.input) / "parameters.json").read_text())
    saved = np.load(Path(args.input) / "input.npz", allow_pickle=False)
    x, y, names = saved["x"], saved["y"], saved["gene_names"]
    draws_x, draws_y = list(saved["draws_x"]), list(saved["draws_y"])
    init = tuple(saved[f"cp_init_{i}"] for i in range(3))
    kwargs = dict(gene_names=names, qc=False, nc_n_net=10, nc_n_cells=500,
                  nc_n_comp=3, nc_symmetric=False, nc_scale_scores=True, nc_q=0.05,
                  td_k=3, td_n_decimal=1, td_max_iter=1000, td_max_error=1e-5,
                  ma_n_dim=30, seed=1, td_seed=1, cell_indices_x=draws_x,
                  cell_indices_y=draws_y, td_init_x=init, td_init_y=init,
                  keep_networks=False, pcnet_backend="auto", manifold_backend="auto")
    settings = dict(params["settings"])
    settings.update(source_version=package.__version__, source_path=str(source),
                    net_jobs=os.environ.get("SCTENIFOLD_NET_JOBS"),
                    timing_scope="complete sc_tenifold_net call, minus instrumentation and output I/O; loading excluded")
    if args.arm == "fast_off_net_pool":
        os.environ["SCTENIFOLD_NET_JOBS"] = "1"
        settings["net_jobs"] = "1"
    elif args.arm == "fast_off_pcnet_backend":
        kwargs["pcnet_backend"] = "direct"
    elif args.arm == "fast_off_memory_budget":
        kwargs["working_memory_mb"] = 1e9
    elif args.arm == "fast_off_sparse_intermediates":
        # Only storage conversion changes; stage order/parameters are retained.
        original_make = pipeline.make_networks
        def dense_intermediates(*a, **kw):
            kw["as_sparse"] = False
            return original_make(*a, **kw)
        pipeline.make_networks = dense_intermediates
    settings["pcnet_backend"] = kwargs["pcnet_backend"]
    settings["working_memory_mb"] = kwargs.get("working_memory_mb", 4096 if args.arm != "baseline" else None)
    manifest = dict(gene_names=names.tolist(), arrays={}, complete=False, stages={}, settings=settings)
    overhead = 0.0
    stage = "loading"
    stage_started = time.time()

    def instrument(callback):
        nonlocal overhead
        started = time.perf_counter()
        try:
            return callback()
        finally:
            overhead += time.perf_counter() - started

    def flush():
        (root / "manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False))

    def progress(name):
        nonlocal stage, stage_started
        stage, stage_started = name, time.time()
        (root / "progress.json").write_text(json.dumps(dict(stage=stage, entered_at=stage_started)))

    def save_array(key, value):
        if sparse.issparse(value):
            path = root / f"{key}.npz"
            sparse.save_npz(path, value, compressed=False)
            kind = "sparse_npz"
        else:
            path = root / f"{key}.npy"
            np.save(path, np.asarray(value, dtype=np.float64), allow_pickle=False)
            kind = "npy"
        manifest["arrays"][key] = dict(kind=kind, path=str(path), shape=list(value.shape))

    def wrap_stage(function, key, save_result=None):
        def run(*a, **kw):
            instrument(lambda: progress(key))
            previous_overhead = overhead
            started = time.perf_counter()
            result = function(*a, **kw)
            elapsed = time.perf_counter() - started - (overhead - previous_overhead)
            def finish():
                manifest["stages"][key] = dict(wall_s=elapsed)
                if save_result is not None:
                    save_result(result)
                flush()
            instrument(finish)
            return result
        return run

    original_make = pipeline.make_networks
    make_number = 0
    def make_observed(*a, **kw):
        nonlocal make_number
        label = "X" if make_number == 0 else "Y"
        make_number += 1
        def save_networks(values):
            for index, value in enumerate(values):
                save_array(f"net_{label}_{index:02d}", sparse.csr_matrix(value))
        return wrap_stage(original_make, f"makeNetworks_{label}", save_networks)(*a, **kw)
    pipeline.make_networks = make_observed
    original_cp = pipeline.tensor_decomposition_fast
    cp_number = 0
    def cp_observed(*a, **kw):
        nonlocal cp_number
        label = "X" if cp_number == 0 else "Y"
        cp_number += 1
        return wrap_stage(original_cp, f"tensorDecomposition_{label}",
                          lambda value: save_array(f"cp_{label}", value))(*a, **kw)
    pipeline.tensor_decomposition_fast = cp_observed
    original_als = cp_module.cp_als_sparse
    def als_observed(*a, **kw):
        result = original_als(*a, **kw)
        label = "X" if cp_number == 1 else "Y"
        def save_cp_details():
            manifest.setdefault("cp_details", {})[label] = dict(iterations=result.iterations,
                converged=bool(result.converged), residual=float(result.residual))
            for mode, factor in enumerate(result.factors):
                save_array(f"cp_factor_{label}_{mode}", factor)
        instrument(save_cp_details)
        return result
    cp_module.cp_als_sparse = als_observed
    original_manifold = pipeline.manifold_alignment
    def manifold_observed(a, b, **kw):
        instrument(lambda: (save_array("tensor_x", a), save_array("tensor_y", b), flush()))
        return wrap_stage(original_manifold, "manifoldAlignment",
                          lambda value: save_array("manifold", value[0]))(a, b, **kw)
    pipeline.manifold_alignment = manifold_observed
    pipeline.d_regulation = wrap_stage(pipeline.d_regulation, "dRegulation")
    instrument(flush)
    initial_overhead = overhead
    started = time.perf_counter()
    result = pipeline.sc_tenifold_net(x, y, **kwargs)
    wall = time.perf_counter() - started - (overhead - initial_overhead)
    lookup = {str(gene): index for index, gene in enumerate(result.regulation.gene)}
    order = np.array([lookup[str(gene)] for gene in names])
    for name, field in (("distance", "distance"), ("z", "z"), ("fc", "fc"),
                        ("p_value", "p_value"), ("p_adj", "p_adj")):
        save_array(name, getattr(result.regulation, field)[order])
    save_array("eigenvalues", result.manifold_info["eigenvalues"])
    manifest["complete"] = True
    flush()
    stats = dict(wall_s=wall, instrumentation_s=overhead - initial_overhead,
                 settings=settings, peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                 stage_wall_s={key: value["wall_s"] for key, value in manifest["stages"].items()},
                 python_version=sys.version.split()[0], numpy_version=np.__version__)
    (root / "stats.json").write_text(json.dumps(stats, indent=2, allow_nan=False))
    progress("complete")
    print(json.dumps(stats, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
