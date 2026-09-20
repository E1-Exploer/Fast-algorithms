"""Quick isolated-process distance-only benchmark; reference is a Python formula.

The original R implementation is validated separately by validate_official.py.
This script never calls the Python formula reference "official R runtime".
"""
import argparse
import json
import os
from pathlib import Path
import platform
import resource
import re
import subprocess
import sys
import tempfile
import time

import numpy as np
import scipy
from scipy import sparse

from vamfast import vam_distance


def quadratic_reference(x, sets):
    result = np.empty((x.shape[0], len(sets)))
    for j, indices in enumerate(sets):
        values = x[:, indices]
        means, variances = values.mean(axis=0), values.var(axis=0, ddof=1)
        values = values[:, (means > 0) & (variances > 0)]
        variances = variances[(means > 0) & (variances > 0)]
        inverse = np.diag(1.0 / variances)
        result[:, j] = [row @ inverse @ row for row in values]
    return result


def worker(args):
    with np.load(args.bundle) as saved:
        x = saved["expression"]
    sets = json.loads(Path(args.sets).read_text())
    if args.worker == "fast_csr":
        x = sparse.csr_matrix(x)
    times = []
    for _ in range(args.repeats):
        begin = time.perf_counter()
        scores = quadratic_reference(x, sets) if args.worker == "python_quadratic_reference" else vam_distance(x, sets)
        times.append(time.perf_counter() - begin)
    np.save(args.scores, scores)
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if platform.system() != "Darwin":
        peak *= 1024
    print(json.dumps({"arm": args.worker, "seconds": times, "median_seconds": float(np.median(times)),
                      "peak_process_rss_bytes": peak}))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--npz", help="Existing NPZ; gene_names uniquely identifies the gene axis (GSE uses genes×cells)")
    parser.add_argument("--gmt", help="GMT gene sets matched to NPZ 'genes' or 'gene_names'")
    parser.add_argument("--output", required=True)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--rscript", help="Optional original-author R distance-stage comparison")
    parser.add_argument("--r-source", help="Path to the unmodified CRAN VAM 1.1.0 R/VAM.R")
    parser.add_argument("--worker", choices=["python_quadratic_reference", "fast_dense", "fast_csr"])
    parser.add_argument("--bundle")
    parser.add_argument("--sets")
    parser.add_argument("--scores")
    args = parser.parse_args()
    if args.worker:
        worker(args)
        return
    if bool(args.rscript) != bool(args.r_source):
        parser.error("--rscript and --r-source must be provided together")
    rng = np.random.default_rng(21)
    if args.npz:
        with np.load(args.npz, allow_pickle=False) as saved:
            x = np.asarray(saved["expression"], dtype=float)
            key = "gene_names" if "gene_names" in saved else "genes"
            genes = saved[key].astype(str) if key in saved else None
        if not args.gmt or genes is None:
            parser.error("real-data runs require --gmt and NPZ gene names")
        gene_axes = [axis for axis, size in enumerate(x.shape) if size == len(genes)]
        if len(gene_axes) != 1:
            parser.error("NPZ gene names must uniquely identify the gene axis")
        if gene_axes[0] == 0:
            x = x.T
        lookup = {g: i for i, g in enumerate(genes)}
        sets, set_names = [], []
        for line in Path(args.gmt).read_text().splitlines():
            fields = line.split("\t")
            selected = list(dict.fromkeys(lookup[g] for g in fields[2:] if g in lookup))
            if len(selected) >= 2:
                sets.append(selected)
                set_names.append(fields[0])
        dataset = str(Path(args.npz).resolve())
    else:
        x = np.log1p(rng.poisson(0.25, size=(800, 2000))).astype(float)
        sets = [rng.choice(2000, int(rng.integers(15, 46)), replace=False).tolist() for _ in range(50)]
        set_names = [f"synthetic_{i}" for i in range(len(sets))]
        dataset = "synthetic Poisson(seed=21); not GSE131907"
    arms, arrays = [], []
    with tempfile.TemporaryDirectory(prefix="vam-benchmark-") as tmp:
        root = Path(tmp)
        np.savez(root / "input.npz", expression=x)
        (root / "sets.json").write_text(json.dumps(sets))
        for arm in ("python_quadratic_reference", "fast_dense", "fast_csr"):
            env = os.environ.copy()
            for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
                env[name] = "1"
            proc = subprocess.run([sys.executable, __file__, "--worker", arm, "--output", args.output,
                                   "--bundle", str(root / "input.npz"), "--sets", str(root / "sets.json"),
                                   "--scores", str(root / "scores.npy"), "--repeats", str(args.repeats)],
                                  text=True, capture_output=True, check=True, env=env)
            arms.append(json.loads(proc.stdout))
            arrays.append(np.load(root / "scores.npy"))
        if args.rscript:
            x.astype("<f8").tofile(root / "expression.f64")
            (root / "settings.json").write_text(json.dumps({"cells": x.shape[0], "genes": x.shape[1],
                                                            "sets": sets, "repeats": args.repeats}))
            command = [args.rscript, "--vanilla", str(Path(__file__).with_name("benchmark_official.R")),
                       str(Path(args.r_source).resolve()), str(root / "expression.f64"),
                       str(root / "settings.json"), str(root / "official.f64")]
            # /usr/bin/time reports the single fresh R process's full peak RSS.
            macos = platform.system() == "Darwin"
            command = ["/usr/bin/time", "-l" if macos else "-v", *command]
            proc = subprocess.run(command, text=True, capture_output=True, check=True, env=env)
            arm = json.loads(proc.stdout)
            pattern = r"(\d+)\s+maximum resident set size" if macos else r"Maximum resident set size \(kbytes\):\s*(\d+)"
            matched = re.search(pattern, proc.stderr)
            arm["peak_process_rss_bytes"] = int(matched.group(1)) * (1 if macos else 1024) if matched else None
            arms.append(arm)
            arrays.append(np.fromfile(root / "official.f64", dtype="<f8").reshape(x.shape[0], len(sets)))
    comparison_index = len(arrays) - 1 if args.rscript else 0
    for arm, scores in zip(arms, arrays):
        delta = scores - arrays[comparison_index]
        arm["reference_arm"] = arms[comparison_index]["arm"]
        arm["max_abs"] = float(np.max(np.abs(delta)))
        arm["rmse"] = float(np.sqrt(np.mean(delta * delta)))
        arm["allclose"] = bool(np.allclose(scores, arrays[comparison_index], rtol=2e-12, atol=2e-12))
    report = {"scope": "distance.sq only; original R distance stage included only when --rscript is supplied",
              "dataset": dataset, "cells": x.shape[0], "genes": x.shape[1], "gene_sets": set_names,
              "gene_set_sizes": [len(s) for s in sets],
              "expression_density": float(np.count_nonzero(x) / x.size),
              "environment": {"python": sys.version.split()[0], "numpy": np.__version__,
                              "scipy": scipy.__version__, "platform": platform.platform(),
                              "blas_threads": 1},
              "center": False, "gamma": "not implemented", "statistics_in_timing": True,
              "preprocessing_outside_timing": "file loading, input layout conversion; gene statistics are timed",
              "r_source": str(Path(args.r_source).resolve()) if args.r_source else None,
              "author_version": "CRAN VAM 1.1.0 (2023-11-05)" if args.r_source else None,
              "author_source_url": "https://github.com/cran/VAM/blob/9921c5a7cd677dac1e9fd15920a72195eb7e2842/R/VAM.R" if args.r_source else None,
              "source_change": "function body stops before if(gamma), returning already computed mahalanobis.sq; source file unmodified" if args.r_source else None,
              "arms": arms}
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    np.savez(output.with_suffix(".scores.npz"), **{arm["arm"]: scores for arm, scores in zip(arms, arrays)})
    output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
