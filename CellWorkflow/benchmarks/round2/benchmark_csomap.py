"""800-cell affinity and embedding check, using separately installed versions.

Rprofmem tracks allocations during affinity construction. On macOS os.wait4
provides whole-worker peak RSS, including embedding and serialization; this
is intentionally distinguished from Python benchmarks' pre-serialization RSS.
"""
import argparse
import json
import os
from pathlib import Path
import statistics
import subprocess
import sys


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--old-lib", type=Path, required=True)
    p.add_argument("--new-lib", type=Path, required=True)
    p.add_argument("--rscript", required=True)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--arrays-dir", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    args.arrays_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[key] = "1"
    env.update(CSOMAP_SYMMETRIC_KERNEL="1", CSOMAP_FUSED_KERNEL="1", CSOMAP_OMP_MODE="reproducible")
    rows = []
    for repeat in range(3):
        for arm in (("old", "new") if repeat % 2 == 0 else ("new", "old")):
            arrays = args.arrays_dir / f"{arm}-{repeat}.rds"
            profile = arrays.with_suffix(".allocations.txt")
            logfile = arrays.with_suffix(".log")
            command = [args.rscript, str(Path(__file__).with_suffix(".R")),
                       str(args.old_lib if arm == "old" else args.new_lib),
                       str(args.input), str(arrays), str(profile)]
            # Own wait4 directly, avoiding subprocess reaping the child first.
            fd = os.open(logfile, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
            try:
                pid = os.posix_spawn(args.rscript, command, env,
                    file_actions=[(os.POSIX_SPAWN_DUP2, fd, 1), (os.POSIX_SPAWN_DUP2, fd, 2), (os.POSIX_SPAWN_CLOSE, fd)])
            finally:
                os.close(fd)
            _, status, usage = os.wait4(pid, 0)
            if os.waitstatus_to_exitcode(status) != 0:
                raise RuntimeError(logfile.read_text())
            row = json.loads(Path(str(arrays) + ".json").read_text())
            row.update(arm=arm, repeat=repeat+1,
                       whole_process_peak_rss_bytes=int(usage.ru_maxrss if sys.platform == "darwin" else usage.ru_maxrss*1024))
            rows.append(row)
            print(f"{arm}: {row['affinity_seconds']:.4f}s affinity; {row['affinity_allocation_bytes']/1024**2:.2f}MiB allocated; {row['whole_process_peak_rss_bytes']/1024**2:.2f}MiB RSS", flush=True)
    comparison = args.arrays_dir / "comparison.json"
    # Compare all arrays in R, including names and optimizer state, unchanged.
    code = '''
args <- commandArgs(TRUE)
reference <- readRDS(args[2]); same <- TRUE; maxP <- 0; maxY <- 0
for (path in args[-1]) {
  actual <- readRDS(path)
  same <- same && identical(reference, actual)
  maxP <- max(maxP, max(abs(reference$P - actual$P)))
  maxY <- max(maxY, max(abs(reference$embedding$Y - actual$embedding$Y)))
}
jsonlite::write_json(list(identical=same, max_abs_affinity=maxP, max_abs_coordinates=maxY), args[1], auto_unbox=TRUE)
if (!same) stop("CSOmap fixed-input outputs differ")
'''
    subprocess.run([args.rscript, "-e", code, str(comparison), *[r["arrays"] for r in rows]], env=env, check=True)
    summary = {}
    for arm in ("old", "new"):
        selected = [r for r in rows if r["arm"] == arm]
        summary[arm] = {key: statistics.median(r[key] for r in selected) for key in (
            "affinity_seconds", "embedding_seconds", "affinity_allocation_bytes", "whole_process_peak_rss_bytes",
            "full_matrix_sized_R_allocations")}
    report = dict(baseline_revision="adb0d82", input=json.loads(args.input.with_name("priors.json").read_text()),
        protocol=dict(repeats=3, fresh_processes=True, threads=1, denoise=50, epsilon=2.2251e-308,
                      affinity_timing="includes expression/LR matching, product, denoise, symmetry, epsilon and normalization; excludes input loading",
                      allocation="Rprofmem bytes during affinity; excludes C++ allocations, includes lightweight profiler overhead in elapsed time",
                      peak_memory="wait4 whole-worker RSS including runtime, input, affinity, 50-iteration embedding and output serialization",
                      embedding="50 iterations, seed 21, exact CPU default path; correctness only, not claimed as converged or sped up"),
        correctness=json.loads(comparison.read_text()), summary=summary, runs=rows,
        affinity_speedup=summary["old"]["affinity_seconds"]/summary["new"]["affinity_seconds"],
        reproduce=[sys.executable, *sys.argv])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(dict(summary=summary, correctness=report["correctness"]), indent=2))


if __name__ == "__main__":
    main()
