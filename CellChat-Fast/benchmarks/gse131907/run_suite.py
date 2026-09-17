"""Sequential GSE131907 official / archived baseline / optimized / ablation suite.

All arms run in fresh processes. Wall time is measured inside the algorithm
entry point; RSS is the entire process peak reported by macOS /usr/bin/time.
"""
from __future__ import annotations
import argparse
import json
import os
import re
import subprocess
import time
from pathlib import Path
import numpy as np
import psutil


def errors(a, b):
    diff = np.asarray(a, dtype=np.float64) - b
    return dict(max_abs=float(np.max(np.abs(diff))), rmse=float(np.sqrt(np.mean(diff * diff))))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--python", required=True)
    p.add_argument("--rscript", required=True)
    p.add_argument("--source", required=True)
    p.add_argument("--baseline", required=True)
    p.add_argument("--db", required=True)
    p.add_argument("--output-root", required=True)
    p.add_argument("--slice-dir", help="Reuse existing fixed slices, independently of the new output directory")
    p.add_argument("--repeats", type=int, default=1)
    p.add_argument("--genes", type=int, nargs="+", default=[2000, 10000])
    p.add_argument("--arms", nargs="+", default=["official", "baseline", "fast_all", "fast_off_boot_tile", "fast_off_cluster_means_pool", "fast_off_needed_genes", "fast_off_private_quantile"])
    args = p.parse_args()
    root = Path(args.output_root)
    slice_dir = Path(args.slice_dir) if args.slice_dir else root / "_slices"
    algo = root / "CellChat"
    script_dir = Path(__file__).resolve().parent
    memory = int(subprocess.check_output(["sysctl", "-n", "hw.memsize"], text=True).strip())
    memory_limit = memory - 2 * 1024**3
    base_env = os.environ.copy()
    base_env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
    # Explicit per-process Fast policy equals the 10 logical cores measured here.
    base_env["CELLCHATFAST_BOOT_WORKERS"] = str(os.cpu_count() or 1)
    base_env["LC_ALL"] = "C"
    for n_genes in args.genes:
        stem = slice_dir / f"gse131907_seed21_g{n_genes}_c800"
        meta = json.loads(stem.with_suffix(".json").read_text())
        # Saved NPZ and saved RDS use bit-identical doubles, checked outside timing.
        with np.load(stem.with_suffix(".npz")) as saved:
            np.testing.assert_array_equal(saved["expression"].ravel(order="F"), np.fromfile(str(stem) + ".roundtrip.f64", dtype="<f8"))
        for repetition in range(1, args.repeats + 1):
            for arm in args.arms:
                subdir = algo / ("ablation" if arm.startswith("fast_off_") else "results")
                subdir.mkdir(parents=True, exist_ok=True)
                prefix = subdir / f"g{n_genes}_{arm}_rep{repetition}"
                stats_path = Path(str(prefix) + ".stats.json")
                if stats_path.exists():
                    raise FileExistsError(f"Result already exists; do not silently overwrite {stats_path}")
                if arm == "official":
                    command = [args.rscript, "--vanilla", str(script_dir / "run_official.R"), str(stem.with_suffix(".rds")), args.db, str(prefix)]
                else:
                    source = args.baseline if arm == "baseline" else args.source
                    command = [args.python, str(script_dir / "run_fast.py"), "--source", source,
                        "--slice", str(stem.with_suffix(".npz")), "--output", str(prefix), "--arm", arm]
                stdout_path, stderr_path = Path(str(prefix) + ".stdout.log"), Path(str(prefix) + ".stderr.log")
                start = time.monotonic()
                monitor_peak = 0
                killed_for_memory = False
                print(f"START genes={n_genes} repetition={repetition} arm={arm}", flush=True)
                with stdout_path.open("w") as stdout, stderr_path.open("w") as stderr:
                    proc = subprocess.Popen(["/usr/bin/time", "-l", *command], stdout=stdout, stderr=stderr, env=base_env)
                    while proc.poll() is None:
                        try:
                            processes = [psutil.Process(proc.pid)] + psutil.Process(proc.pid).children(recursive=True)
                            rss = sum(x.memory_info().rss for x in processes if x.is_running())
                            monitor_peak = max(monitor_peak, rss)
                            if rss > memory_limit:
                                killed_for_memory = True
                                for child in reversed(processes):
                                    child.kill()
                                break
                        except (psutil.NoSuchProcess, psutil.AccessDenied):
                            pass
                        time.sleep(0.03)
                    returncode = proc.wait()
                stderr = stderr_path.read_text()
                found = re.search(r"(\d+)\s+maximum resident set size", stderr)
                peak = int(found.group(1)) if found else monitor_peak
                stats = json.loads(stats_path.read_text()) if stats_path.exists() else {}
                record = dict(algo="CellChat", commit=None, n_genes=n_genes, n_cells=800, seed=21,
                    arm=arm, repetition=repetition, wall_s=stats.get("wall_s"), error=None,
                    rss_gb=peak / 1e9, peak_rss_bytes=peak, status="OK" if returncode == 0 and stats else "FAIL",
                    returncode=returncode, data_path=meta["data_path"], slice_path=str(stem.with_suffix(".npz")),
                    slice_rds_path=str(stem.with_suffix(".rds")), bytes=meta["bytes"],
                    orientation="genes_by_cells", **{"hw.memsize": memory}, n_lr=meta["n_lr"],
                    n_clusters=len(meta["cluster_levels"]), n_boot=100, algorithm_seed=1,
                    process_wall_s=time.monotonic()-start, memory_limit_bytes=memory_limit,
                    rss_scope="entire fresh child process including runtime/file loading; macOS time -l maximum RSS",
                    source_kind="official package" if arm == "official" else "archived source snapshot; no Git repository",
                    source_version="2.2.0.9001" if arm == "official" else ("0.3.1" if arm == "baseline" else "0.3.2"),
                    settings=stats.get("settings", {}), output_prefix=str(prefix), subprocess_command=command)
                if returncode != 0 or not stats:
                    record["failure_stderr"] = stderr[-6000:]
                    if killed_for_memory:
                        record["status"] = "FAIL"
                        record["failure_reason"] = "Observed RSS exceeded physical-memory-minus-2GiB budget; proactively stopped, not an observed OOM"
                    elif returncode in (-9, 137):
                        record["status"] = "jetsam_or_killed"
                    elif "memory limit" in stderr or "MemoryError" in stderr or "cannot allocate vector" in stderr:
                        record["status"] = "OOM"
                else:
                    if arm == "official":
                        dimensions = stats["prob_dim"]
                        arrays = {name: np.fromfile(str(prefix) + f".{name}.f64", dtype="<f8").reshape(dimensions, order="F").transpose(2,0,1) for name in ("prob", "pval")}
                        np.savez_compressed(str(prefix) + ".npz", **arrays, cluster_names=stats["cluster_names"], lr_names=stats["lr_names"])
                        record["error"] = {name: dict(max_abs=0.0, rmse=0.0) for name in ("prob", "pval")}
                    else:
                        official = algo / "results" / f"g{n_genes}_official_rep{repetition}.npz"
                        result = np.load(str(prefix) + ".npz")
                        if official.exists():
                            ref = np.load(official)
                            np.testing.assert_array_equal(result["cluster_names"], ref["cluster_names"])
                            np.testing.assert_array_equal(result["lr_names"], ref["lr_names"])
                            record["error"] = {name: errors(result[name], ref[name]) for name in ("prob", "pval")}
                            record["accuracy_status"] = "PASS" if record["error"]["prob"]["max_abs"] < 1e-12 and record["error"]["pval"]["max_abs"] < 1e-15 else "FAIL"
                        baseline = algo / "results" / f"g{n_genes}_baseline_rep{repetition}.npz"
                        if baseline.exists() and arm != "baseline":
                            ref = np.load(baseline)
                            record["error_vs_baseline"] = {name: errors(result[name], ref[name]) for name in ("prob", "pval")}
                with (algo / "runs.jsonl").open("a") as f:
                    f.write(json.dumps(record, ensure_ascii=False, allow_nan=False) + "\n")
                print(f"DONE {arm} status={record['status']} core_s={record['wall_s']} rss_gb={record['rss_gb']:.3f} error={record['error']}", flush=True)
                if record["status"] != "OK":
                    raise RuntimeError(f"Arm failed; inspect {stderr_path}")


if __name__ == "__main__":
    main()
