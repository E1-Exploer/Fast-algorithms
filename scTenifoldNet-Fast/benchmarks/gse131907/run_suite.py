"""Sequential official/baseline/current/ablation Net validation on fixed GSE data."""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import time
from pathlib import Path

import psutil

from common import compare_manifests


ARMS = ["official", "baseline", "fast_all", "fast_off_net_pool", "fast_off_pcnet_backend"]


def read_json_if_present(path):
    try:
        return json.loads(Path(path).read_text())
    except (FileNotFoundError, json.JSONDecodeError):
        return None


def execute(command, directory, env, memory_limit, official_timeout):
    directory.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    peak = 0
    reason = None
    stopped_stage = None
    progress = None
    with (directory / "stdout.log").open("w") as stdout, (directory / "stderr.log").open("w") as stderr:
        process = subprocess.Popen(["/usr/bin/time", "-l", *command], stdout=stdout, stderr=stderr, env=env)
        (directory / "process.json").write_text(json.dumps(dict(pid=process.pid, command=command, started_at=time.time())))
        while process.poll() is None:
            processes = []
            try:
                parent = psutil.Process(process.pid)
                processes = [parent] + parent.children(recursive=True)
                rss = 0
                for item in processes:
                    try:
                        rss += item.memory_info().rss
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        pass
                peak = max(peak, rss)
                progress = read_json_if_present(directory / "progress.json") or progress
                if rss > memory_limit:
                    reason = "memory_budget_stop"
                elif (official_timeout is not None and progress and
                      time.monotonic() - started > official_timeout and
                      time.time() - progress["entered_at"] > 7200):
                    reason = "official_same_hotspot_over_two_hours"
                    stopped_stage = progress["stage"]
                if reason:
                    for item in reversed(processes):
                        try:
                            item.kill()
                        except (psutil.NoSuchProcess, psutil.AccessDenied):
                            pass
                    break
            except (psutil.NoSuchProcess, psutil.AccessDenied):
                pass
            time.sleep(0.05)
        returncode = process.wait()
    stderr_text = (directory / "stderr.log").read_text(errors="replace")
    match = re.search(r"(\d+)\s+maximum resident set size", stderr_text)
    if match:
        peak = max(peak, int(match.group(1)))
    return dict(returncode=returncode, process_wall_s=time.monotonic() - started,
                peak_rss_bytes=peak, stop_reason=reason, stopped_stage=stopped_stage,
                last_progress=progress, failure_stderr=stderr_text[-8000:])


def write_summary(root):
    records = [json.loads(line) for line in (root / "runs.jsonl").read_text().splitlines() if line.strip()]
    lines = ["# scTenifoldNet GSE131907 validation", "",
             "All conditions reuse the existing seed-21 800-cell slices. Saved clusters C00–C03 form X; remaining clusters form Y. These are computational comparison groups, not disease annotations.", "",
             "The timed region is the complete pipeline, excluding package/data loading and observation/output writing. RSS is the fresh process peak including those operations. Parameters retain 10 networks × 500 replacement-sampled cells, 3 PCs, CP rank 3 / 1000 iterations / 1e-5 tolerance / one decimal, and 30 manifold dimensions; QC is disabled on both sides to preserve the fixed slices.", "",
             "| algo | commit | n_genes | n_cells | seed | arm | wall_s | error | rss_gb | status | execution | validation |",
             "|---|---|---:|---:|---:|---|---:|---|---:|---|---|---|"]
    for row in records:
        error = row.get("error") or {}
        primary = {key: error[key].get("max_abs") for key in ("tensor_x", "tensor_y", "manifold", "distance", "z", "p_value") if key in error}
        lines.append(f"| scTenifoldNet | {row['commit']} | {row['n_genes']} | 800 | 21 | {row['arm']} | {row['wall_s']} | {json.dumps(primary)} | {row['rss_gb']:.3f} | {row['status']} | {row.get('execution_status')} | {row.get('validation_status')} |")
    lines += ["", "Full network, CP factor/tensor, sign-aligned manifold, and gene-ordered scoring errors are in runs.jsonl. Process completion alone is not validation success. For newly collected records, existing R-golden tolerances apply to manifold, distance, Z, and p-values. Complete pcNet networks, CP factors/tensors, fold changes, adjusted p-values, and eigenvalues retain full diagnostic errors and exact-equality flags because no general official tolerance is defined for those outputs. Each recorded criterion and its source remain in runs.jsonl and determine the original status. Earlier records may contain the transferred prior-enabled RSpectra pcNet bound of max_abs < 5e-12; neither --resume nor summary generation reevaluates or rewrites those records. Their separate scope review preserves original statuses alongside reviewed statuses. Overall PASS applies to the established criteria against the official reference and output completeness/finite values; it does not establish a general pcNet or CP accuracy standard. Baseline and fast_all comparison statuses/coverage remain diagnostic, so their partial outputs do not independently fail a complete result that passes the official comparison. Missing arrays/stages, shape errors, nonfinite values, or missing complete official reference prevent OK. Memory-budget stops are FAIL; only observed allocation errors are OOM. A severe timeout requires an observed official run over two hours in the same reported hotspot. All requested arms continue before any main failure produces a nonzero suite exit.", ""]
    (root / "SUMMARY.md").write_text("\n".join(lines))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--python", required=True)
    parser.add_argument("--rscript", required=True)
    parser.add_argument("--rlib", required=True)
    parser.add_argument("--source", required=True)
    parser.add_argument("--repository", help="Git checkout used for provenance when --source is a frozen snapshot")
    parser.add_argument("--baseline", required=True)
    parser.add_argument("--slice-dir", required=True)
    parser.add_argument("--output-root", required=True)
    parser.add_argument("--genes", nargs="+", type=int, default=[2000, 10000])
    parser.add_argument("--arms", nargs="+", choices=ARMS + ["fast_off_memory_budget", "fast_off_sparse_intermediates"], default=ARMS)
    parser.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    parser.add_argument("--repetition", type=int, default=1)
    parser.add_argument("--official-timeout-seconds", type=int, default=7500)
    parser.add_argument("--prepare-only", action="store_true")
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    if args.official_timeout_seconds <= 7200:
        raise ValueError("The protocol permits severe_timeout only after an actual run longer than two hours")
    scripts = Path(__file__).resolve().parent
    source = Path(args.source).resolve()
    repository = Path(args.repository).resolve() if args.repository else scripts.parents[2]
    root = Path(args.output_root).resolve() / "scTenifoldNet"
    root.mkdir(parents=True, exist_ok=True)
    memory = int(subprocess.check_output(["sysctl", "-n", "hw.memsize"], text=True).strip())
    memory_limit = memory - 2 * 1024**3
    commit = subprocess.check_output(["git", "-C", str(repository), "rev-parse", "HEAD"], text=True).strip()
    dirty = subprocess.check_output(["git", "-C", str(repository), "status", "--porcelain", "--", "scTenifoldNet-Fast"], text=True).strip()
    env = os.environ.copy()
    env.update(R_LIBS_USER=str(Path(args.rlib).resolve()), PYTHONDONTWRITEBYTECODE="1",
               OPENBLAS_NUM_THREADS=str(args.threads), OMP_NUM_THREADS=str(args.threads),
               MKL_NUM_THREADS=str(args.threads), VECLIB_MAXIMUM_THREADS=str(args.threads),
               NUMEXPR_NUM_THREADS=str(args.threads), SCTENIFOLD_NET_JOBS=str(args.threads),
               LC_ALL="C")
    existing = []
    if (root / "runs.jsonl").exists():
        existing = [json.loads(line) for line in (root / "runs.jsonl").read_text().splitlines() if line.strip()]
    for requested_genes in args.genes:
        stem = Path(args.slice_dir).resolve() / f"gse131907_seed21_g{requested_genes}_c800"
        prepared = root / "inputs" / f"g{requested_genes}"
        if not (prepared / "input.rds").exists():
            prepared.mkdir(parents=True, exist_ok=True)
            subprocess.run([args.rscript, "--vanilla", str(scripts / "prepare_inputs.R"),
                            str(stem.with_suffix(".rds")), str(prepared)], env=env, check=True)
        if not (prepared / "input.npz").exists():
            subprocess.run([args.python, str(scripts / "finish_inputs.py"), str(prepared)], env=env, check=True)
        params = json.loads((prepared / "parameters.json").read_text())
        if args.prepare_only:
            continue
        for arm in args.arms:
            prior_record = [row for row in existing if row["requested_n_genes"] == requested_genes and
                            row["arm"] == arm and row["repetition"] == args.repetition]
            if prior_record:
                if args.resume:
                    print(f"REUSE recorded genes={requested_genes} arm={arm}", flush=True)
                    continue
                raise FileExistsError("Arm already recorded; use --resume or a new repetition/output root")
            parent = "ablation" if arm.startswith("fast_off_") else "results"
            directory = root / parent / f"g{requested_genes}_{arm}_rep{args.repetition}"
            if directory.exists():
                raise FileExistsError(f"Unrecorded arm output exists; inspect live process/evidence before restarting: {directory}")
            if arm == "official":
                command = [args.rscript, "--vanilla", str(scripts / "run_official.R"),
                           str(prepared), str(directory), str(args.threads)]
            else:
                command = [args.python, str(scripts / "run_fast.py"), "--source",
                           str(Path(args.baseline).resolve()) if arm == "baseline" else str(source),
                           "--input", str(prepared), "--output", str(directory), "--arm", arm]
            print(f"START genes={requested_genes} arm={arm}", flush=True)
            outcome = execute(command, directory, env, memory_limit,
                              args.official_timeout_seconds if arm == "official" else None)
            stats = read_json_if_present(directory / "stats.json")
            manifest = read_json_if_present(directory / "manifest.json")
            complete = outcome["returncode"] == 0 and stats is not None and manifest is not None and manifest.get("complete")
            record = dict(algo="scTenifoldNet", commit=commit, source_dirty=bool(dirty) if arm not in ("official", "baseline") else False,
                source_state="official CRAN 1.4" if arm == "official" else ("frozen 0.3.1 snapshot" if arm == "baseline" else "0.3.2 working tree"),
                source_path="installed scTenifoldNet 1.4" if arm == "official" else (str(Path(args.baseline).resolve()) if arm == "baseline" else str(source)),
                repository_path=str(repository),
                n_genes=params["actual_n_genes"], requested_n_genes=requested_genes, n_cells=800, seed=21,
                condition_n_cells=params["condition_n_cells"], arm=arm, repetition=args.repetition,
                wall_s=stats.get("wall_s") if stats else None, error=None,
                rss_gb=outcome["peak_rss_bytes"] / 1e9, status="OK" if complete else "FAIL",
                data_path=params["data_path"], slice_path=params["source_slice_npz"],
                slice_rds_path=params["source_slice_rds"], shared_input_path=str(prepared),
                bytes=params["bytes"], orientation="genes_by_cells", **{"hw.memsize": memory},
                memory_limit_bytes=memory_limit, threads=args.threads,
                rss_scope="fresh child process and descendants including loading, observation and artifact output; maximum of macOS time -l and sampled process-tree RSS",
                settings=stats.get("settings", params["settings"]) if stats else params["settings"],
                output_directory=str(directory), subprocess_command=command, **outcome)
            if outcome["stop_reason"] == "memory_budget_stop":
                record["failure_reason"] = "Observed RSS exceeded physical memory minus 2 GiB; proactively stopped, not an observed OOM"
            elif outcome["stop_reason"] == "official_same_hotspot_over_two_hours":
                record.update(status="severe_timeout", wall_s="inf")
            elif not complete:
                text = outcome["failure_stderr"]
                if re.search(r"MemoryError|cannot allocate vector|vector memory limit|std::bad_alloc", text, re.I):
                    record["status"] = "OOM"
                elif outcome["returncode"] in (-9, 137):
                    record["status"] = "jetsam_or_killed"
            record["execution_status"] = record["status"]
            validation_failures = [] if complete else ["pipeline_execution_incomplete"]
            comparisons = {}
            if manifest:
                record["cp_details"] = manifest.get("cp_details", {})
                for reference_arm, field in (("official", "error"), ("baseline", "error_vs_baseline"), ("fast_all", "error_vs_fast_all")):
                    reference = root / "results" / f"g{requested_genes}_{reference_arm}_rep{args.repetition}" / "manifest.json"
                    if reference.exists():
                        try:
                            comparison = compare_manifests(directory / "manifest.json", reference,
                                actual_official=arm == "official", reference_official=reference_arm == "official")
                        except Exception as error:
                            comparison = dict(arrays={}, validation_status="FAIL",
                                validation_failures=[f"comparison_error:{type(error).__name__}:{error}"])
                        comparisons[field] = comparison
                        record[field] = comparison["arrays"]
                        record[field + "_coverage"] = {key: value for key, value in comparison.items() if key != "arrays"}
                        if reference_arm == "official":
                            validation_failures.extend(f"{field}:{reason}" for reason in comparison["validation_failures"])
                reference_stats = read_json_if_present(root / "results" / f"g{requested_genes}_fast_all_rep{args.repetition}" / "stats.json")
                if complete and reference_stats:
                    record["relative_wall_vs_fast_all"] = record["wall_s"] / reference_stats["wall_s"]
            if "error" not in comparisons:
                validation_failures.append("missing_official_reference")
            primary = comparisons.get("error", {})
            if not primary.get("reference_complete", False):
                validation_failures.append("missing_complete_official_reference")
            record["validation_failures"] = validation_failures
            record["validation_status"] = (
                "FAIL" if validation_failures else ("REFERENCE_READY" if arm == "official" else "PASS")
            )
            if validation_failures and record["status"] == "OK":
                record["status"] = "FAIL"
            if complete:
                record.pop("failure_stderr", None)
            with (root / "runs.jsonl").open("a") as stream:
                stream.write(json.dumps(record, ensure_ascii=False, allow_nan=False) + "\n")
            existing.append(record)
            write_summary(root)
            print(f"DONE genes={requested_genes} arm={arm} status={record['status']} core_s={record['wall_s']} rss_gb={record['rss_gb']:.3f}", flush=True)
    selected_records = [row for row in existing if row["requested_n_genes"] in args.genes
                        and row["arm"] in args.arms and row["repetition"] == args.repetition]
    if not args.prepare_only and any(row["status"] != "OK" for row in selected_records):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
