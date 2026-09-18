"""Sequential real-data shared-plan stump references, baseline, and ablations.

No full arboreto/GENIE3 equivalence is claimed. All arms read the same saved
plan and complete expression slice. Run only when no other algorithm is timed.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import psutil

ARMS = ("official", "scalar_sum_sumsq_reference", "baseline", "fast_all",
    "fast_off_stump_gemm_pool", "fast_off_shared_mask", "fast_off_precision_fallback")
ACCEPTANCE_ARMS = ("official", "fast_all", "fast_off_stump_gemm_pool", "fast_off_shared_mask")
REFERENCE_POLICY = "original_np_var_primary_attempt2"
TOLERANCE = 2e-13


def comparison(a, b):
    if a.shape != b.shape:
        raise ValueError(f"Result shape mismatch: {a.shape} versus {b.shape}")
    difference = np.abs(a - b)
    maximum = np.unravel_index(np.argmax(difference), difference.shape)
    return dict(max_abs=float(difference[maximum]),
        rmse=float(np.sqrt(np.mean(difference * difference))),
        exact_different_entries=int(np.count_nonzero(difference)),
        entries_above_tolerance=int(np.count_nonzero(difference > TOLERANCE)),
        rows_above_tolerance=int(np.count_nonzero(np.any(difference > TOLERANCE, axis=1))),
        output_argmax_different_rows=int(np.count_nonzero(np.argmax(a, axis=1) != np.argmax(b, axis=1))),
        tolerance=TOLERANCE, max_error_target_index=int(maximum[0]),
        max_error_predictor_index=int(maximum[1]))


def result_prefix(output, n_genes, arm, repetition):
    directory = output / ("ablation" if arm.startswith("fast_off_") else "results")
    return directory / f"g{n_genes}_{arm}_rep{repetition}"


def reuse_input(input_dir, n_genes):
    """Read a previously saved input; never generate or alter a StumpPlan."""
    path = input_dir / f"gse131907_seed21_g{n_genes}_c800_stumps.npz"
    meta_path = path.with_suffix(".json")
    if not path.exists() or not meta_path.exists():
        raise FileNotFoundError(f"Missing fixed input {path}; this rerun must not recreate its plan")
    meta = json.loads(meta_path.read_text())
    if (meta["seed"], meta["plan_seed"], meta["n_genes"], meta["n_cells"],
            meta["n_predictors"], meta["n_estimators"], meta["mtry"]) != (21, 666, n_genes, 800, 256, 100, 16):
        raise ValueError(f"Existing input settings differ from the first-run protocol: {meta_path}")
    with np.load(path, allow_pickle=False) as saved:
        for name, shape in (("x", (800, 256)), ("y", (800, n_genes)),
                ("features", (100, 16)), ("thresholds", (100, 16)),
                ("forbid", (n_genes,)), ("cell_indices", (800,))):
            if saved[name].shape != shape:
                raise ValueError(f"Wrong saved {name} shape in {path}")
    return path.resolve()


def protect_prior_attempt(output):
    """Do not reinterpret or overwrite first-run evidence with new labels."""
    raw = [*(output / "results").glob("*.run.json"), *(output / "ablation").glob("*.run.json")]
    for path in raw:
        if json.loads(path.read_text()).get("reference_policy") != REFERENCE_POLICY:
            raise RuntimeError(f"Preserve prior-attempt evidence in {output}; choose a new --output-dir")


def freeze_references(source, output):
    destination = output / "references" / "scalar_references.py"
    if destination.exists():
        if destination.read_text() != source.read_text():
            raise RuntimeError("The saved scalar reference differs; keep the completed attempt and use a new output directory")
    else:
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, destination)
    return destination.resolve()


def measured_arm(args, n_genes, repetition, arm, input_path, memory, commit, dirty):
    prefix = result_prefix(args.output_dir, n_genes, arm, repetition)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    for suffix in (".stats.json", ".npz", ".run.json"):
        if Path(str(prefix) + suffix).exists():
            raise FileExistsError(f"Preserve existing results: {prefix}{suffix}; use a new output directory/repetition")
    source = args.baseline if arm == "baseline" else args.source
    command = [args.python, str(Path(__file__).with_name("run_arm.py")),
        "--source", str(source), "--reference-file", str(args.reference_file),
        "--input", str(input_path), "--output", str(prefix), "--arm", arm]
    environment = os.environ.copy()
    environment.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", NUMEXPR_NUM_THREADS="1",
        ARBORETOFAST_JOBS=str(os.cpu_count() or 1), LC_ALL="C",
        PYTHONDONTWRITEBYTECODE="1")
    if arm == "fast_off_stump_gemm_pool":
        environment["ARBORETOFAST_JOBS"] = "1"
    limit = memory - 2 * 1024**3
    monitored_peak = 0
    killed_for_budget = False
    stdout_path = Path(str(prefix) + ".stdout.log")
    stderr_path = Path(str(prefix) + ".stderr.log")
    started = time.monotonic()
    print(f"START genes={n_genes} repetition={repetition} arm={arm}", flush=True)
    with stdout_path.open("w") as stdout, stderr_path.open("w") as stderr:
        process = subprocess.Popen(["/usr/bin/time", "-l", *command],
            stdout=stdout, stderr=stderr, env=environment)
        while process.poll() is None:
            try:
                parent = psutil.Process(process.pid)
                processes = [parent, *parent.children(recursive=True)]
                current_rss = 0
                for child in processes:
                    try:
                        current_rss += child.memory_info().rss
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        pass
                monitored_peak = max(monitored_peak, current_rss)
                if current_rss > limit:
                    killed_for_budget = True
                    for child in reversed(processes):
                        try:
                            child.kill()
                        except (psutil.NoSuchProcess, psutil.AccessDenied):
                            pass
                    break
            except (psutil.NoSuchProcess, psutil.AccessDenied):
                pass
            time.sleep(0.03)
        returncode = process.wait()
    stderr = stderr_path.read_text()
    match = re.search(r"(\d+)\s+maximum resident set size", stderr)
    peak = int(match.group(1)) if match else monitored_peak
    stats_path = Path(str(prefix) + ".stats.json")
    stats = json.loads(stats_path.read_text()) if stats_path.exists() else {}
    meta = json.loads(input_path.with_suffix(".json").read_text())
    succeeded = returncode == 0 and bool(stats) and Path(str(prefix) + ".npz").exists()
    arm_commit = args.base_commit if arm == "baseline" else commit
    if arm == "baseline" or arm in ARMS[:2]:
        arm_dirty = False
    else:
        arm_dirty = dirty
    record = dict(algo="Arboreto", commit=arm_commit,
        base_commit=args.base_commit, working_tree_dirty=arm_dirty,
        n_genes=n_genes, n_cells=800, seed=21, arm=arm, repetition=repetition,
        wall_s=stats.get("wall_s"), error=None, rss_gb=peak / 1e9,
        peak_rss_bytes=peak, monitored_tree_rss_bytes=monitored_peak,
        status="OK" if succeeded else "FAIL", returncode=returncode,
        data_path=meta["data_path"], slice_path=meta["slice_path"],
        slice_rds_path=meta["slice_rds_path"], derived_input_path=str(input_path),
        bytes=meta["bytes"], orientation="genes_by_cells", **{"hw.memsize": memory},
        n_predictors=256, n_targets=n_genes, n_estimators=100, mtry=16,
        plan_seed=666, algorithm_seed=666,
        predictor_scope=meta["predictor_scope"],
        estimator_scope=meta["estimator_scope"],
        official_reference_kind="original independent scalar shared-plan stump using np.var; sole accuracy reference; not upstream GENIE3/GRNBoost2",
        reference_policy=REFERENCE_POLICY, reference_snapshot=str(args.reference_file),
        reference_origin="unchanged scalar function bodies copied from the first-run source snapshot",
        process_wall_s=time.monotonic() - started, memory_limit_bytes=limit,
        rss_scope="entire fresh child process including runtime/file loading; macOS time -l peak RSS; monitored process-tree fallback",
        timing_scope=stats.get("timing_scope"),
        source_path=str(args.reference_file if arm in ARMS[:2] else source),
        source_version=stats.get("source_version"),
        source_kind="frozen pre-edit Fast source" if arm == "baseline" else
            ("frozen benchmark reference function snapshot" if arm in ARMS[:2] else "current Fast working tree"),
        baseline_source_path=str(args.baseline), settings=stats.get("settings", {}),
        thread_environment={key: environment[key] for key in
            ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "ARBORETOFAST_JOBS")},
        output_prefix=str(prefix), subprocess_command=command)
    if not succeeded:
        record["failure_stderr"] = stderr[-6000:]
        if killed_for_budget:
            record["failure_reason"] = "Observed process-tree RSS exceeded physical memory minus 2 GiB; proactively stopped, not an observed OOM"
        elif returncode in (-9, 137):
            record["status"] = "jetsam_or_killed"
        elif "MemoryError" in stderr or "cannot allocate" in stderr:
            record["status"] = "OOM"
    record["execution_status"] = record["status"]
    record["accuracy_status"] = "UNVERIFIED"
    Path(str(prefix) + ".run.json").write_text(json.dumps(record, indent=2) + "\n")
    print(f"DONE {arm} status={record['status']} kernel_s={record['wall_s']} rss_gb={record['rss_gb']:.3f}", flush=True)
    return record


def accuracy_decision(record):
    """Original np.var is the sole reference; sum/sumsq stays diagnostic."""
    decisions = {}
    for label, field in (("original_np_var", "error"), ("sum_sumsq_diagnostic", "error_vs_sum_sumsq")):
        error = record.get(field)
        decisions[label] = ("UNVERIFIED" if error is None else
            "PASS" if error["max_abs"] <= TOLERANCE else "FAIL")
    record["accuracy_by_reference"] = decisions
    record["accuracy_status"] = decisions["original_np_var"]
    record["sum_sumsq_diagnostic_status"] = decisions["sum_sumsq_diagnostic"]
    record["accuracy_criterion"] = "max_abs <= 2e-13 against the original scalar np.var reference only; sum/sumsq is diagnostic and does not determine optimized acceptance"
    record["required_for_optimized_acceptance"] = record["arm"] in ACCEPTANCE_ARMS
    execution = record["execution_status"]
    record["status"] = execution
    if execution == "OK" and record["arm"] not in ARMS[:2] and record["accuracy_status"] != "PASS":
        record["status"] = "FAIL"
        record["failure_reason"] = "Execution completed, but the original np.var scalar reference failed or could not be verified"


def append_completed_records(output, *, finalize=False):
    """Enrich completed records with every available full-array reference."""
    runs_path = output / "runs.jsonl"
    existing = [json.loads(line) for line in runs_path.read_text().splitlines()] if runs_path.exists() else []
    present = {item["output_prefix"] for item in existing}
    files = sorted([*(output / "results").glob("*.run.json"), *(output / "ablation").glob("*.run.json")])
    rows = []
    for path in files:
        record = json.loads(path.read_text())
        if record["output_prefix"] in present:
            continue
        execution = record.get("execution_status", record["status"])
        record["execution_status"] = execution
        if execution == "OK":
            required = [Path(str(result_prefix(output, record["n_genes"], arm,
                record["repetition"])) + ".npz") for arm in ARMS[:3]]
            if not finalize and not all(path.exists() for path in required):
                # Leave successful raw records intact until all references
                # exist, so the append-only row never hides a missing error.
                continue
            with np.load(record["output_prefix"] + ".npz", allow_pickle=False) as result:
                observed = result["importance"]
                for reference_arm, field in (("official", "error"),
                        ("scalar_sum_sumsq_reference", "error_vs_sum_sumsq"),
                        ("baseline", "error_vs_baseline")):
                    prefix = result_prefix(output, record["n_genes"], reference_arm, record["repetition"])
                    if not Path(str(prefix) + ".npz").exists():
                        continue
                    with np.load(str(prefix) + ".npz", allow_pickle=False) as reference:
                        for name in ("target_names", "predictor_names"):
                            np.testing.assert_array_equal(result[name], reference[name])
                        record[field] = comparison(observed, reference["importance"])
                record["error_vs_original_np_var"] = record.get("error")
                if (record.get("error") or {}).get("max_abs", 0) > TOLERANCE:
                    record["rounding_note"] = "Feature selection can amplify last-bit impurity differences; inspect raw outputs and retain both reference errors, including the frozen baseline."
            fast_stats = result_prefix(output, record["n_genes"], "fast_all", record["repetition"])
            fast_stats = Path(str(fast_stats) + ".stats.json")
            if fast_stats.exists():
                fast_seconds = json.loads(fast_stats.read_text())["wall_s"]
                record["wall_ratio_to_fast_all"] = record["wall_s"] / fast_seconds
        accuracy_decision(record)
        path.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
        rows.append(record)
    if rows:
        with runs_path.open("a") as stream:
            for record in rows:
                stream.write(json.dumps(record, allow_nan=False) + "\n")
    all_rows = existing + rows
    if all_rows:
        write_summary(output, all_rows)
    return all_rows


def attempt_verdict(output, records):
    request_path = output / "attempt.json"
    if not request_path.exists():
        return dict(optimized_acceptance="INCOMPLETE", all_requested_arms_executed=False,
            missing_requested_arms=["missing attempt request metadata"], expected_count=None,
            collected_count=len(records))
    expected = json.loads(request_path.read_text())["expected_arms"]
    indexed = {(r["n_genes"], r["arm"], r["repetition"]): r for r in records}
    missing = [item for item in expected if tuple(item) not in indexed]
    cases = {(item[0], item[2]) for item in expected}
    required = [(g, arm, rep) for g, rep in cases for arm in ACCEPTANCE_ARMS]
    missing_required = [item for item in required if item not in indexed]
    failed_required = [item for item in required if item in indexed and
        (indexed[item].get("execution_status") != "OK" or indexed[item].get("accuracy_status") != "PASS")]
    return dict(optimized_acceptance="FAIL" if failed_required else
        "INCOMPLETE" if missing_required else "PASS",
        all_requested_arms_executed=not missing, missing_requested_arms=missing,
        missing_acceptance_arms=missing_required, failed_acceptance_arms=failed_required,
        expected_count=len(expected), collected_count=sum(tuple(item) in indexed for item in expected))


def write_summary(output, records):
    verdict = attempt_verdict(output, records)
    lines = ["# GSE131907 shared-plan stump validation", "",
        f"Optimized implementation acceptance: **{verdict['optimized_acceptance']}**.", "",
        f"Requested arms executed: {verdict['collected_count']} / {verdict['expected_count']}; "
        f"complete collection: {verdict['all_requested_arms_executed']}.", "",
        "These results cover depth-1 stumps with the same saved StumpPlan only. "
        "The `official` arm is the original independent scalar np.var reference; "
        "it is not official GENIE3, GRNBoost2, or a full ExtraTrees forest.", "",
        "Reuse the existing seed-21 GSE131907 slices: all 800 cells, all 2000/10000 targets, "
        "and the first 256 expression-ranked genes as candidate variables (no TF biological prior). "
        "The plan uses 100 trees, sqrt=16 candidates, and algorithm seed 666. "
        "Input loading and plan creation are excluded from kernel wall time.", "",
        f"Mac; hw.memsize={records[0]['hw.memsize']} bytes. RSS covers the complete fresh process. "
        "Each arm runs sequentially; the memory budget is physical memory minus 2 GiB.", "",
        "The original np.var scalar is the sole accuracy reference at max-abs <= 2e-13. "
        "The sum/sumsq scalar is retained only for diagnosis; disagreement with it does not fail "
        "the optimized implementation. Baseline and precision-fallback-off errors remain explicit "
        "FAIL rows when they exceed the original criterion, separately from optimized acceptance.", "",
        "## Optimized implementation acceptance arms", ""]
    def error_text(record, key):
        value = record.get(key)
        return "unavailable" if not value else f"{value['max_abs']:.6g} / {value['rmse']:.6g}"
    for acceptance_group in (True, False):
        if not acceptance_group:
            lines += ["", "## Historical baseline and diagnostic arms", "",
                "These rows are retained as evidence. Their numerical failures do not imply that "
                "the optimized implementation failed its original-reference checks.", ""]
        lines += [
            "| algo | commit | dirty | n_genes | n_cells | seed | arm | wall_s | error: original np.var max-abs / RMSE | sum/sumsq diagnostic max-abs / RMSE | baseline max-abs / RMSE | rss_gb | status | execution | original-reference accuracy |",
            "|---|---|---|---:|---:|---:|---|---:|---|---|---|---:|---|---|---|"]
        for record in sorted(records, key=lambda r: (r["n_genes"], r["repetition"], ARMS.index(r["arm"]))):
            if (record["arm"] in ACCEPTANCE_ARMS) != acceptance_group:
                continue
            seconds = "unavailable" if record["wall_s"] is None else f"{record['wall_s']:.6f}"
            lines.append(f"| Arboreto | {record['commit']} | {record['working_tree_dirty']} | {record['n_genes']} | 800 | 21 | {record['arm']} "
                f"| {seconds} | {error_text(record, 'error')} | {error_text(record, 'error_vs_sum_sumsq')} "
                f"| {error_text(record, 'error_vs_baseline')} | {record['rss_gb']:.4f} "
                f"| {record['status']} | {record.get('execution_status', 'UNVERIFIED')} "
                f"| {record.get('accuracy_status', 'UNVERIFIED')} |")
    lines += ["", "Full output arrays, per-arm logs/settings, and mismatch counts are retained next to runs.jsonl. "
        "A single-run timing is an observation at these fixed dimensions, not a general speed claim.", ""]
    (output / "SUMMARY.md").write_text("\n".join(lines))
    (output / "verdict.json").write_text(json.dumps(verdict, indent=2) + "\n")


def main():
    package = Path(__file__).resolve().parents[2]
    workspace = package.parent.parent
    parser = argparse.ArgumentParser()
    parser.add_argument("--python", default=sys.executable)
    parser.add_argument("--source", type=Path, default=package)
    parser.add_argument("--baseline", type=Path,
        default=workspace / "work/multi-algorithm-optimization/baseline/Arboreto-Fast")
    parser.add_argument("--base-commit", default="04cd95c3f44c845cfd9872c2a48ffe3fa74aae49",
        help="Commit of the frozen pre-edit baseline snapshot")
    parser.add_argument("--input-dir", type=Path,
        default=workspace / "outputs/multi-algorithm-validation/Arboreto/derived_inputs",
        help="Previously saved inputs/plans; missing inputs are never regenerated")
    parser.add_argument("--output-dir", type=Path,
        default=workspace / "outputs/multi-algorithm-validation/Arboreto/attempt2")
    parser.add_argument("--reference-file", type=Path,
        default=Path(__file__).with_name("scalar_references.py"))
    parser.add_argument("--genes", type=int, nargs="+", choices=(2000, 10000), default=[2000, 10000])
    parser.add_argument("--repeats", type=int, default=1)
    parser.add_argument("--arms", nargs="+", choices=ARMS, default=list(ARMS))
    parser.add_argument("--check-inputs", "--prepare-only", dest="check_inputs", action="store_true",
        help="Only verify existing fixed inputs; this never creates a plan")
    parser.add_argument("--summarize-only", action="store_true")
    args = parser.parse_args()
    protect_prior_attempt(args.output_dir)
    if args.summarize_only:
        records = append_completed_records(args.output_dir, finalize=True)
        verdict = attempt_verdict(args.output_dir, records)
        if verdict["optimized_acceptance"] != "PASS" or not verdict["all_requested_arms_executed"]:
            raise SystemExit("Optimized validation failed or collection is incomplete; inspect SUMMARY.md")
        return
    inputs = {}
    for n_genes in args.genes:
        inputs[n_genes] = reuse_input(args.input_dir, n_genes)
    if args.check_inputs:
        print("\n".join(str(path) for path in inputs.values()))
        return
    if sys.platform != "darwin":
        raise RuntimeError("This validation protocol requires Mac /usr/bin/time -l RSS units")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.reference_file = freeze_references(args.reference_file, args.output_dir)
    expected = {(g, arm, rep) for g in args.genes for arm in args.arms
        for rep in range(1, args.repeats + 1)}
    request_path = args.output_dir / "attempt.json"
    if request_path.exists():
        expected.update(tuple(item) for item in json.loads(request_path.read_text())["expected_arms"])
    request_path.write_text(json.dumps(dict(reference_policy=REFERENCE_POLICY,
        expected_arms=sorted(expected), input_dir=str(args.input_dir.resolve()),
        reference_snapshot=str(args.reference_file), base_commit=args.base_commit), indent=2) + "\n")
    memory = int(subprocess.check_output(["sysctl", "-n", "hw.memsize"], text=True).strip())
    commit = subprocess.check_output(["git", "-C", str(args.source), "rev-parse", "HEAD"], text=True).strip()
    dirty = bool(subprocess.check_output(["git", "-C", str(args.source), "status", "--porcelain", "--", "."], text=True).strip())
    for n_genes, input_path in inputs.items():
        for repetition in range(1, args.repeats + 1):
            for arm in args.arms:
                # Preserve every requested arm, including after execution or
                # accuracy failures. Return a failure only after collection.
                measured_arm(args, n_genes, repetition, arm, input_path, memory, commit, dirty)
            append_completed_records(args.output_dir, finalize=True)
    records = append_completed_records(args.output_dir, finalize=True)
    verdict = attempt_verdict(args.output_dir, records)
    if verdict["optimized_acceptance"] != "PASS" or not verdict["all_requested_arms_executed"]:
        raise SystemExit("Optimized validation failed or collection is incomplete; inspect runs.jsonl and SUMMARY.md")


if __name__ == "__main__":
    main()
