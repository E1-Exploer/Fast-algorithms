"""Frozen old Fast versus shared cisTarget recovery on real motif rankings.

Input is rankings.npy (motifs x genes, original 0-based database ranks) and
a JSON metadata file with total_genes, gene_names, motif_names and gene_sets.
Each gene_sets entry contains name, indices, and optional weights. All motif
rows must be present. Expression-derived rankings are not valid inputs for
this biological comparison.
"""
import argparse
import json
import os
from pathlib import Path
import platform
import resource
import statistics
import subprocess
import sys
from time import perf_counter

REPO = Path(__file__).resolve().parents[3]
WORKSPACE = REPO.parent
THREADS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")
for variable in THREADS:
    os.environ[variable] = "1"


def worker(args):
    source = args.baseline if args.arm == "old" else REPO
    sys.path.insert(0, str(source / "CisTarget-Fast/src"))
    import numpy as np
    from threadpoolctl import threadpool_info, threadpool_limits
    import cistargetfast
    import cistargetfast.recovery as recovery

    # Materialize the same input in both arms before timing, avoiding deferred
    # file reads in only one arm. The API separately supports streaming memmaps.
    rankings = np.load(args.rankings, allow_pickle=False)
    metadata = json.loads(args.metadata.read_text())
    genes = np.asarray(metadata["gene_names"], dtype=str)
    motifs = np.asarray(metadata["motif_names"], dtype=str)
    sets = [np.asarray(item["indices"], dtype=np.intp) for item in metadata["gene_sets"]]
    weights = [np.asarray(item.get("weights", [1.] * len(indices)), dtype=np.float64)
               for item, indices in zip(metadata["gene_sets"], sets)]
    names = np.asarray([item["name"] for item in metadata["gene_sets"]], dtype=str)
    if rankings.shape != (len(motifs), len(genes)):
        raise ValueError("rankings shape and metadata identities disagree")
    union = np.unique(np.concatenate(sets))
    union_only = bool(np.array_equal(union, np.arange(len(genes))))
    settings = dict(total_genes=int(metadata["total_genes"]),
                    auc_threshold=args.auc_threshold, rank_threshold=args.rank_threshold)
    work = {"clipping_calls": 0, "clipped_rank_values": 0}
    original_clip = np.clip

    def measured_clip(values, *pos, **kwargs):
        if sys._getframe(1).f_code.co_filename == recovery.__file__:
            work["clipping_calls"] += 1
            work["clipped_rank_values"] += int(values.size)
        return original_clip(values, *pos, **kwargs)

    np.clip = measured_clip
    with threadpool_limits(limits=1):
        pools = threadpool_info()
        start = perf_counter()
        if args.arm == "old":
            auc = np.empty((len(motifs), len(sets)), dtype=np.float64)
            nes = np.empty_like(auc)
            for column, (indices, values) in enumerate(zip(sets, weights)):
                result = recovery.cistarget_auc_nes(rankings[:, indices], values, **settings)
                auc[:, column], nes[:, column] = result.auc, result.nes
            del result
        else:
            plan = cistargetfast.CisTargetPlan(sets, weights, **settings)
            result = plan.score(rankings, block_size=args.block_size, preselected=union_only)
            auc, nes = result.auc, result.nes
        seconds = perf_counter() - start
    raw_rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    rss_bytes = int(raw_rss if sys.platform == "darwin" else raw_rss * 1024)
    np.clip = original_clip
    args.array_output.parent.mkdir(parents=True, exist_ok=True)
    np.savez(args.array_output, auc=auc, nes=nes, gene_names=genes,
             motif_names=motifs, signature_names=names)
    print(json.dumps({
        "arm": args.arm, "source_root": str(source.resolve()), "kernel_seconds": seconds,
        "whole_process_peak_rss_bytes": rss_bytes, "work": work,
        "arrays": str(args.array_output.resolve()),
        "input": {"rankings": str(args.rankings.resolve()), "metadata": str(args.metadata.resolve()),
                  "motifs": len(motifs), "loaded_genes": len(genes), "rank_dtype": str(rankings.dtype),
                  "total_genes": settings["total_genes"], "signatures": len(sets),
                  "member_entries": sum(map(len, sets)),
                  "unique_members": len(union), "input_is_exact_member_union": union_only,
                  "source_metadata": {key: value for key, value in metadata.items()
                                      if key not in ("gene_names", "motif_names", "gene_sets")}},
        "settings": {**settings, "block_size": args.block_size},
        "environment": {"python": platform.python_version(), "executable": sys.executable,
                        "platform": platform.platform(), "numpy": np.__version__,
                        "cistargetfast": cistargetfast.__version__,
                        "threads": {key: os.environ[key] for key in THREADS}, "threadpools": pools},
    }))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    resources = WORKSPACE / "outputs/shared-optimization-round3/cistarget-input"
    parser.add_argument("--rankings", type=Path, default=resources / "rankings.npy")
    parser.add_argument("--metadata", type=Path, default=resources / "inputs.json")
    parser.add_argument("--baseline", type=Path, default=WORKSPACE / "work/shared-optimization-round3/baseline")
    parser.add_argument("--block-size", type=int, default=256)
    parser.add_argument("--auc-threshold", type=float, default=.05)
    parser.add_argument("--rank-threshold", type=int)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "results/cistarget.json")
    parser.add_argument("--arrays-dir", type=Path, default=WORKSPACE / "outputs/shared-optimization-round3/cistarget/attempt2")
    parser.add_argument("--arm", choices=("old", "new"))
    parser.add_argument("--array-output", type=Path)
    args = parser.parse_args()
    if args.arm:
        worker(args)
        return
    rows = []
    for repeat in range(3):
        for arm in (("old", "new") if repeat % 2 == 0 else ("new", "old")):
            command = [sys.executable, str(Path(__file__).resolve()), "--arm", arm,
                       "--array-output", str(args.arrays_dir / f"{arm}-{repeat + 1}.npz"),
                       "--rankings", str(args.rankings), "--metadata", str(args.metadata),
                       "--baseline", str(args.baseline), "--block-size", str(args.block_size),
                       "--auc-threshold", str(args.auc_threshold)]
            if args.rank_threshold is not None:
                command += ["--rank-threshold", str(args.rank_threshold)]
            started = perf_counter()
            process = subprocess.run(command, text=True, capture_output=True)
            if process.returncode:
                raise RuntimeError(process.stderr or process.stdout)
            row = json.loads(process.stdout)
            row["process_wall_seconds"] = perf_counter() - started
            row["repeat"] = repeat + 1
            rows.append(row)
            print(f"{arm} {repeat + 1}: {row['kernel_seconds']:.6f}s "
                  f"{row['whole_process_peak_rss_bytes'] / 1024**2:.2f}MiB", flush=True)
    import numpy as np
    errors = {"auc": 0.0, "nes": 0.0}
    equivalent, identical = True, True
    with np.load(rows[0]["arrays"], allow_pickle=False) as reference:
        for row in rows:
            with np.load(row["arrays"], allow_pickle=False) as actual:
                for name in errors:
                    errors[name] = max(errors[name], float(np.max(np.abs(actual[name] - reference[name]))))
                    equivalent &= bool(np.allclose(actual[name], reference[name], atol=1e-12, rtol=1e-12))
                for name in ("gene_names", "motif_names", "signature_names"):
                    identical &= bool(np.array_equal(actual[name], reference[name]))
    summary = {}
    for arm in ("old", "new"):
        subset = [row for row in rows if row["arm"] == arm]
        summary[arm] = {
            "median_kernel_seconds": statistics.median(row["kernel_seconds"] for row in subset),
            "median_whole_process_peak_rss_bytes": statistics.median(
                row["whole_process_peak_rss_bytes"] for row in subset),
        }
    reproduce = [sys.executable, str(Path(__file__).resolve()), "--rankings", str(args.rankings.resolve()),
                 "--metadata", str(args.metadata.resolve()), "--baseline", str(args.baseline.resolve()),
                 "--block-size", str(args.block_size), "--auc-threshold", str(args.auc_threshold),
                 "--output", str(args.output.resolve()), "--arrays-dir", str(args.arrays_dir.resolve())]
    if args.rank_threshold is not None:
        reproduce += ["--rank-threshold", str(args.rank_threshold)]
    report = {
        "scope": "Frozen round-2 Fast independent signatures versus shared recovery; real motif ranks",
        "baseline": {"path": str(args.baseline.resolve()),
                     "provenance_file": str(args.baseline.parent / "baseline-provenance.txt"),
                     "description": "Complete frozen second-round working tree, including uncommitted round-2 changes"},
        "input": rows[0]["input"], "settings": rows[0]["settings"], "environment": rows[0]["environment"],
        "protocol": {
            "fresh_processes_per_arm": 3, "threads": 1, "ordering": "alternating", "warmup": "none",
            "timing": "Includes output allocation, signature gather, each arm's preparation and scoring; excludes imports, input I/O, common metadata parsing and output serialization",
            "rss": "Whole-process ru_maxrss after scoring and before serialization; macOS bytes, Linux converted from KiB; includes runtime, inputs and outputs",
            "instrumentation": "Both arms count actual np.clip calls and input element counts inside the timed recovery code",
        },
        "correctness": {"equivalent": equivalent, "identical_identities": identical,
                        "max_abs_errors": errors, "atol": 1e-12, "rtol": 1e-12},
        "summary": summary,
        "speedup": summary["old"]["median_kernel_seconds"] / summary["new"]["median_kernel_seconds"],
        "runs": [{key: value for key, value in row.items() if key not in ("input", "settings", "environment")}
                 for row in rows], "reproduce": reproduce,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"speedup": report["speedup"], "summary": summary,
                      "correctness": report["correctness"]}, indent=2))
    if not (equivalent and identical):
        raise SystemExit("AUC/NES or identity equivalence failed")


if __name__ == "__main__":
    main()
