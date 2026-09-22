"""Old Fast/new Fast on author priors and the existing seed-21 800 cells."""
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
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "NICHENETFAST_JOBS"):
    os.environ[variable] = "1"


def worker(args):
    source = args.baseline if args.arm == "old" else REPO
    sys.path.insert(0, str(source / "NicheNet-Fast/inst/python"))
    import numpy as np
    import scipy
    import nichenetfast.activity as activity
    from threadpoolctl import threadpool_limits, threadpool_info
    saved = np.load(args.input)
    x, y = saved["prior"], saved["y_cells"]
    assert y.shape[0] == 800
    work = {"sorted_vectors": 0, "largest_cumsum_input": 0, "max_cumsum_dimensions": 0}
    old_sort, old_cumsum = np.argsort, np.cumsum

    def argsort(a, *pos, **kw):
        axis = kw.get("axis", pos[0] if pos else -1)
        work["sorted_vectors"] += int(a.size // a.shape[axis])
        return old_sort(a, *pos, **kw)

    def cumsum(a, *pos, **kw):
        work["largest_cumsum_input"] = max(work["largest_cumsum_input"], int(a.size))
        work["max_cumsum_dimensions"] = max(work["max_cumsum_dimensions"], a.ndim)
        return old_cumsum(a, *pos, **kw)

    np.argsort, np.cumsum = argsort, cumsum
    with threadpool_limits(limits=1):
        pools = threadpool_info()
        start = perf_counter()
        if args.case == "cells":
            result = activity.score_cells(x, y)
        elif args.case == "groups":
            plan = activity.LigandActivityPlan(x) if args.arm == "new" else None
            parts = [plan.score_cells(block) if plan else activity.score_cells(x, block)
                     for block in np.split(y, 4)]
            result = {key: np.concatenate([part[key] for part in parts]) for key in parts[0]}
        else:
            # Responses are observed high-expression sets from 49 distinct cells.
            # The single-set API is called repeatedly, as with multiple contrasts.
            plan = activity.LigandActivityPlan(x) if args.arm == "new" else None
            parts = [plan.score_genes(row) if plan else activity.score_ligand_matrix(x, row)
                     for row in y[:49]]
            result = {key: np.stack([part[key] for part in parts]) for key in parts[0]}
        seconds = perf_counter() - start
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    rss_bytes = int(rss if sys.platform == "darwin" else rss * 1024)
    np.argsort, np.cumsum = old_sort, old_cumsum
    np.savez(args.arrays, **result, target_names=saved["target_names"],
             ligand_names=saved["ligand_names"], cell_barcodes=saved["cell_barcodes"])
    print(json.dumps(dict(arm=args.arm, case=args.case, kernel_seconds=seconds,
                         whole_process_peak_rss_bytes=rss_bytes, arrays=str(args.arrays), work=work,
                         environment=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                                          executable=sys.executable, platform=platform.platform(), threadpools=pools))))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--baseline", type=Path, required=True)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--output", type=Path)
    p.add_argument("--arrays-dir", type=Path)
    p.add_argument("--arm", choices=("old", "new"))
    p.add_argument("--case", choices=("cells", "groups", "responses"))
    p.add_argument("--arrays", type=Path)
    args = p.parse_args()
    if args.arm:
        worker(args)
        return
    args.arrays_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for case in ("cells", "groups", "responses"):
        for repeat in range(3):
            for arm in (("old", "new") if repeat % 2 == 0 else ("new", "old")):
                arrays = args.arrays_dir / f"{case}-{arm}-{repeat}.npz"
                proc = subprocess.run([sys.executable, __file__, "--baseline", str(args.baseline),
                    "--input", str(args.input), "--arm", arm, "--case", case, "--arrays", str(arrays)],
                    capture_output=True, text=True, check=True)
                row = json.loads(proc.stdout)
                row["repeat"] = repeat + 1
                rows.append(row)
                print(f"{case} {arm}: {row['kernel_seconds']:.5f}s, {row['whole_process_peak_rss_bytes']/1024**2:.2f}MiB", flush=True)
    import numpy as np
    summary = {}
    equivalent = True
    for case in ("cells", "groups", "responses"):
        selected = [r for r in rows if r["case"] == case]
        stats, errors = {}, {}
        with np.load(selected[0]["arrays"]) as reference:
            for row in selected:
                with np.load(row["arrays"]) as actual:
                    for key in reference.files:
                        if reference[key].dtype.kind in "US":
                            equivalent &= bool(np.array_equal(actual[key], reference[key]))
                        else:
                            difference = np.abs(actual[key] - reference[key])
                            errors[key] = max(errors.get(key, 0.), float(np.nanmax(difference)))
                            equivalent &= bool(np.allclose(actual[key], reference[key], atol=1e-12, rtol=1e-12, equal_nan=True))
        for arm in ("old", "new"):
            arm_rows = [r for r in selected if r["arm"] == arm]
            stats[arm] = dict(median_kernel_seconds=statistics.median(r["kernel_seconds"] for r in arm_rows),
                             median_whole_process_peak_rss_bytes=statistics.median(r["whole_process_peak_rss_bytes"] for r in arm_rows))
        stats.update(speedup=stats["old"]["median_kernel_seconds"]/stats["new"]["median_kernel_seconds"], max_abs_errors=errors)
        summary[case] = stats
    report = dict(baseline_revision="adb0d82", input=json.loads(args.input.with_name("priors.json").read_text()),
                  protocol=dict(repeats=3, threads=1, fresh_processes=True, warmup=False,
                                timing="preparation and scoring included; input loading/import/output excluded",
                                memory="whole process peak RSS before serialization; includes runtime and loaded input",
                                cases=dict(cells="one batch of 800 cells", groups="four sequential groups of 200, shared prior preparation only in new arm",
                                           responses="49 observed cell response sets, single-response API; new plan prepared once")),
                  equivalent=equivalent, atol=1e-12, rtol=1e-12, summary=summary, runs=rows,
                  reproduce=[sys.executable, *sys.argv])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(dict(equivalent=equivalent, summary=summary), indent=2))
    if not equivalent:
        raise SystemExit("NicheNet numerical comparison failed")


if __name__ == "__main__":
    main()
