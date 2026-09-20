"""Fresh-process GSE131907 aREA comparison, including network preparation.

No download and no resampling. Supply saved slices, a DoRothEA ABC TSV, and a
local unmodified viper source checkout. Source data stay outside the package.
"""
import argparse
import csv
import json
import os
from pathlib import Path
import platform
import re
import resource
import subprocess
import sys
import time

THREAD_ENV = ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
              "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")
for key in THREAD_ENV:
    os.environ[key] = "1"

import numpy as np
import scipy
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from viperfast import AreaPlan, Regulon


def read_network(path):
    grouped = {}
    with open(path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            grouped.setdefault(row["tf"], []).append(row)
    return {name: Regulon([r["target"] for r in rows],
                          [float(r["mor"]) for r in rows],
                          [float(r.get("likelihood", 1)) for r in rows])
            for name, rows in sorted(grouped.items())}


def worker(args):
    x = np.load(args.input / "expression.npy")
    genes = (args.input / "genes.txt").read_text().splitlines()
    regs = read_network(args.input / "network.tsv")
    start = time.perf_counter()
    plan = AreaPlan(genes, regs, minsize=20)
    compiled = time.perf_counter()
    result = plan.score(x, method=args.method, block_size=args.block_size)
    elapsed = time.perf_counter() - start
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform != "darwin":
        peak *= 1024
    args.output.mkdir(parents=True, exist_ok=True)
    np.savez(args.output / "result.npz", es=result.es, nes=result.nes, names=result.names)
    (args.output / "result.json").write_text(json.dumps({
        "seconds": elapsed, "prepare_seconds": compiled - start,
        "method": result.method, "block_size": args.block_size,
        "peak_rss_bytes": peak, "network_bytes": plan.network_bytes,
        "shape": list(result.nes.shape), "target_union": len(plan.targets),
        "network_edges": sum(len(r.targets) for r in regs.values()),
    }, indent=2))


def prepare(slice_path, network, output):
    output.mkdir(parents=True, exist_ok=True)
    with np.load(slice_path, allow_pickle=False) as saved:
        x, genes = saved["expression"], saved["gene_names"]
        np.save(output / "expression.npy", x)
        x.T.copy().tofile(output / "expression.f64")
        (output / "genes.txt").write_text("\n".join(genes) + "\n")
        np.savez(output / "identity.npz", cell_barcodes=saved["cell_barcodes"],
                 cell_indices=saved["cell_indices"], gene_indices=saved["gene_indices"])
    # A/B/C selection happens in the resource export. Equal likelihood is an
    # explicit scoring choice, not an invented conversion of confidence labels.
    with open(network) as src, open(output / "network.tsv", "w") as dst:
        rows = list(csv.DictReader(src, delimiter="\t"))
        writer = csv.DictWriter(dst, ["tf", "target", "mor", "likelihood"], delimiter="\t")
        writer.writeheader()
        for r in rows:
            writer.writerow({"tf": r["tf"], "target": r["target"],
                             "mor": r["mor"], "likelihood": 1.0})
    meta = {"shape": list(x.shape), "source": str(slice_path.resolve()),
            "network": str(network.resolve()), "network_likelihood": "uniform 1.0",
            "normalization": "saved expression unchanged", "minsize": 20}
    (output / "meta.json").write_text(json.dumps(meta, indent=2))
    return meta


def suite(args):
    args.output.mkdir(parents=True, exist_ok=True)
    meta = prepare(args.slice, args.network, args.output / "input")
    input_dir = args.output / "input"
    records, arrays = [], {}
    for arm in ("r_matrix", "r_loop", "fast_matrix", "fast_loop"):
        for repeat in range(args.repeats):
            dest = args.output / f"{arm}_{repeat}"
            dest.mkdir(parents=True, exist_ok=True)
            method = arm.split("_")[1]
            if arm.startswith("r_"):
                cmd = [str(args.rscript), "--vanilla", str(Path(__file__).with_name("official.R")),
                       str(input_dir), str(dest), str(args.upstream), method]
            else:
                cmd = [sys.executable, str(Path(__file__).resolve()), "worker", "--input",
                       str(input_dir), "--output", str(dest), "--method", method,
                       "--block-size", str(args.block_size)]
            # macOS RSS is whole process, including interpreter and input load.
            time_cmd = ["/usr/bin/time", "-l", *cmd] if sys.platform == "darwin" else cmd
            proc = subprocess.run(time_cmd, text=True, capture_output=True)
            (dest / "process.log").write_text(proc.stdout + proc.stderr)
            if proc.returncode:
                raise RuntimeError(f"{arm} failed: {proc.stderr[-3000:]}")
            rec = json.loads((dest / "result.json").read_text())
            match = re.search(r"(\d+)\s+maximum resident set size", proc.stderr)
            if match:
                rec["peak_rss_bytes"] = int(match[1])
            rec.update(arm=arm, repeat=repeat)
            records.append(rec)
            if arm.startswith("r_"):
                shape = rec["shape"]
                arrays[arm] = {key: np.fromfile(dest / f"{key}.f64").reshape(shape, order="F")
                               for key in ("nes", "es")}
                arrays[arm]["names"] = np.array((dest / "names.txt").read_text().splitlines())
            else:
                with np.load(dest / "result.npz") as data:
                    current = {k: data[k] for k in data.files}
                official = arrays["r_" + method]
                np.testing.assert_array_equal(current["names"], official["names"])
                for key in ("nes", "es"):
                    diff = current[key] - official[key]
                    rec[key + "_max_abs"] = float(np.abs(diff).max())
                    rec[key + "_rmse"] = float(np.sqrt(np.mean(diff ** 2)))
                    np.testing.assert_allclose(current[key], official[key], atol=1e-12, rtol=1e-12)
            print(json.dumps(rec), flush=True)
    summary = {"input": meta, "records": records,
               "environment": {"python": sys.version, "numpy": np.__version__,
                               "scipy": scipy.__version__, "os": platform.system(),
                               "threads": {k: os.environ[k] for k in THREAD_ENV}},
               "timing": "network compile/filter + aREA; excludes imports, I/O; each trial fresh process",
               "rss": "whole-process peak; cross-language runtime overhead included"}
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="command", required=True)
    run = sub.add_parser("suite")
    for name in ("slice", "network", "rscript", "upstream", "output"):
        run.add_argument("--" + name, type=Path, required=True)
    run.add_argument("--repeats", type=int, default=3)
    run.add_argument("--block-size", type=int, default=64)
    work = sub.add_parser("worker")
    work.add_argument("--input", type=Path, required=True)
    work.add_argument("--output", type=Path, required=True)
    work.add_argument("--method", choices=("matrix", "loop"), default="matrix")
    work.add_argument("--block-size", type=int, default=64)
    args = parser.parse_args()
    (suite if args.command == "suite" else worker)(args)
