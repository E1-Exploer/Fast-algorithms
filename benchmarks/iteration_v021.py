"""Frozen 0.2.0 versus host-core ligand-chunk NicheNet-Fast 0.2.1."""

from __future__ import annotations

import argparse
import importlib.util
import os
import statistics
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PKG = HERE.parent / "inst" / "python"
sys.path.insert(0, str(PKG))

from nichenetfast.activity import (  # noqa: E402
    host_thread_count,
    score_cells,
    score_ligand_matrix,
)

FROZEN_PATH = HERE / "frozen_v020_activity.py"
PRIOR_RDS = Path("/root/data/tmp/NMU_Doctor_F_stage2/nichenet/ligand_target_matrix.rds")
RSCRIPT = Path("/root/data/conda_envs/NMU_Doctor_F_r453/bin/Rscript")


def _load_frozen():
    spec = importlib.util.spec_from_file_location("frozen_v020_activity", FROZEN_PATH)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _median(fn, *, warmup: bool = True, runs: int = 3) -> tuple[float, list[float], object]:
    out = fn() if warmup else None
    timings: list[float] = []
    for _ in range(runs):
        start = time.perf_counter()
        out = fn()
        timings.append(time.perf_counter() - start)
    return statistics.median(timings), timings, out


def _try_load_prior_slice(n_genes: int, n_ligands: int, seed: int) -> np.ndarray | None:
    if not PRIOR_RDS.is_file() or not RSCRIPT.is_file():
        return None
    with tempfile.TemporaryDirectory(prefix="nichenet-v021-") as tmp:
        dest = Path(tmp) / "ltm.bin"
        script = f"""
m <- readRDS({str(PRIOR_RDS)!r})
if (is.null(dim(m)) || ncol(m) < {n_ligands} || nrow(m) < {n_genes}) {{
  quit(status = 2)
}}
set.seed({seed})
rows <- sample.int(nrow(m), {n_genes})
cols <- seq_len({n_ligands})
x <- m[rows, cols, drop = FALSE]
con <- file({str(dest)!r}, "wb")
writeBin(as.numeric(x), con, size = 8L, endian = "little")
close(con)
cat(nrow(x), ncol(x), "\\n")
"""
        import subprocess

        proc = subprocess.run(
            [str(RSCRIPT), "--vanilla", "-e", script],
            capture_output=True,
            text=True,
            timeout=180,
            check=False,
        )
        if proc.returncode != 0 or not dest.is_file():
            return None
        raw = np.fromfile(dest, dtype=np.float64)
        if raw.size != n_genes * n_ligands:
            return None
        return np.asfortranarray(raw.reshape((n_genes, n_ligands), order="F"))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--genes", type=int, default=8000)
    parser.add_argument("--ligands", type=int, default=1226)
    parser.add_argument("--positives", type=int, default=200)
    parser.add_argument("--cells", type=int, default=200)
    parser.add_argument("--cell-genes", type=int, default=4000)
    parser.add_argument("--cell-ligands", type=int, default=200)
    parser.add_argument("--runs", type=int, default=3)
    parser.add_argument("--seed", type=int, default=21)
    args = parser.parse_args()

    frozen = _load_frozen()
    rng = np.random.default_rng(args.seed)
    source = "synthetic"
    x = _try_load_prior_slice(args.genes, args.ligands, args.seed)
    if x is None:
        x = np.asfortranarray(rng.random((args.genes, args.ligands)))
    else:
        source = f"v2 prior slice {PRIOR_RDS}"
    y = np.zeros(args.genes, dtype=bool)
    y[: args.positives] = True

    print(f"host_threads={host_thread_count()} source={source}")
    print(f"geneset {args.genes} x {args.ligands} x {args.positives}pos")

    med_old, t_old, old_out = _median(
        lambda: frozen.score_ligand_matrix(x, y, backend="cpu"), runs=args.runs
    )
    med_new, t_new, new_out = _median(
        lambda: score_ligand_matrix(x, y, backend="cpu"), runs=args.runs
    )
    print(f"old_fast runs={t_old}; median={med_old:.9f}s")
    print(f"new_fast runs={t_new}; median={med_new:.9f}s")
    print(f"geneset_speedup={med_old / med_new:.4f}x")
    for key in ("auroc", "aupr", "pearson"):
        err = float(np.nanmax(np.abs(old_out[key] - new_out[key])))
        print(f"geneset_{key}_max_abs={err:.17g}")

    xs = np.asfortranarray(rng.random((args.cell_genes, args.cell_ligands)))
    yc = (rng.random((args.cells, args.cell_genes)) < 0.025).astype(np.float64)
    print(f"single-cell {args.cell_genes} x {args.cell_ligands} x {args.cells}")
    med_c_old, t_c_old, old_c = _median(
        lambda: frozen.score_cells(xs, yc, backend="cpu"), runs=args.runs
    )
    med_c_new, t_c_new, new_c = _median(
        lambda: score_cells(xs, yc, backend="cpu"), runs=args.runs
    )
    print(f"old_cells runs={t_c_old}; median={med_c_old:.9f}s")
    print(f"new_cells runs={t_c_new}; median={med_c_new:.9f}s")
    print(f"cells_speedup={med_c_old / med_c_new:.4f}x")
    for key in ("auroc", "aupr", "pearson"):
        err = float(np.nanmax(np.abs(old_c[key] - new_c[key])))
        print(f"cells_{key}_max_abs={err:.17g}")


if __name__ == "__main__":
    main()
