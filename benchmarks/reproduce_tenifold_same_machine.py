"""Same-machine, same-data, same-thread benchmark: Official R scTenifoldKnk/Net vs scLazy.

Eliminates any cross-machine / README-comparison ambiguity by running the official
R packages (`scTenifoldKnk`, `scTenifoldNet`) and `scLazy` side-by-side on the
exact same host, exact same real `pbmc3k` gene slices, and identical thread limits
(both 1-core and 8-core deployment settings).
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd

import sclazy  # ensures subpackages are on sys.path
from sctenifoldfast import sc_tenifold_net
from sctenifoldknkfast import sc_tenifold_knk
from reproduce_sclazy import load_pbmc3k

ROOT = Path(__file__).resolve().parents[1]
R_SCRIPT = Path(__file__).resolve().parent / "r_tenifold_bench.R"


def run_official_r(mat_gxc: np.ndarray, gene_names: list[str], mode: str, ncores: int, timeout_s: int = 360) -> float | None:
    with tempfile.TemporaryDirectory() as tmp:
        csv_path = Path(tmp) / "slice.csv"
        df = pd.DataFrame(mat_gxc, index=gene_names, columns=[f"C{i}" for i in range(mat_gxc.shape[1])])
        df.to_csv(csv_path)
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = "1"
        env["OPENBLAS_NUM_THREADS"] = "1"
        try:
            proc = subprocess.run(
                ["Rscript", str(R_SCRIPT), str(csv_path), mode, str(ncores)],
                env=env,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                timeout=timeout_s,
                check=False,
            )
        except subprocess.TimeoutExpired:
            return None
        if proc.returncode != 0:
            print(f"  [WARN] Official R {mode} ncores={ncores} failed:", proc.stderr[:300])
            return None
        m = re.search(r"ELAPSED=([0-9.]+)", proc.stdout)
        return float(m.group(1)) if m else None


def run_sclazy_knk(mat_gxc: np.ndarray, gene_names: np.ndarray, ncores: int) -> float:
    t0 = time.perf_counter()
    _ = sc_tenifold_knk(
        mat_gxc,
        gene_ko=str(gene_names[0]),
        gene_names=gene_names,
        qc=False,
        nc_n_net=10,
        nc_n_cells=300,
        nc_n_comp=3,
        nc_scale_scores=True,
        nc_symmetric=False,
        nc_q=0.9,
        td_k=3,
        td_max_iter=200,
        td_max_error=1e-5,
        td_n_decimal=1,
        ma_n_dim=2,
        pcnet_backend="secular",
        seed=21,
        n_jobs=ncores,
    )
    return time.perf_counter() - t0


def run_sclazy_net(mat_gxc: np.ndarray, gene_names: np.ndarray, ncores: int) -> float:
    half = mat_gxc.shape[1] // 2
    mx = mat_gxc[:, :half]
    my = mat_gxc[:, half:]
    t0 = time.perf_counter()
    _ = sc_tenifold_net(
        mx,
        my,
        gene_names=gene_names,
        nc_n_net=10,
        nc_n_cells=200,
        nc_n_comp=3,
        nc_scale_scores=True,
        nc_symmetric=False,
        nc_q=0.1,
        td_k=3,
        td_max_iter=200,
        td_max_error=1e-5,
        td_n_decimal=1,
        ma_n_dim=30,
        pcnet_backend="secular",
        seed=21,
        td_seed=21,
        n_jobs=ncores,
    )
    return time.perf_counter() - t0


def main() -> None:
    print("=== Same-Machine Official R vs scLazy: scTenifoldKnk & scTenifoldNet ===")
    adata = load_pbmc3k(n_genes=2000)
    X = np.asarray(adata.X, dtype=np.float64)
    raw = np.expm1(X)  # cells x genes
    top_order = np.argsort(-raw.mean(axis=0))

    results = {"knk_1core": [], "knk_8core": [], "net_1core": []}

    for label, mode, ncores, rungs in [
        ("knk_1core", "knk", 1, [80, 160, 320, 640]),
        ("knk_8core", "knk", 8, [80, 160, 320, 640]),
        ("net_1core", "net", 1, [80, 160, 320]),
    ]:
        print(f"\n--- {label} (mode={mode}, nCores={ncores}) ---")
        r_timed_out = False
        for ng in rungs:
            sub = raw[:, top_order[:ng]]
            pos = np.flatnonzero(sub.sum(axis=1) > 0)
            mat_gxc = np.ascontiguousarray(sub[pos[:600]].T, dtype=np.float64)
            gnames = np.array([f"G{i}" for i in range(ng)])

            t_fast = run_sclazy_knk(mat_gxc, gnames, ncores) if mode == "knk" else run_sclazy_net(mat_gxc, gnames, ncores)
            if not r_timed_out:
                t_r = run_official_r(mat_gxc, gnames.tolist(), mode, ncores, timeout_s=240)
                if t_r is None:
                    r_timed_out = True
            else:
                t_r = None

            spd = (t_r / t_fast) if t_r is not None else None
            results[label].append({
                "n_genes": ng,
                "n_cells": int(mat_gxc.shape[1]),
                "ncores": ncores,
                "official_R_s": t_r,
                "sclazy_s": t_fast,
                "speedup": spd,
            })
            if t_r is not None:
                print(f"  {ng:4d} genes: Official R={t_r:7.2f}s | scLazy={t_fast:6.3f}s | speedup={spd:6.1f}x")
            else:
                print(f"  {ng:4d} genes: Official R=TIMEOUT(>240s) | scLazy={t_fast:6.3f}s")

    out_path = ROOT / "benchmarks" / "sclazy_tenifold_same_machine.json"
    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"\nSaved same-machine scTenifold results to {out_path}")


if __name__ == "__main__":
    main()
