"""Live 0.3.0 (serial 10 nets) vs 0.3.1 (os.cpu_count() net pool)."""

from __future__ import annotations

import os
import statistics
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

_n = str(os.cpu_count() or 1)
for _k in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ.setdefault(_k, _n)

from sctenifoldfast import (  # noqa: E402
    make_networks,
    make_networks_threadpool_workers,
    pcr_coefficients_secular,
    standardize_like_r,
)


def _counts(genes: int, cells: int, seed: int = 7) -> np.ndarray:
    rng = np.random.default_rng(seed)
    return rng.poisson(1.8, size=(genes, cells)).astype(np.float64) + 0.25


def median_time(fn, *, warmup: int = 0, runs: int = 2) -> tuple[list[float], float]:
    for _ in range(warmup):
        fn()
    timings = []
    for _ in range(runs):
        start = time.perf_counter()
        fn()
        timings.append(time.perf_counter() - start)
    return timings, statistics.median(timings)


def main() -> None:
    host = os.cpu_count() or 1
    genes, cells, n_net = 1000, 500, 10
    print(
        f"host_logical_cores={host} "
        f"net_workers={make_networks_threadpool_workers(n_net)}"
    )
    counts = _counts(genes, cells)
    names = np.array([f"g{i}" for i in range(genes)])
    X = standardize_like_r(counts)
    a = pcr_coefficients_secular(X, 3, n_jobs=1)
    b = pcr_coefficients_secular(X, 3)
    print(f"single secular max_abs={float(np.max(np.abs(a - b))):.3e}")

    draws = [np.arange(cells) for _ in range(n_net)]
    kw = dict(
        n_net=n_net,
        n_cells=cells,
        n_comp=3,
        q=0.95,
        backend="secular",
        cell_indices=draws,
    )
    old = make_networks(counts, names, n_jobs=1, **kw)
    new = make_networks(counts, names, n_jobs=None, **kw)
    err = max(float(np.max(np.abs(u - v))) for u, v in zip(old, new))
    print(f"10-net 1000x500 max_abs old-vs-new={err:.3e}")

    old_runs, old_med = median_time(
        lambda: make_networks(counts, names, n_jobs=1, **kw), warmup=1, runs=2
    )
    new_runs, new_med = median_time(
        lambda: make_networks(counts, names, n_jobs=None, **kw), warmup=1, runs=2
    )
    print(
        f"10-net 1000x500 old={old_med:.4f}s new={new_med:.4f}s "
        f"speedup={old_med / new_med:.2f}x"
    )
    print("old_runs", old_runs)
    print("new_runs", new_runs)


if __name__ == "__main__":
    main()
