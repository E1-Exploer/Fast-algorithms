"""Fair exact / full / approximate NNDSVD benchmark against R NMF 0.28."""

from __future__ import annotations

import os
import shutil
import statistics
import subprocess
import time

import numpy as np

from nmffast import nndsvd

R = (
    os.environ.get("RSCRIPT")
    or os.environ.get("R")
    or shutil.which("Rscript")
    or ""
)


def r_seconds(m: int, n: int, k: int, seed: int = 7) -> list[float]:
    code = f"""
    suppressPackageStartupMessages(library(NMF))
    set.seed({seed})
    A <- matrix(runif({m}*{n}), {m}, {n})
    invisible(NMF:::.nndsvd.internal(A, {k}, 0))
    for (i in 1:3) {{
        t <- system.time(invisible(NMF:::.nndsvd.internal(A, {k}, 0)))
        cat(sprintf("%.6f\\n", t[["elapsed"]]))
    }}
    """
    p = subprocess.run([R, "--vanilla", "-e", code], capture_output=True, text=True, check=True)
    return [float(ln) for ln in p.stdout.splitlines() if ln.strip()][-3:]


def py_seconds(fn, warmup: int = 1, repeats: int = 3) -> list[float]:
    for _ in range(warmup):
        fn()
    times = []
    for _ in range(repeats):
        t0 = time.perf_counter()
        fn()
        times.append(time.perf_counter() - t0)
    return times


if __name__ == "__main__":
    rng = np.random.default_rng(7)
    for m, n, k in ((400, 200, 15), (1000, 400, 20), (2000, 800, 20)):
        A = rng.random((m, n))
        full = nndsvd(A, k, backend="full")
        exact = nndsvd(A, k, backend="exact")
        full_times = py_seconds(lambda: nndsvd(A, k, backend="full"))
        exact_times = py_seconds(lambda: nndsvd(A, k, backend="exact"))
        approx_times = py_seconds(
            lambda: nndsvd(A, k, backend="approx", rng=0)
        )
        r_times = r_seconds(m, n, k)
        max_error = max(
            float(np.max(np.abs(full[0] - exact[0]))),
            float(np.max(np.abs(full[1] - exact[1]))),
        )
        full_median = statistics.median(full_times)
        exact_median = statistics.median(exact_times)
        print(
            {
                "shape": [m, n, k],
                "full_runs": full_times,
                "full_median": full_median,
                "exact_runs": exact_times,
                "exact_median": exact_median,
                "approx_runs": approx_times,
                "approx_median": statistics.median(approx_times),
                "r_runs": r_times,
                "r_median": statistics.median(r_times),
                "full_to_exact": full_median / exact_median,
                "r_to_exact": statistics.median(r_times) / exact_median,
                "max_abs_exact_full": max_error,
            }
        )
