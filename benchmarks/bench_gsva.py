"""Time GSVA-Fast against Bioconductor GSVA 2.4."""

from __future__ import annotations

import os
import shutil
import subprocess
import time
from statistics import median

import numpy as np
from scipy.stats import rankdata

from gsvafast import plage, ssgsea, zscore
from gsvafast.gsva import _as_sets, _pad_sets

R = (
    os.environ.get("RSCRIPT")
    or os.environ.get("R")
    or shutil.which("Rscript")
    or ""
)


def r_seconds(method: str, m: int, n: int, n_sets: int, g: int, extra: str = "") -> list[float]:
    code = f"""
    suppressPackageStartupMessages(library(GSVA))
    set.seed(0)
    X <- matrix(runif({m}*{n}), {m}, {n})
    sets <- lapply(1:{n_sets}, function(i) sample.int({m}, {g}))
    names(sets) <- paste0("s", seq_along(sets))
    invisible(GSVA:::{method}(X, sets, {extra}verbose=FALSE))
    for (i in 1:3) {{
        t <- system.time(invisible(GSVA:::{method}(X, sets, {extra}verbose=FALSE)))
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


def ssgsea_v1(X, gene_sets, alpha=0.25, normalize=True):
    """Frozen 0.1.0 implementation for an in-process fair baseline."""
    A = np.asarray(X, dtype=np.float64)
    sets = _as_sets(gene_sets)
    n_genes, n_samples = A.shape
    ranks = np.empty((n_genes, n_samples), dtype=np.float64)
    for j in range(n_samples):
        ranks[:, j] = rankdata(A[:, j], method="average")
    ranks = ranks.astype(np.int64, copy=False)
    weights = np.abs(ranks.astype(np.float64, copy=False)) ** alpha
    order = np.argsort(-ranks, axis=0, kind="stable")
    pos = np.empty_like(order)
    pos[order, np.arange(n_samples)] = np.arange(n_genes)[:, None]
    idx, mask, sizes = _pad_sets(sets, n_genes)
    valid = mask[:, :, None]
    w = np.where(valid, weights[idx], 0.0)
    term = np.where(valid, n_genes - pos[idx], 0.0)
    step_in = (w * term).sum(axis=1) / np.maximum(w.sum(axis=1), 1e-300)
    k = sizes.astype(np.float64)[:, None]
    step_out = (n_genes * (n_genes + 1) / 2.0 - term.sum(axis=1)) / (n_genes - k)
    scores = step_in - step_out
    if normalize:
        scores /= float(scores.max() - scores.min())
    return scores


if __name__ == "__main__":
    for m, n, n_sets, g in ((800, 200, 80, 25), (1500, 400, 120, 40)):
        rng = np.random.default_rng(7)
        X = rng.random((m, n))
        sets = [rng.choice(m, size=g, replace=False) for _ in range(n_sets)]
        v1 = py_seconds(lambda: ssgsea_v1(X, sets))
        v2 = py_seconds(lambda: ssgsea(X, sets))
        official = r_seconds(
            "ssgsea", m, n, n_sets, g, "alpha=0.25, normalization=TRUE, "
        )
        error = float(np.max(np.abs(ssgsea_v1(X, sets) - ssgsea(X, sets))))
        print(
            {
                "shape": [m, n, n_sets, g],
                "seed": 7,
                "threads": 8,
                "v1_runs": v1,
                "v1_median": median(v1),
                "v2_runs": v2,
                "v2_median": median(v2),
                "official_runs": official,
                "official_median": median(official),
                "v1_to_v2": median(v1) / median(v2),
                "official_to_v2": median(official) / median(v2),
                "max_abs_v1_v2": error,
            }
        )
