"""Fair AUCell v1 / v2 / ctxcore benchmarks (fixed seed, 3-run median)."""

from __future__ import annotations

import statistics as stats
import time

import numpy as np

from aucellfast import aucell_from_ranks, rank_expression


def v1_aucell_from_ranks(ranks, gene_indices, weights=None, *, auc_threshold=0.05):
    """Frozen 0.1.0 padded-gather path for an in-process baseline."""
    from aucellfast.auc import _pad_regulons, derive_rank_cutoff

    ranks = np.asarray(ranks)
    n_cells, n_genes = ranks.shape
    cutoff = derive_rank_cutoff(auc_threshold, n_genes)
    idx, wgt, n_present = _pad_regulons(gene_indices, weights, n_genes)
    n_reg = idx.shape[0]
    if n_reg == 0:
        return np.zeros((n_cells, 0), dtype=np.float64)
    safe = np.where(idx >= 0, idx, 0)
    gathered = ranks[:, safe].astype(np.float64, copy=False)
    ok = idx >= 0
    contrib = np.clip(float(cutoff) - gathered, 0.0, None) * ok
    raw = np.einsum("crk,rk->cr", contrib, wgt)
    denom = (float(cutoff) + 1.0) * wgt.sum(axis=1)
    auc = np.zeros((n_cells, n_reg), dtype=np.float64)
    good = denom > 0
    auc[:, good] = raw[:, good] / denom[good]
    frac = np.ones_like(n_present)
    auc[:, frac < 0.80] = 0.0  # n_signature default == present
    return auc


def loop_auc(ranks, gene_indices, weights, auc_threshold):
    from ctxcore.recovery import aucs
    import pandas as pd

    n_genes = ranks.shape[1]
    out = np.empty((ranks.shape[0], len(gene_indices)), dtype=np.float64)
    for j, (g, w) in enumerate(zip(gene_indices, weights)):
        rnk = pd.DataFrame(ranks[:, g])
        out[:, j] = aucs(rnk, n_genes, w, auc_threshold)
    return out


def timed(fn, repeats=3, warmup=1):
    for _ in range(warmup):
        fn()
    times = []
    for _ in range(repeats):
        t0 = time.perf_counter()
        fn()
        times.append(time.perf_counter() - t0)
    return times


def main() -> None:
    rng = np.random.default_rng(21)
    # Warm ctxcore / numba caches so reported medians are hot-path.
    ranks0 = rank_expression(rng.random((40, 100)), seed=0)
    g0 = [rng.choice(100, size=10, replace=False) for _ in range(8)]
    w0 = [np.ones(10) for _ in range(8)]
    aucell_from_ranks(ranks0, g0, w0, backend="auto")
    aucell_from_ranks(ranks0, g0, w0, backend="numpy")
    v1_aucell_from_ranks(ranks0, g0, w0)
    loop_auc(ranks0, g0, w0, 0.05)

    cases = [(200, 400, 40, 15), (500, 800, 80, 20), (800, 1000, 150, 25), (2000, 2000, 300, 40)]
    print("shape backend_v2 v1_med v2_med ctx_med v1_to_v2 ctx_to_v2 max_abs_v1_v2 max_abs_ctx")
    for n_c, n_g, n_r, k in cases:
        expr = rng.random((n_c, n_g))
        ranks = rank_expression(expr, seed=1)
        genes = [rng.choice(n_g, size=k, replace=False) for _ in range(n_r)]
        weights = [np.ones(k, dtype=np.float64) for _ in range(n_r)]
        v1 = v1_aucell_from_ranks(ranks, genes, weights)
        v2 = aucell_from_ranks(ranks, genes, weights, backend="auto")
        ctx = loop_auc(ranks, genes, weights, 0.05)
        err_v1 = float(np.max(np.abs(v1 - v2)))
        err_ctx = float(np.max(np.abs(ctx - v2)))
        t_v1 = timed(lambda: v1_aucell_from_ranks(ranks, genes, weights))
        t_v2 = timed(lambda: aucell_from_ranks(ranks, genes, weights, backend="auto"))
        t_ctx = timed(lambda: loop_auc(ranks, genes, weights, 0.05), warmup=1, repeats=3)
        mv1, mv2, mctx = stats.median(t_v1), stats.median(t_v2), stats.median(t_ctx)
        print(
            f"{n_c}x{n_g}x{n_r}x{k} auto "
            f"{mv1:.6f} {mv2:.6f} {mctx:.6f} "
            f"{mv1/mv2:.2f}x {mctx/mv2:.2f}x {err_v1:.3e} {err_ctx:.3e}"
        )


if __name__ == "__main__":
    main()
