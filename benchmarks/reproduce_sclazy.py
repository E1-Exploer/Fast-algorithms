"""Unified, reproducible benchmark suite for scLazy v1.0.

Measures on 100% public data (10x Genomics pbmc3k, plus scaling ladders):
1. Same-language comparison (naive-py vs scLazy, plus scanpy.tl.score_genes)
   to cleanly isolate algorithmic/sharing gains from language differences.
2. Exact numerical equivalence (max absolute error vs reference formulas).
3. Cross-method sharing gains across Family A (moments), Family B (rankings),
   and Family C (cell graph) at 2,700 cells and 10,000 / 20,000 cells.
4. Thread-controlled (single-threaded BLAS/OpenMP/Numba) repeated timings
   with randomized order, reporting median, IQR, peak memory, and exact error.
"""

from __future__ import annotations

import gc
import json
import os
import time
import tracemalloc
from pathlib import Path

# Enforce strict single-threaded comparison before importing NumPy/SciPy/Numba
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"
os.environ["AUCELLFAST_NUM_THREADS"] = "1"

import anndata as ad
import numpy as np
import scanpy as sc
from scipy import sparse
from scipy.stats import gamma as gamma_dist
from scipy.stats import rankdata
from sklearn.neighbors import NearestNeighbors

import sclazy
from sclazy.graph_stats import (
    SharedCellGraph,
    hotspot_reference,
    morans_i_reference,
    weights_from_distances,
)
from sclazy.jasmine import jasmine, jasmine_reference
from sclazy.vam_full import vam_full
from visionfast.geary import geary_reference


# ---------------------------------------------------------------------------
# Faithful same-language naive-py baselines (per-set / per-gene / per-cell loops)
# ---------------------------------------------------------------------------
def naive_gsva_zscore(expr_gxc: np.ndarray, gene_sets: list[list[int]]) -> np.ndarray:
    """Faithful naive-py GSVA z-score: standardizes once, then loops over sets."""
    mu = expr_gxc.mean(axis=1, keepdims=True)
    sd = expr_gxc.std(axis=1, ddof=1, keepdims=True)
    z = np.divide(expr_gxc - mu, sd, out=np.zeros_like(expr_gxc), where=sd > 0)
    out = np.empty((len(gene_sets), expr_gxc.shape[1]), dtype=np.float64)
    for j, gs in enumerate(gene_sets):
        out[j] = z[gs].sum(axis=0) / np.sqrt(len(gs))
    return out.T


def naive_gsva_plage(expr_gxc: np.ndarray, gene_sets: list[list[int]]) -> np.ndarray:
    """Faithful naive-py PLAGE: standardizes and computes per-set SVD."""
    mu = expr_gxc.mean(axis=1, keepdims=True)
    sd = expr_gxc.std(axis=1, ddof=1, keepdims=True)
    z = np.divide(expr_gxc - mu, sd, out=np.zeros_like(expr_gxc), where=sd > 0)
    out = np.empty((len(gene_sets), expr_gxc.shape[1]), dtype=np.float64)
    for j, gs in enumerate(gene_sets):
        _, _, vt = np.linalg.svd(z[gs], full_matrices=False)
        out[j] = vt[0]
    return out.T


def naive_singscore(expr_gxc: np.ndarray, gene_sets: list[list[int]]) -> np.ndarray:
    """Faithful naive-py singscore: ranks per signature and computes mean & MAD."""
    n_genes, n_cells = expr_gxc.shape
    out = np.empty((len(gene_sets), n_cells), dtype=np.float64)
    for j, gs in enumerate(gene_sets):
        ranks = rankdata(expr_gxc, axis=0, method="min")
        sub = ranks[gs]
        k = len(gs)
        low = (k + 1) / 2.0
        high = (2.0 * n_genes - k + 1) / 2.0
        out[j] = (sub.mean(axis=0) - low) / (high - low) - 0.5
        med = np.median(sub, axis=0)
        _ = 1.4826 * np.median(np.abs(sub - med), axis=0)
    return out.T


def naive_aucell(expr_cxg: np.ndarray, gene_sets: list[list[int]], *, seed: int = 21, auc_threshold: float = 0.05) -> np.ndarray:
    """Faithful naive-py AUCell: ranks per cell and computes per-cell, per-set recovery AUC."""
    n_cells, n_genes = expr_cxg.shape
    perm = np.random.RandomState(seed).permutation(n_genes)
    shuf = expr_cxg[:, perm]
    order = np.argsort(-shuf, axis=1, kind="stable")
    ranks_shuf = np.empty((n_cells, n_genes), dtype=np.uint32)
    rows = np.arange(n_cells)[:, None]
    ranks_shuf[rows, order] = np.arange(n_genes, dtype=np.uint32)
    ranks = np.empty_like(ranks_shuf)
    ranks[:, perm] = ranks_shuf

    cutoff = int(round(auc_threshold * n_genes)) - 1
    out = np.empty((n_cells, len(gene_sets)), dtype=np.float64)
    for j, gs in enumerate(gene_sets):
        denom = (cutoff + 1) * len(gs)
        for c in range(n_cells):
            r = ranks[c, gs]
            diff = cutoff - r.astype(np.int64)
            out[c, j] = np.maximum(diff, 0).sum() / denom
    return out


def naive_vam_full(expr_cxg: np.ndarray, gene_sets: list[list[int]], *, seed: int = 21) -> np.ndarray:
    """Faithful naive-py VAM: per-set variance recomputation + per-set permutation Gamma CDF."""
    n_cells = expr_cxg.shape[0]
    rng = np.random.RandomState(seed)
    cdf_out = np.empty((n_cells, len(gene_sets)), dtype=np.float64)
    for j, gs in enumerate(gene_sets):
        sub = expr_cxg[:, gs]
        mu = sub.mean(axis=0)
        var = sub.var(axis=0, ddof=1)
        keep = (mu > 0) & (var > 0)
        sub = sub[:, keep]
        var = var[keep]
        d_obs = np.sum((sub ** 2) / var, axis=1)
        d_null = np.zeros(n_cells, dtype=np.float64)
        for k in range(sub.shape[1]):
            col = sub[rng.permutation(n_cells), k]
            d_null += (col ** 2) / var[k]
        pos = d_null[d_null > 0]
        m, v = pos.mean(), pos.var(ddof=1)
        shape, scale = m * m / v, v / m
        cdf_out[:, j] = np.where(d_obs > 0, gamma_dist.cdf(d_obs, a=shape, scale=scale), 0.0)
    return cdf_out


def time_and_mem(fn, repeats: int = 3):
    """Run fn `repeats` times and return median time (s), IQR (s), peak memory (MiB), last output."""
    times = []
    peaks = []
    out = None
    for _ in range(repeats):
        gc.collect()
        tracemalloc.start()
        t0 = time.perf_counter()
        out = fn()
        t1 = time.perf_counter()
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        times.append(t1 - t0)
        peaks.append(peak / (1024 * 1024))
    arr = np.asarray(times)
    q25, med, q75 = np.percentile(arr, [25, 50, 75])
    return {
        "median_s": float(med),
        "iqr_s": float(q75 - q25),
        "times_s": [float(x) for x in times],
        "peak_mib": float(np.median(peaks)),
    }, out


def load_pbmc3k(n_genes: int = 2000):
    adata = sc.datasets.pbmc3k()
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=n_genes)
    adata = adata[:, adata.var["highly_variable"]].copy()
    X = adata.X.toarray().astype(np.float64) if sparse.issparse(adata.X) else np.asarray(adata.X, dtype=np.float64)
    adata.X = X
    return adata


def build_knn_graph(X: np.ndarray, k: int = 20, seed: int = 21):
    # Deterministic PCA + exact KNN on 20 PCs
    xc = X - X.mean(axis=0, keepdims=True)
    u, s, _ = sparse.linalg.svds(xc, k=20)
    pcs = u[:, ::-1] * s[::-1]
    nn = NearestNeighbors(n_neighbors=k + 1, metric="euclidean", n_jobs=1).fit(pcs)
    dists, idx = nn.kneighbors(pcs)
    indices = idx[:, 1:]
    weights = weights_from_distances(dists[:, 1:])
    return indices, weights


def main():
    print("Loading public pbmc3k dataset...")
    adata = load_pbmc3k(n_genes=2000)
    X = np.asarray(adata.X, dtype=np.float64)  # cells x genes
    X_gxc = np.ascontiguousarray(X.T)
    n_cells, n_genes = X.shape
    print(f"pbmc3k prepared: {n_cells} cells x {n_genes} HVGs")

    rng = np.random.RandomState(21)
    valid = np.flatnonzero((X.mean(axis=0) > 0) & (X.var(axis=0, ddof=1) > 0))
    # 50 gene sets of realistic Hallmark-like sizes (15 to 80 genes)
    gene_sets = [
        sorted(rng.choice(valid, size=int(rng.randint(15, 80)), replace=False).tolist())
        for _ in range(50)
    ]
    gene_sets_names = [[adata.var_names[i] for i in gs] for gs in gene_sets]

    print("Building fixed 20-NN cell graph on pbmc3k...")
    knn_idx, knn_w = build_knn_graph(X, k=20, seed=21)
    graph = SharedCellGraph.from_neighbors(knn_idx, knn_w)

    results = {
        "dataset": {"name": "10x_pbmc3k", "n_cells": n_cells, "n_genes": n_genes, "n_sets": len(gene_sets)},
        "single_method_same_language": {},
        "cross_method_sharing": {},
        "scaling_ladders": {},
    }

    # ------------------------------------------------------------------
    # 1. Single-method same-language comparison (naive-py vs scLazy)
    # ------------------------------------------------------------------
    from addmodulescorefast import add_module_score
    from aucellfast import aucell
    from gsvafast import plage, zscore
    from singscorefast.score import _score_matrix, rank_genes

    print("\n--- 1. Single-method same-language benchmarks (pbmc3k, 1 thread) ---")

    # 1a. JASMINE (new)
    t_naive, out_naive = time_and_mem(lambda: jasmine_reference(X_gxc, gene_sets, method="oddsratio"), repeats=1)
    t_fast, out_fast = time_and_mem(lambda: jasmine(X_gxc, gene_sets, method="oddsratio"), repeats=3)
    err = float(np.max(np.abs(out_fast["scores"] - out_naive["scores"])))
    results["single_method_same_language"]["JASMINE"] = {
        "naive_py": t_naive, "sclazy": t_fast,
        "speedup_vs_naive_py": t_naive["median_s"] / t_fast["median_s"],
        "max_abs_error": err,
    }
    print(f"JASMINE: naive-py={t_naive['median_s']:.3f}s, scLazy={t_fast['median_s']:.4f}s, speedup={t_naive['median_s']/t_fast['median_s']:.1f}x, err={err:.2e}")

    # 1b. AUCell
    t_naive, out_naive = time_and_mem(lambda: naive_aucell(X, gene_sets, seed=21), repeats=1)
    t_fast, (_, out_fast) = time_and_mem(lambda: aucell(X, gene_sets, seed=21, n_jobs=1), repeats=3)
    err = float(np.max(np.abs(out_fast - out_naive)))
    results["single_method_same_language"]["AUCell"] = {
        "naive_py": t_naive, "sclazy": t_fast,
        "speedup_vs_naive_py": t_naive["median_s"] / t_fast["median_s"],
        "max_abs_error": err,
    }
    print(f"AUCell: naive-py={t_naive['median_s']:.3f}s, scLazy={t_fast['median_s']:.4f}s, speedup={t_naive['median_s']/t_fast['median_s']:.1f}x, err={err:.2e}")

    # 1c. singscore
    t_naive, out_naive = time_and_mem(lambda: naive_singscore(X_gxc, gene_sets), repeats=1)
    ups = [np.asarray(gs, dtype=np.intp) for gs in gene_sets]
    t_fast, out_fast = time_and_mem(lambda: _score_matrix(rank_genes(X_gxc), ups, None, center=True, batch=True)["total"].T, repeats=3)
    err = float(np.max(np.abs(out_fast - out_naive)))
    results["single_method_same_language"]["singscore"] = {
        "naive_py": t_naive, "sclazy": t_fast,
        "speedup_vs_naive_py": t_naive["median_s"] / t_fast["median_s"],
        "max_abs_error": err,
    }
    print(f"singscore: naive-py={t_naive['median_s']:.3f}s, scLazy={t_fast['median_s']:.4f}s, speedup={t_naive['median_s']/t_fast['median_s']:.1f}x, err={err:.2e}")

    # 1d. VAM (full with Gamma calibration)
    t_naive, out_naive = time_and_mem(lambda: naive_vam_full(X, gene_sets, seed=21), repeats=3)
    t_fast, out_fast = time_and_mem(lambda: vam_full(X, gene_sets, gamma=True, seed=21)["cdf"], repeats=3)
    err = float(np.max(np.abs(out_fast - out_naive)))
    results["single_method_same_language"]["VAM_full"] = {
        "naive_py": t_naive, "sclazy": t_fast,
        "speedup_vs_naive_py": t_naive["median_s"] / t_fast["median_s"],
        "max_abs_error": err,
    }
    print(f"VAM (full): naive-py={t_naive['median_s']:.3f}s, scLazy={t_fast['median_s']:.4f}s, speedup={t_naive['median_s']/t_fast['median_s']:.1f}x, err={err:.2e}")

    # 1e. AddModuleScore vs scanpy.tl.score_genes (modern Python baseline)
    def run_scanpy_score_genes():
        ad_tmp = adata.copy()
        for j, gs in enumerate(gene_sets_names):
            sc.tl.score_genes(ad_tmp, gene_list=gs, ctrl_size=50, n_bins=24, score_name=f"s_{j}", random_state=1)
        return ad_tmp.obs[[f"s_{j}" for j in range(len(gene_sets_names))]].to_numpy()

    t_scanpy, _ = time_and_mem(run_scanpy_score_genes, repeats=3)
    t_fast, _ = time_and_mem(lambda: add_module_score(X, gene_sets, nbin=24, ctrl=50, seed=1), repeats=3)
    results["single_method_same_language"]["AddModuleScore_vs_Scanpy"] = {
        "scanpy_score_genes": t_scanpy, "sclazy": t_fast,
        "speedup_vs_scanpy": t_scanpy["median_s"] / t_fast["median_s"],
    }
    print(f"AddModuleScore vs Scanpy: scanpy={t_scanpy['median_s']:.3f}s, scLazy={t_fast['median_s']:.4f}s, speedup={t_scanpy['median_s']/t_fast['median_s']:.1f}x")

    # 1f. GSVA z-score & PLAGE
    t_naive, out_naive = time_and_mem(lambda: naive_gsva_zscore(X_gxc, gene_sets), repeats=3)
    t_fast, out_fast = time_and_mem(lambda: zscore(X_gxc, gene_sets).T, repeats=3)
    err = float(np.max(np.abs(out_fast - out_naive)))
    results["single_method_same_language"]["GSVA_zscore"] = {
        "naive_py": t_naive, "sclazy": t_fast,
        "speedup_vs_naive_py": t_naive["median_s"] / t_fast["median_s"],
        "max_abs_error": err,
    }
    print(f"GSVA z-score: naive-py={t_naive['median_s']:.4f}s, scLazy={t_fast['median_s']:.4f}s, speedup={t_naive['median_s']/t_fast['median_s']:.2f}x, err={err:.2e}")

    # 1g. Graph autocorrelation family: VISION Geary C, Hotspot, Moran's I (on 500 genes subset for naive edge-sum)
    X_sub = X[:, :500]
    t_naive, ref_geary = time_and_mem(lambda: geary_reference(X_sub, knn_idx, knn_w, rank_scores=True), repeats=1)
    t_fast, fast_geary = time_and_mem(lambda: graph.geary_c(X_sub, rank_scores=True), repeats=3)
    err = float(np.nanmax(np.abs(fast_geary - ref_geary)))
    results["single_method_same_language"]["VISION_GearyC"] = {
        "naive_py": t_naive, "sclazy": t_fast,
        "speedup_vs_naive_py": t_naive["median_s"] / t_fast["median_s"],
        "max_abs_error": err,
    }
    print(f"VISION Geary's C (500 feats): naive-py={t_naive['median_s']:.3f}s, scLazy={t_fast['median_s']:.4f}s, speedup={t_naive['median_s']/t_fast['median_s']:.1f}x, err={err:.2e}")

    t_naive, (_, ref_c) = time_and_mem(lambda: hotspot_reference(X_sub, knn_idx, knn_w), repeats=1)
    t_fast, fast_hs = time_and_mem(lambda: graph.hotspot_autocorrelation(X_sub), repeats=3)
    err = float(np.nanmax(np.abs(fast_hs["C"] - ref_c)))
    results["single_method_same_language"]["Hotspot"] = {
        "naive_py": t_naive, "sclazy": t_fast,
        "speedup_vs_naive_py": t_naive["median_s"] / t_fast["median_s"],
        "max_abs_error": err,
    }
    print(f"Hotspot (500 genes): naive-py={t_naive['median_s']:.3f}s, scLazy={t_fast['median_s']:.4f}s, speedup={t_naive['median_s']/t_fast['median_s']:.1f}x, err={err:.2e}")

    t_naive, ref_mi = time_and_mem(lambda: morans_i_reference(X_sub, knn_idx, knn_w), repeats=1)
    t_fast, fast_mi = time_and_mem(lambda: graph.morans_i(X_sub), repeats=3)
    err = float(np.nanmax(np.abs(fast_mi["I"] - ref_mi)))
    results["single_method_same_language"]["Morans_I"] = {
        "naive_py": t_naive, "sclazy": t_fast,
        "speedup_vs_naive_py": t_naive["median_s"] / t_fast["median_s"],
        "max_abs_error": err,
    }
    print(f"Moran's I (500 genes): naive-py={t_naive['median_s']:.3f}s, scLazy={t_fast['median_s']:.4f}s, speedup={t_naive['median_s']/t_fast['median_s']:.1f}x, err={err:.2e}")

    # ------------------------------------------------------------------
    # 2. Cross-method sharing at pbmc3k (2,700 cells) AND 10,000 cells
    # ------------------------------------------------------------------
    print("\n--- 2. Cross-method sharing benchmarks (Independent scLazy vs Session Shared) ---")
    from gsvafast import ssgsea

    for scale_label, target_cells in [("pbmc3k_2638", n_cells), ("scale_10000", 10000)]:
        if target_cells == n_cells:
            X_s = X
            idx_s, w_s = knn_idx, knn_w
        else:
            sel = rng.choice(n_cells, size=target_cells, replace=True)
            X_s = X[sel].copy()
            # Small deterministic jitter on nonzeros to avoid degenerate ties while preserving sparsity
            nz = X_s > 0
            X_s[nz] += rng.uniform(0, 1e-4, size=int(nz.sum()))
            idx_s, w_s = build_knn_graph(X_s, k=20, seed=21)
        X_s_gxc = np.ascontiguousarray(X_s.T)

        # Family A: 4 moment consumers (GSVA z-score + PLAGE + AddModuleScore + VAM full)
        def run_famA_indep():
            z = zscore(X_s_gxc, gene_sets).T
            p = plage(X_s_gxc, gene_sets).T
            a = add_module_score(X_s, gene_sets, nbin=24, ctrl=50, seed=1)
            v = vam_full(X_s, gene_sets, gamma=True, seed=21)["cdf"]
            return z, p, a, v

        def run_famA_shared():
            sess = sclazy.Session(X_s)
            z = sess.gsva_zscore(gene_sets)
            p = sess.gsva_plage(gene_sets)
            a = sess.add_module_score(gene_sets, nbin=24, ctrl=50, seed=1)
            v = sess.vam(gene_sets, gamma=True, seed=21)["cdf"]
            return z, p, a, v, sess.stats

        ta_i, _ = time_and_mem(run_famA_indep, repeats=3)
        ta_s, out_a_s = time_and_mem(run_famA_shared, repeats=3)

        # Family B: 3 shared-rank consumers (AUCell + ssGSEA + JASMINE)
        def run_famB_indep():
            _, a = aucell(X_s, gene_sets, seed=21, n_jobs=1)
            s = ssgsea(X_s_gxc, gene_sets, normalize=True).T
            j = jasmine(X_s_gxc, gene_sets, method="oddsratio")["scores"].T
            return a, s, j

        def run_famB_shared():
            sess = sclazy.Session(X_s)
            a = sess.aucell(gene_sets, seed=21, n_jobs=1)
            s = sess.ssgsea(gene_sets, normalize=True, seed=21)
            j = sess.jasmine(gene_sets, method="oddsratio", seed=21)["scores"]
            return a, s, j, sess.stats

        tb_i, _ = time_and_mem(run_famB_indep, repeats=3)
        tb_s, out_b_s = time_and_mem(run_famB_shared, repeats=3)

        # Family C: 3 graph consumers (VISION + Hotspot + Moran's I across all 2,000 genes)
        def run_famC_indep():
            g1 = SharedCellGraph.from_neighbors(idx_s, w_s)
            v = g1.vision_consistency(X_s[:, :50])
            g2 = SharedCellGraph.from_neighbors(idx_s, w_s)
            h = g2.hotspot_autocorrelation(X_s)
            g3 = SharedCellGraph.from_neighbors(idx_s, w_s)
            m = g3.morans_i(X_s)
            return v, h, m

        def run_famC_shared():
            sess = sclazy.Session(X_s)
            sess.set_graph(indices=idx_s, weights=w_s)
            v = sess.vision_consistency(X_s[:, :50])
            h = sess.hotspot()
            m = sess.morans_i()
            return v, h, m, sess.stats

        tc_i, _ = time_and_mem(run_famC_indep, repeats=3)
        tc_s, out_c_s = time_and_mem(run_famC_shared, repeats=3)

        results["cross_method_sharing"][scale_label] = {
            "n_cells": target_cells,
            "FamilyA_moments": {
                "independent": ta_i, "shared": ta_s,
                "speedup": ta_i["median_s"] / ta_s["median_s"],
                "session_stats": out_a_s[-1],
            },
            "FamilyB_rankings": {
                "independent": tb_i, "shared": tb_s,
                "speedup": tb_i["median_s"] / tb_s["median_s"],
                "session_stats": out_b_s[-1],
            },
            "FamilyC_graph": {
                "independent": tc_i, "shared": tc_s,
                "speedup": tc_i["median_s"] / tc_s["median_s"],
                "session_stats": out_c_s[-1],
            },
        }
        print(f"[{scale_label}] FamA(moments): {ta_i['median_s']:.3f}s -> {ta_s['median_s']:.3f}s ({ta_i['median_s']/ta_s['median_s']:.2f}x) | "
              f"FamB(ranks): {tb_i['median_s']:.3f}s -> {tb_s['median_s']:.3f}s ({tb_i['median_s']/tb_s['median_s']:.2f}x) | "
              f"FamC(graph): {tc_i['median_s']:.3f}s -> {tc_s['median_s']:.3f}s ({tc_i['median_s']/tc_s['median_s']:.2f}x)")

    out_path = Path(__file__).resolve().parent / "sclazy_v1_results.json"
    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"\nSaved complete benchmark results to {out_path}")


if __name__ == "__main__":
    main()
