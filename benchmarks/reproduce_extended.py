"""Extended reproducible benchmarks for scLazy v1.0:
1. Second independent public dataset (Paul et al. myeloid differentiation, scanpy.datasets.paul15)
2. Gene-set count scaling ladder (10 -> 50 -> 200 -> 500 gene sets on pbmc3k)
3. Multi-thread scaling (1 / 2 / 4 / 8 threads via isolated subprocesses on 10,000 cells)
4. End-to-end downstream biological concordance (Spearman, Top-K Jaccard, clustering ARI)
"""

from __future__ import annotations

import gc
import json
import os
import subprocess
import sys
import time
import tracemalloc
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"
os.environ["AUCELLFAST_NUM_THREADS"] = "1"

import numpy as np
import scanpy as sc
from scipy import sparse
from scipy.stats import spearmanr
from sklearn.metrics import adjusted_rand_score

import sclazy
from sclazy.graph_stats import SharedCellGraph, hotspot_reference, morans_i_reference
from sclazy.jasmine import jasmine, jasmine_reference
from sclazy.vam_full import vam_full
from visionfast.geary import geary_reference

from reproduce_sclazy import (
    build_knn_graph,
    load_pbmc3k,
    naive_aucell,
    naive_gsva_plage,
    naive_gsva_zscore,
    naive_singscore,
    naive_vam_full,
    time_and_mem,
)


def load_paul15(n_genes: int = 2000):
    adata = sc.datasets.paul15()
    X = adata.X.toarray().astype(np.float64) if sparse.issparse(adata.X) else np.asarray(adata.X, dtype=np.float64)
    # Ensure nonnegative finite values (paul15 is log-scale UMI/counts; clip tiny negatives if any)
    X = np.maximum(X, 0.0)
    var = X.var(axis=0, ddof=1)
    top_idx = np.argsort(-var)[: min(n_genes, X.shape[1])]
    adata = adata[:, top_idx].copy()
    adata.X = X[:, top_idx].copy()
    return adata


def run_dataset_paul15() -> dict:
    print("\n[1/4] Second independent public dataset: Paul15 (hematopoiesis)...")
    adata = load_paul15(n_genes=2000)
    X = np.asarray(adata.X, dtype=np.float64)
    X_gxc = np.ascontiguousarray(X.T)
    n_cells, n_genes = X.shape
    nnz_frac = float(np.mean(X > 0))
    print(f"  paul15 prepared: {n_cells} cells x {n_genes} genes (nonzero fraction = {nnz_frac:.3f})")

    rng = np.random.RandomState(42)
    valid = np.flatnonzero((X.mean(axis=0) > 0) & (X.var(axis=0, ddof=1) > 0))
    gene_sets = [
        sorted(rng.choice(valid, size=int(rng.randint(15, 80)), replace=False).tolist())
        for _ in range(50)
    ]
    gene_sets_names = [[adata.var_names[i] for i in gs] for gs in gene_sets]
    knn_idx, knn_w = build_knn_graph(X, k=20, seed=42)
    graph = SharedCellGraph.from_neighbors(knn_idx, knn_w)

    from addmodulescorefast import add_module_score
    from aucellfast import aucell
    from gsvafast import plage, ssgsea, zscore
    from singscorefast.score import _score_matrix, rank_genes

    single = {}

    def rec(name, tb, tf, err=None, btype="naive_py"):
        spd = tb["median_s"] / tf["median_s"]
        single[name] = {
            "baseline_type": btype,
            "baseline": tb,
            "sclazy": tf,
            "speedup": spd,
            "max_abs_error": err,
        }
        print(f"  paul15 {name:16s}: base={tb['median_s']:.4f}s, scLazy={tf['median_s']:.4f}s ({spd:.2f}x)" + (f", err={err:.2e}" if err is not None else ""))

    def run_scanpy_sg():
        ad_tmp = adata.copy()
        for j, gs in enumerate(gene_sets_names):
            sc.tl.score_genes(ad_tmp, gene_list=gs, ctrl_size=50, n_bins=24, score_name=f"s_{j}", random_state=1)
        return ad_tmp.obs[[f"s_{j}" for j in range(len(gene_sets_names))]].to_numpy()

    tb, _ = time_and_mem(run_scanpy_sg, repeats=2)
    tf, _ = time_and_mem(lambda: add_module_score(X, gene_sets, nbin=24, ctrl=50, seed=1), repeats=3)
    rec("AddModuleScore", tb, tf, None, btype="scanpy.tl.score_genes")

    tb, ob = time_and_mem(lambda: naive_singscore(X_gxc, gene_sets), repeats=1)
    ups = [np.asarray(gs, dtype=np.intp) for gs in gene_sets]
    tf, of = time_and_mem(lambda: _score_matrix(rank_genes(X_gxc), ups, None, center=True, batch=True)["total"].T, repeats=3)
    rec("singscore", tb, tf, float(np.max(np.abs(of - ob))))

    tb, ob = time_and_mem(lambda: jasmine_reference(X_gxc, gene_sets, method="oddsratio"), repeats=1)
    tf, of = time_and_mem(lambda: jasmine(X_gxc, gene_sets, method="oddsratio"), repeats=3)
    rec("JASMINE", tb, tf, float(np.max(np.abs(of["scores"] - ob["scores"]))))

    tb, ob = time_and_mem(lambda: naive_aucell(X, gene_sets, seed=21), repeats=1)
    tf, (_, of) = time_and_mem(lambda: aucell(X, gene_sets, seed=21, n_jobs=1), repeats=3)
    rec("AUCell", tb, tf, float(np.max(np.abs(of - ob))))

    tb, ob = time_and_mem(lambda: naive_gsva_zscore(X_gxc, gene_sets), repeats=3)
    tf, of = time_and_mem(lambda: zscore(X_gxc, gene_sets).T, repeats=3)
    rec("GSVA_zscore", tb, tf, float(np.max(np.abs(of - ob))))

    tb, ob = time_and_mem(lambda: naive_gsva_plage(X_gxc, gene_sets), repeats=3)
    tf, of = time_and_mem(lambda: plage(X_gxc, gene_sets).T, repeats=3)
    signs = np.sign(np.sum(of * ob, axis=0))
    signs[signs == 0] = 1.0
    rec("GSVA_PLAGE", tb, tf, float(np.max(np.abs(of * signs - ob))))

    X_sub = X[:, :500]
    tb, ob = time_and_mem(lambda: geary_reference(X_sub, knn_idx, knn_w, rank_scores=True), repeats=1)
    tf, of = time_and_mem(lambda: graph.geary_c(X_sub, rank_scores=True), repeats=3)
    rec("VISION_GearyC", tb, tf, float(np.nanmax(np.abs(of - ob))))

    tb, (_, ob) = time_and_mem(lambda: hotspot_reference(X_sub, knn_idx, knn_w), repeats=1)
    tf, of = time_and_mem(lambda: graph.hotspot_autocorrelation(X_sub), repeats=3)
    rec("Hotspot", tb, tf, float(np.nanmax(np.abs(of["C"] - ob))))

    tb, ob = time_and_mem(lambda: morans_i_reference(X_sub, knn_idx, knn_w), repeats=1)
    tf, of = time_and_mem(lambda: graph.morans_i(X_sub), repeats=3)
    rec("Morans_I", tb, tf, float(np.nanmax(np.abs(of["I"] - ob))))

    # Cross-method streaming sharing on paul15
    def famB_indep():
        _, a = aucell(X, gene_sets, seed=21, n_jobs=1)
        s = ssgsea(X_gxc, gene_sets, normalize=True).T
        j = jasmine(X_gxc, gene_sets, method="oddsratio")["scores"].T
        return a, s, j

    def famB_stream():
        sess = sclazy.Session(X)
        return sess.run_rank_family(gene_sets, seed=21, sample_chunk=256, n_jobs=1)

    t_ind, _ = time_and_mem(famB_indep, repeats=3)
    t_str, _ = time_and_mem(famB_stream, repeats=3)
    mem_red = 100.0 * (1.0 - t_str["peak_mib"] / t_ind["peak_mib"])
    print(f"  paul15 FamB streaming: {t_ind['median_s']:.3f}s ({t_ind['peak_mib']:.0f}MiB) -> {t_str['median_s']:.3f}s ({t_str['peak_mib']:.0f}MiB) [{t_ind['median_s']/t_str['median_s']:.2f}x, mem -{mem_red:.1f}%]")

    return {
        "n_cells": n_cells,
        "n_genes": n_genes,
        "nonzero_fraction": nnz_frac,
        "single_method": single,
        "FamilyB_streaming": {
            "independent": t_ind,
            "streaming": t_str,
            "speedup": t_ind["median_s"] / t_str["median_s"],
            "mem_reduction_pct": mem_red,
        },
    }


def run_geneset_ladder(adata) -> list[dict]:
    print("\n[2/4] Gene-set count scaling ladder (10 -> 50 -> 200 -> 500 sets on pbmc3k)...")
    X = np.asarray(adata.X, dtype=np.float64)
    X_gxc = np.ascontiguousarray(X.T)
    rng = np.random.RandomState(99)
    valid = np.flatnonzero((X.mean(axis=0) > 0) & (X.var(axis=0, ddof=1) > 0))
    all_sets = [
        sorted(rng.choice(valid, size=int(rng.randint(15, 80)), replace=False).tolist())
        for _ in range(500)
    ]
    all_names = [[adata.var_names[i] for i in gs] for gs in all_sets]

    from addmodulescorefast import add_module_score
    from aucellfast import aucell

    rows = []
    for k in [10, 50, 200, 500]:
        sets_k = all_sets[:k]
        names_k = all_names[:k]

        def run_scanpy_k():
            ad_tmp = adata.copy()
            for j, gs in enumerate(names_k):
                sc.tl.score_genes(ad_tmp, gene_list=gs, ctrl_size=50, n_bins=24, score_name=f"s_{j}", random_state=1)
            return None

        reps_base = 2 if k <= 50 else 1
        t_sc, _ = time_and_mem(run_scanpy_k, repeats=reps_base)
        t_ams, _ = time_and_mem(lambda: add_module_score(X, sets_k, nbin=24, ctrl=50, seed=1), repeats=3)

        t_auc_n, _ = time_and_mem(lambda: naive_aucell(X, sets_k, seed=21), repeats=1)
        t_auc_f, _ = time_and_mem(lambda: aucell(X, sets_k, seed=21, n_jobs=1), repeats=3)

        t_jas_n, _ = time_and_mem(lambda: jasmine_reference(X_gxc, sets_k, method="oddsratio"), repeats=1)
        t_jas_f, _ = time_and_mem(lambda: jasmine(X_gxc, sets_k, method="oddsratio"), repeats=3)

        row = {
            "n_sets": k,
            "scanpy_s": t_sc["median_s"],
            "sclazy_ams_s": t_ams["median_s"],
            "ams_vs_scanpy_speedup": t_sc["median_s"] / t_ams["median_s"],
            "naive_aucell_s": t_auc_n["median_s"],
            "sclazy_aucell_s": t_auc_f["median_s"],
            "aucell_speedup": t_auc_n["median_s"] / t_auc_f["median_s"],
            "naive_jasmine_s": t_jas_n["median_s"],
            "sclazy_jasmine_s": t_jas_f["median_s"],
            "jasmine_speedup": t_jas_n["median_s"] / t_jas_f["median_s"],
        }
        rows.append(row)
        print(
            f"  k={k:3d} sets | AMS vs Scanpy: {row['scanpy_s']:.2f}s -> {row['sclazy_ams_s']:.3f}s ({row['ams_vs_scanpy_speedup']:.1f}x) | "
            f"AUCell: {row['naive_aucell_s']:.2f}s -> {row['sclazy_aucell_s']:.3f}s ({row['aucell_speedup']:.1f}x) | "
            f"JASMINE: {row['naive_jasmine_s']:.2f}s -> {row['sclazy_jasmine_s']:.3f}s ({row['jasmine_speedup']:.1f}x)"
        )
    return rows


def run_thread_scaling() -> list[dict]:
    print("\n[3/4] Multi-thread scaling (1 / 2 / 4 / 8 threads on 10,000 cells x 2,000 genes, 50 sets)...")
    worker_code = r"""
import json, os, sys, time
import numpy as np
import scanpy as sc
from scipy import sparse

threads = int(sys.argv[1])
import sclazy
from aucellfast import aucell

adata = sc.datasets.pbmc3k()
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000)
adata = adata[:, adata.var["highly_variable"]].copy()
X0 = adata.X.toarray().astype(np.float64) if sparse.issparse(adata.X) else np.asarray(adata.X, dtype=np.float64)

rng = np.random.RandomState(21)
sel = rng.choice(X0.shape[0], size=10000, replace=True)
X = X0[sel].copy()
nz = X > 0
X[nz] += rng.uniform(0, 1e-4, size=int(nz.sum()))
valid = np.flatnonzero((X.mean(axis=0) > 0) & (X.var(axis=0, ddof=1) > 0))
gene_sets = [sorted(rng.choice(valid, size=int(rng.randint(15, 80)), replace=False).tolist()) for _ in range(50)]

# Warm up numba once
_ = aucell(X[:64], gene_sets[:2], seed=21, n_jobs=threads)

ts_auc = []
for _ in range(3):
    t0 = time.perf_counter()
    _ = aucell(X, gene_sets, seed=21, n_jobs=threads)
    ts_auc.append(time.perf_counter() - t0)

ts_stream = []
for _ in range(3):
    t0 = time.perf_counter()
    sess = sclazy.Session(X)
    _ = sess.run_rank_family(gene_sets, seed=21, sample_chunk=256, n_jobs=threads)
    ts_stream.append(time.perf_counter() - t0)

print(json.dumps({
    "threads": threads,
    "aucell_median_s": float(np.median(ts_auc)),
    "stream_rank_median_s": float(np.median(ts_stream)),
}))
"""
    results = []
    base_auc = None
    base_str = None
    for th in [1, 2, 4, 8]:
        env = os.environ.copy()
        env["PYTHONUTF8"] = "0"
        env["OMP_NUM_THREADS"] = str(th)
        env["OPENBLAS_NUM_THREADS"] = str(th)
        env["MKL_NUM_THREADS"] = str(th)
        env["NUMBA_NUM_THREADS"] = str(th)
        env["AUCELLFAST_NUM_THREADS"] = str(th)
        proc = subprocess.run([sys.executable, "-c", worker_code, str(th)], env=env, capture_output=True, text=True, check=True)
        rec = json.loads(proc.stdout.strip().splitlines()[-1])
        if base_auc is None:
            base_auc = rec["aucell_median_s"]
            base_str = rec["stream_rank_median_s"]
        rec["aucell_speedup_vs_1t"] = base_auc / rec["aucell_median_s"]
        rec["stream_speedup_vs_1t"] = base_str / rec["stream_rank_median_s"]
        results.append(rec)
        print(
            f"  threads={th} | AUCell: {rec['aucell_median_s']:.3f}s ({rec['aucell_speedup_vs_1t']:.2f}x) | "
            f"StreamRankFamily: {rec['stream_rank_median_s']:.3f}s ({rec['stream_speedup_vs_1t']:.2f}x)"
        )
    return results


def run_downstream_concordance(adata) -> dict:
    print("\n[4/4] End-to-end downstream biological concordance on pbmc3k...")
    X = np.asarray(adata.X, dtype=np.float64)
    X_gxc = np.ascontiguousarray(X.T)
    rng = np.random.RandomState(21)
    valid = np.flatnonzero((X.mean(axis=0) > 0) & (X.var(axis=0, ddof=1) > 0))
    gene_sets = [
        sorted(rng.choice(valid, size=int(rng.randint(15, 80)), replace=False).tolist())
        for _ in range(50)
    ]
    knn_idx, knn_w = build_knn_graph(X, k=20, seed=21)
    graph = SharedCellGraph.from_neighbors(knn_idx, knn_w)

    from aucellfast import aucell
    from gsvafast import zscore
    from singscorefast.score import _score_matrix, rank_genes

    # 1. Per-cell Spearman correlation for AUCell, JASMINE, singscore, GSVA z-score, VAM
    ref_auc = naive_aucell(X, gene_sets, seed=21)
    _, fast_auc = aucell(X, gene_sets, seed=21, n_jobs=1)
    ref_jas = jasmine_reference(X_gxc, gene_sets, method="oddsratio")["scores"].T
    fast_jas = jasmine(X_gxc, gene_sets, method="oddsratio")["scores"].T
    ref_z = naive_gsva_zscore(X_gxc, gene_sets)
    fast_z = zscore(X_gxc, gene_sets).T
    ref_vam = naive_vam_full(X, gene_sets, seed=21)
    fast_vam = vam_full(X, gene_sets, gamma=True, seed=21)["cdf"]

    def min_cell_spearman(A, B):
        rs = [spearmanr(A[i], B[i]).statistic for i in range(A.shape[0])]
        return float(np.nanmin(rs)), float(np.nanmedian(rs))

    # 2. Top-50 and Top-100 spatial/manifold gene ranking Jaccard (Hotspot & Moran's I on 500 genes)
    X_sub = X[:, :500]
    _, ref_hs_c = hotspot_reference(X_sub, knn_idx, knn_w)
    fast_hs_c = graph.hotspot_autocorrelation(X_sub)["C"]
    ref_mi = morans_i_reference(X_sub, knn_idx, knn_w)
    fast_mi = graph.morans_i(X_sub)["I"]

    def topk_jaccard(a, b, k):
        sa = set(np.argsort(-np.nan_to_num(a, nan=-np.inf))[:k].tolist())
        sb = set(np.argsort(-np.nan_to_num(b, nan=-np.inf))[:k].tolist())
        return float(len(sa & sb) / len(sa | sb))

    # 3. Downstream clustering ARI on score matrices (Leiden on AUCell+JASMINE+zscore)
    def leiden_labels(mat):
        ad_s = sc.AnnData(X=mat.astype(np.float32))
        sc.pp.neighbors(ad_s, use_rep="X", n_neighbors=15, random_state=21)
        sc.tl.leiden(ad_s, resolution=0.5, random_state=21, flavor="igraph", n_iterations=2)
        return ad_s.obs["leiden"].to_numpy()

    ref_concat = np.hstack([ref_auc, ref_jas, ref_z])
    fast_concat = np.hstack([fast_auc, fast_jas, fast_z])
    try:
        ari_leiden = float(adjusted_rand_score(leiden_labels(ref_concat), leiden_labels(fast_concat)))
    except Exception:
        from sklearn.cluster import KMeans
        l1 = KMeans(n_clusters=8, random_state=21, n_init=10).fit_predict(ref_concat)
        l2 = KMeans(n_clusters=8, random_state=21, n_init=10).fit_predict(fast_concat)
        ari_leiden = float(adjusted_rand_score(l1, l2))

    conc = {
        "AUCell_cell_spearman_min_med": min_cell_spearman(ref_auc, fast_auc),
        "JASMINE_cell_spearman_min_med": min_cell_spearman(ref_jas, fast_jas),
        "GSVA_zscore_cell_spearman_min_med": min_cell_spearman(ref_z, fast_z),
        "VAM_full_cell_spearman_min_med": min_cell_spearman(ref_vam, fast_vam),
        "Hotspot_gene_spearman": float(spearmanr(ref_hs_c, fast_hs_c, nan_policy="omit").statistic),
        "Hotspot_top50_jaccard": topk_jaccard(ref_hs_c, fast_hs_c, 50),
        "Hotspot_top100_jaccard": topk_jaccard(ref_hs_c, fast_hs_c, 100),
        "MoransI_gene_spearman": float(spearmanr(ref_mi, fast_mi, nan_policy="omit").statistic),
        "MoransI_top50_jaccard": topk_jaccard(ref_mi, fast_mi, 50),
        "MoransI_top100_jaccard": topk_jaccard(ref_mi, fast_mi, 100),
        "Downstream_clustering_ARI": ari_leiden,
    }
    print("  Downstream concordance:", json.dumps(conc, indent=2))
    return conc


def main():
    adata_pbmc = load_pbmc3k(n_genes=2000)
    out = {
        "paul15_second_dataset": run_dataset_paul15(),
        "geneset_count_ladder": run_geneset_ladder(adata_pbmc),
        "multithread_scaling_10k": run_thread_scaling(),
        "downstream_concordance": run_downstream_concordance(adata_pbmc),
    }
    out_path = Path(__file__).resolve().parent / "sclazy_extended_results.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved extended benchmark results to {out_path}")


if __name__ == "__main__":
    main()
