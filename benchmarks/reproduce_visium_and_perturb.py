"""Track C application & external perturbation ground-truth benchmarks for scLazy v1.0.

1. Spatial Transcriptomics (10x Visium V1_Human_Lymph_Node, 4,035 in-tissue spots):
   - Builds symmetric zero-diagonal hexagonal spatial graph W from physical spot coordinates.
   - Attaches W once to sclazy.Session and runs Moran's I + Hotspot (all filtered genes) +
     VISION consistency (50 Hallmark AUCell scores) on the exact same spatial graph.
   - Verifies exact numerical equivalence vs independent references, evaluates against B=100
     within-slice spatial coordinate permutations, and inspects canonical lymph-node markers.

2. External Real Perturb-seq Ground Truth for scTenifoldKnk (Papalexi et al. arrayed ETP, 8,984 cells):
   - Strict zero-leakage WT network built SOLELY from control cells (n = 2,009) using top 1,000
     control HVGs + 8 detectable CRISPR targets (IRF1, IFNGR1, STAT2, IRF7, ETV7, ATF2, CAV1, CD274).
   - Evaluates ALL 8 targets transparently against held-out experimental KO vs control DEGs
     (covariate-adjusted OLS controlling log1p(ncounts)+mito+ribo AND unadjusted Wilcoxon),
     comparing scTenifoldKnk against WT co-expression |r|, WT mean-expression, and
     expression-decile-matched random baselines.
"""

from __future__ import annotations

import json
import os
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse, stats
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.neighbors import NearestNeighbors

import sclazy
from reproduce_real_world import get_real_hallmark_sets
from sclazy.graph_stats import (
    SharedCellGraph,
    hotspot_reference,
    morans_i_reference,
    weights_from_distances,
)
from sctenifoldknkfast import sc_tenifold_knk_many
from visionfast.geary import geary_reference

ROOT = Path(__file__).resolve().parents[1]
BENCH_DIR = Path(__file__).resolve().parent


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=np.float64)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1, dtype=np.float64)
    out = np.empty_like(p)
    out[order] = np.minimum(np.minimum.accumulate(ranked[::-1])[::-1], 1.0)
    return out


def run_visium_spatial_benchmark() -> dict:
    print("[1/2] Running Visium V1_Human_Lymph_Node spatial Moran's I + Hotspot + VISION...")
    vis_dir = ROOT / "data" / "visium_lymph_node"
    adata = sc.read_10x_h5(vis_dir / "filtered_feature_bc_matrix.h5")
    adata.var_names_make_unique()

    pos = pd.read_csv(
        vis_dir / "spatial" / "tissue_positions_list.csv",
        header=None,
        names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"],
    ).set_index("barcode")
    coords_df = pos.loc[adata.obs_names]
    adata.obsm["spatial"] = coords_df[["pxl_col", "pxl_row"]].to_numpy(dtype=np.float64)
    adata.obs["array_row"] = coords_df["array_row"].to_numpy()
    adata.obs["array_col"] = coords_df["array_col"].to_numpy()

    sc.pp.filter_genes(adata, min_cells=10)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.X = adata.X.tocsr().astype(np.float64)
    n_spots, n_genes = adata.shape
    print(f"  Visium preprocessed: {n_spots} spots x {n_genes} filtered genes (nnz={adata.X.nnz})")

    # Build 6-NN hexagonal spatial adjacency graph (no self-loops, symmetric)
    coords = adata.obsm["spatial"]
    nn = NearestNeighbors(n_neighbors=7, metric="euclidean").fit(coords)
    dists, idxs = nn.kneighbors(coords)
    # Drop self (col 0)
    nbr_idx = idxs[:, 1:]
    nbr_dist = dists[:, 1:]
    sigma = float(np.median(nbr_dist))
    nbr_w = np.exp(-0.5 * (nbr_dist / sigma) ** 2)
    rows = np.repeat(np.arange(n_spots), 6)
    cols = nbr_idx.ravel()
    vals = nbr_w.ravel()
    w_dir = sparse.csr_matrix((vals, (rows, cols)), shape=(n_spots, n_spots))
    W = 0.5 * (w_dir + w_dir.T)
    W.setdiag(0.0)
    W.eliminate_zeros()

    _, set_names, idx_sets, _ = get_real_hallmark_sets(list(adata.var_names), min_genes=5)

    sess = sclazy.Session(adata)
    t0 = time.perf_counter()
    sess.set_graph(sparse_matrix=W)
    t_graph = time.perf_counter() - t0

    t1 = time.perf_counter()
    moran_res = sess.morans_i(block_size=512)
    t_moran = time.perf_counter() - t1

    t2 = time.perf_counter()
    hs_res = sess.hotspot(block_size=512)
    t_hotspot = time.perf_counter() - t2

    t3 = time.perf_counter()
    auc_scores = sess.run_rank_family(idx_sets, seed=21, sample_chunk=256, n_jobs=1)["aucell"]
    vis_scores = sess.vision_consistency(auc_scores, rank_scores=True)
    t_vision = time.perf_counter() - t3

    # Exactness vs independent references on a 150-gene subset + all 50 Hallmark signatures
    # Pack symmetric CSR W into fixed-width (n_spots, max_deg) arrays with zero-weight self-padding
    max_deg = int(np.max(np.diff(W.indptr)))
    pad_idx = np.repeat(np.arange(n_spots)[:, None], max_deg, axis=1)
    pad_w = np.zeros((n_spots, max_deg), dtype=np.float64)
    for row_i in range(n_spots):
        s_p, e_p = W.indptr[row_i], W.indptr[row_i + 1]
        k_i = e_p - s_p
        pad_idx[row_i, :k_i] = W.indices[s_p:e_p]
        pad_w[row_i, :k_i] = W.data[s_p:e_p]

    sample_idx = np.linspace(0, n_genes - 1, 150, dtype=int)
    x_sub = adata.X[:, sample_idx].toarray().astype(np.float64)
    ref_m_I = morans_i_reference(x_sub, pad_idx, pad_w)
    _, ref_h_C = hotspot_reference(x_sub, pad_idx, pad_w)
    ref_v = 1.0 - geary_reference(auc_scores, pad_idx, pad_w, rank_scores=True)

    err_moran_i = float(np.nanmax(np.abs(moran_res["I"][sample_idx] - ref_m_I)))
    err_hs_c = float(np.nanmax(np.abs(hs_res["C"][sample_idx] - ref_h_C)))
    err_vis = float(np.nanmax(np.abs(vis_scores - ref_v)))

    # Within-slice spatial coordinate permutation null (B = 100 permutations across markers + 200 random genes + 50 Hallmark)
    markers = ["BCL6", "MS4A1", "CR2", "CXCL13", "FDCSP", "CD3D", "CCL19", "CCL21", "CCR7", "MZB1", "JCHAIN", "IGHG1"]
    marker_idx = [int(np.where(adata.var_names == m)[0][0]) for m in markers if m in adata.var_names]
    marker_names = [m for m in markers if m in adata.var_names]
    x_markers = adata.X[:, marker_idx].toarray().astype(np.float64)
    rng = np.random.default_rng(42)
    rand200 = rng.choice(n_genes, size=200, replace=False)
    x_perm_genes = np.hstack([x_markers, adata.X[:, rand200].toarray().astype(np.float64)])

    B = 100
    null_m_genes = np.empty((B, x_perm_genes.shape[1]), dtype=np.float64)
    null_h_genes = np.empty((B, x_perm_genes.shape[1]), dtype=np.float64)
    null_vis = np.empty((B, len(set_names)), dtype=np.float64)
    base_graph = sess._require_graph()
    # Permuting rows identically permutes spot spatial coordinates wrt fixed spatial graph
    for b in range(B):
        perm = rng.permutation(n_spots)
        null_m_genes[b] = base_graph.morans_i(x_perm_genes[perm], block_size=256)["I"]
        null_h_genes[b] = base_graph.hotspot_autocorrelation(x_perm_genes[perm], block_size=256)["Z"]
        null_vis[b] = base_graph.vision_consistency(auc_scores[perm], rank_scores=True)

    # Marker table
    marker_rows = []
    for k, m in enumerate(marker_names):
        g_idx = marker_idx[k]
        p_emp_m = float((1 + np.sum(null_m_genes[:, k] >= moran_res["I"][g_idx])) / (B + 1))
        p_emp_h = float((1 + np.sum(null_h_genes[:, k] >= hs_res["Z"][g_idx])) / (B + 1))
        marker_rows.append({
            "gene": m,
            "morans_I": float(moran_res["I"][g_idx]),
            "morans_z": float(moran_res["z_score"][g_idx]),
            "hotspot_C": float(hs_res["C"][g_idx]),
            "hotspot_Z": float(hs_res["Z"][g_idx]),
            "perm_p_moran": p_emp_m,
            "perm_p_hotspot": p_emp_h,
        })

    # Top genes by Moran's I & Hotspot Z
    top_m_idx = np.argsort(moran_res["I"])[::-1][:15]
    top_h_idx = np.argsort(hs_res["Z"])[::-1][:15]
    top_vis_idx = np.argsort(vis_scores)[::-1][:10]

    n_sig_moran = int(np.sum(bh_fdr(moran_res["p_value"]) < 0.05))
    n_sig_hs = int(np.sum(bh_fdr(hs_res["p_value"]) < 0.05))
    vis_perm_p = np.array([(1 + np.sum(null_vis[:, j] >= vis_scores[j])) / (B + 1) for j in range(len(set_names))])

    res = {
        "n_spots": int(n_spots),
        "n_genes": int(n_genes),
        "n_edges_directed": int(W.nnz),
        "n_hallmark_sets": len(set_names),
        "timings_s": {
            "graph_build_and_stats": float(t_graph),
            "morans_i_all_genes": float(t_moran),
            "hotspot_all_genes": float(t_hotspot),
            "hallmark_aucell_plus_vision": float(t_vision),
        },
        "exactness_vs_reference": {
            "morans_I_max_abs_err": err_moran_i,
            "hotspot_C_max_abs_err": err_hs_c,
            "vision_consistency_max_abs_err": err_vis,
        },
        "spatial_summary": {
            "morans_I_fdr05_count": n_sig_moran,
            "hotspot_fdr05_count": n_sig_hs,
            "rand200_null_moran_I_q99": float(np.quantile(null_m_genes[:, len(marker_names):], 0.99)),
            "rand200_null_hotspot_Z_q99": float(np.quantile(null_h_genes[:, len(marker_names):], 0.99)),
            "vision_hallmark_median": float(np.median(vis_scores)),
            "vision_null_q99": float(np.quantile(null_vis, 0.99)),
            "vision_hallmark_perm_sig_count": int(np.sum(bh_fdr(vis_perm_p) < 0.05)),
        },
        "lymph_node_markers": marker_rows,
        "top15_morans_i_genes": [
            {"gene": str(adata.var_names[i]), "I": float(moran_res["I"][i]), "z": float(moran_res["z_score"][i])}
            for i in top_m_idx
        ],
        "top15_hotspot_Z_genes": [
            {"gene": str(adata.var_names[i]), "C": float(hs_res["C"][i]), "Z": float(hs_res["Z"][i])}
            for i in top_h_idx
        ],
        "top10_vision_hallmarks": [
            {"pathway": str(set_names[j]), "consistency": float(vis_scores[j]), "perm_p": float(vis_perm_p[j])}
            for j in top_vis_idx
        ],
        "session_stats": {k: int(v) if isinstance(v, (int, np.integer)) else v for k, v in sess.stats.items()},
    }
    print(
        f"  Visium done: Moran FDR<0.05={n_sig_moran}/{n_genes}, Hotspot FDR<0.05={n_sig_hs}/{n_genes}, "
        f"VISION median={res['spatial_summary']['vision_hallmark_median']:.4f} (null q99={res['spatial_summary']['vision_null_q99']:.4f})"
    )
    print(f"  Exactness vs reference: Moran_I={err_moran_i:.2e}, Hotspot_C={err_hs_c:.2e}, VISION={err_vis:.2e}")
    return res


def eval_ranking(scores: np.ndarray, labels: np.ndarray, expr_mean: np.ndarray, rng: np.random.Generator) -> dict:
    pos_rate = float(np.mean(labels))
    if labels.sum() == 0 or labels.sum() == len(labels):
        return {"n_pos": int(labels.sum()), "pos_rate": pos_rate, "auprc": float("nan"), "auroc": float("nan")}
    auprc = float(average_precision_score(labels, scores))
    auroc = float(roc_auc_score(labels, scores))
    # Recall@100 and Odds Ratio in Top-100
    k = min(100, len(scores) // 2)
    top_mask = np.zeros(len(scores), dtype=bool)
    top_mask[np.argsort(scores)[::-1][:k]] = True
    tp = int(np.sum(labels[top_mask]))
    fp = k - tp
    fn = int(np.sum(labels[~top_mask]))
    tn = int(len(scores) - k - fn)
    odds_ratio = float(((tp + 0.5) * (tn + 0.5)) / ((fp + 0.5) * (fn + 0.5)))
    recall_k = float(tp / labels.sum())

    # Expression-decile matched random baseline (B = 200)
    deciles = pd.qcut(expr_mean, q=10, labels=False, duplicates="drop")
    null_auprcs = []
    for _ in range(200):
        shuf_scores = np.empty_like(scores)
        for d in np.unique(deciles):
            idx_d = np.flatnonzero(deciles == d)
            shuf_scores[idx_d] = rng.permutation(scores[idx_d])
        null_auprcs.append(float(average_precision_score(labels, shuf_scores)))

    return {
        "n_pos": int(labels.sum()),
        "pos_rate": pos_rate,
        "auprc": auprc,
        "delta_auprc_vs_prevalence": float(auprc - pos_rate),
        "auroc": auroc,
        "top100_tp": tp,
        "top100_recall": recall_k,
        "top100_odds_ratio": odds_ratio,
        "expr_matched_null_auprc_mean": float(np.mean(null_auprcs)),
        "expr_matched_null_auprc_sd": float(np.std(null_auprcs)),
        "perm_p_vs_expr_matched": float((1 + np.sum(np.asarray(null_auprcs) >= auprc)) / 201),
    }


def run_papalexi_perturb_benchmark() -> dict:
    print("\n[2/2] Running Papalexi Perturb-seq external KO validation (strict control-only WT GRN)...")
    p_ad = ad.read_h5ad(ROOT / "data" / "perturb_papalexi" / "papalexi_arrayed_rna.h5ad")
    if sparse.issparse(p_ad.X):
        p_ad.X = p_ad.X.tocsr()

    # All 8 detectable targets (MARCH8 det=0.006, IFNGR2 n=4 cells; excluded cleanly with note)
    target_pairs = [
        ("IRF1", "IRF1"),
        ("IFNGR1", "IFNGR1"),
        ("STAT2", "STAT2"),
        ("IRF7", "IRF7"),
        ("ETV7", "ETV7"),
        ("ATF2", "ATF2"),
        ("CAV1", "CAV1"),
        ("CD274", "PDL1"),
    ]
    all_target_genes = [g for g, _ in target_pairs]

    # Strict zero-leakage: select HVGs SOLELY on control cells
    ctrl_raw = p_ad[p_ad.obs["perturbation"] == "control"].copy()
    ctrl_norm = ctrl_raw.copy()
    sc.pp.normalize_total(ctrl_norm, target_sum=1e4)
    sc.pp.log1p(ctrl_norm)
    X_ctrl_log = ctrl_norm.X.toarray().astype(np.float64) if sparse.issparse(ctrl_norm.X) else np.asarray(ctrl_norm.X, dtype=np.float64)
    det_ctrl = (X_ctrl_log > 0).mean(axis=0)
    sc.pp.highly_variable_genes(ctrl_norm, n_top_genes=1000, flavor="seurat")
    hvg_mask = ctrl_norm.var["highly_variable"].to_numpy()
    panel_set = set(np.asarray(ctrl_norm.var_names)[hvg_mask].tolist()) | set(all_target_genes)
    panel_genes = [g for g in ctrl_norm.var_names if g in panel_set]
    panel_idx_full = [int(np.where(p_ad.var_names == g)[0][0]) for g in panel_genes]

    # Build strict control-only raw count matrix (genes x cells) for scTenifoldKnk
    X_ctrl_counts_gxc = (
        ctrl_raw[:, panel_genes].X.toarray().astype(np.float64).T
        if sparse.issparse(ctrl_raw.X)
        else np.asarray(ctrl_raw[:, panel_genes].X, dtype=np.float64).T
    )
    print(f"  Control-only WT GRN matrix: {X_ctrl_counts_gxc.shape[0]} genes x {X_ctrl_counts_gxc.shape[1]} control cells")

    t0 = time.perf_counter()
    knk_results = sc_tenifold_knk_many(
        X_ctrl_counts_gxc,
        all_target_genes,
        gene_names=np.asarray(panel_genes, dtype=object),
        qc=False,
        nc_n_net=10,
        nc_n_cells=500,
        nc_n_comp=3,
        pcnet_backend="secular",
        seed=21,
        scores_only=True,
    )
    t_knk_s = time.perf_counter() - t0
    print(f"  sc_tenifold_knk_many (8 KOs, secular) finished in {t_knk_s:.2f}s")

    # Control normalized log1p matrix on panel genes for Co-expression & Mean-expression baselines
    ctrl_panel_log = X_ctrl_log[:, panel_idx_full]
    ctrl_panel_mean = ctrl_panel_log.mean(axis=0)

    # Full-data log1p normalization on panel genes for held-out experimental DE evaluation
    p_panel = p_ad[:, panel_genes].copy()
    sc.pp.normalize_total(p_panel, target_sum=1e4)
    sc.pp.log1p(p_panel)
    X_panel_log = p_panel.X.toarray().astype(np.float64) if sparse.issparse(p_panel.X) else np.asarray(p_panel.X, dtype=np.float64)
    ctrl_mask = (p_panel.obs["perturbation"] == "control").to_numpy()
    ctrl_idx = np.flatnonzero(ctrl_mask)

    rng = np.random.default_rng(21)
    per_target = {}
    for (gene_name, obs_pert), knk_res in zip(target_pairs, knk_results):
        ko_idx = np.flatnonzero((p_panel.obs["perturbation"] == obs_pert).to_numpy())
        idx = np.concatenate([ctrl_idx, ko_idx])
        y = X_panel_log[idx]
        is_ko = np.concatenate([np.zeros(len(ctrl_idx)), np.ones(len(ko_idx))])

        # 1. Covariate-adjusted OLS DE (controlling log1p(ncounts), percent_mito, percent_ribo)
        Z = np.column_stack([
            np.ones(len(idx)),
            is_ko,
            np.log1p(p_panel.obs["ncounts"].to_numpy()[idx]),
            p_panel.obs["percent_mito"].to_numpy()[idx],
            p_panel.obs["percent_ribo"].to_numpy()[idx],
        ])
        beta, _, _, _ = np.linalg.lstsq(Z, y, rcond=None)
        resid = y - Z @ beta
        df_res = len(idx) - Z.shape[1]
        s2 = np.sum(resid ** 2, axis=0) / df_res
        cov_11 = np.linalg.inv(Z.T @ Z)[1, 1]
        se = np.sqrt(np.maximum(s2 * cov_11, 1e-12))
        t_stat = beta[1] / se
        pvals_ols = 2.0 * stats.t.sf(np.abs(t_stat), df=df_res)
        fdr_ols = bh_fdr(pvals_ols)

        # 2. Unadjusted Scanpy Wilcoxon DE
        sub_ad = p_panel[idx].copy()
        sc.tl.rank_genes_groups(
            sub_ad, groupby="perturbation", groups=[obs_pert], reference="control", method="wilcoxon", key_added="de"
        )
        de_df = sc.get.rank_genes_groups_df(sub_ad, group=obs_pert, key="de").set_index("names").loc[panel_genes]
        wilcox_fdr = de_df["pvals_adj"].to_numpy(dtype=np.float64)
        wilcox_lfc = de_df["logfoldchanges"].to_numpy(dtype=np.float64)

        # Map scTenifoldKnk regulation score cleanly onto panel_genes order
        reg = knk_res.regulation
        reg_df = pd.DataFrame({
            "gene": list(map(str, reg.gene)),
            "z": reg.z,
            "distance": reg.distance,
            "fc": reg.fc,
        }).set_index("gene").loc[panel_genes]
        knk_z = reg_df["z"].to_numpy(dtype=np.float64)
        knk_dist = reg_df["distance"].to_numpy(dtype=np.float64)

        # Co-expression baseline in control cells: |corr(g, target)|
        t_col = panel_genes.index(gene_name)
        t_vec = ctrl_panel_log[:, t_col]
        t_c = t_vec - t_vec.mean()
        t_sd = np.sqrt(np.sum(t_c ** 2))
        g_c = ctrl_panel_log - ctrl_panel_mean[None, :]
        g_sd = np.sqrt(np.sum(g_c ** 2, axis=0))
        coexpr = np.abs(np.divide(g_c.T @ t_c, np.maximum(g_sd * t_sd, 1e-12)))

        # Exclude knocked-out target gene itself from all evaluations!
        eval_mask = np.array([g != gene_name for g in panel_genes], dtype=bool)
        eval_genes = [g for g, ok in zip(panel_genes, eval_mask) if ok]

        s_knk = knk_z[eval_mask]
        s_coexpr = coexpr[eval_mask]
        s_mean = ctrl_panel_mean[eval_mask]

        # Primary label: Covariate-adjusted Top-100 DEGs by |t_stat| (fixed positive count = 100, uniform across targets!)
        # Plus FDR < 0.05 & |beta| > 0.15 biological DEG label, and Wilcoxon Top-100
        abs_t = np.abs(t_stat[eval_mask])
        top100_ols_thresh = np.partition(abs_t, -100)[-100]
        lbl_top100_ols = (abs_t >= top100_ols_thresh).astype(int)

        lbl_fdr_ols = ((fdr_ols[eval_mask] < 0.05) & (np.abs(beta[1, eval_mask]) > 0.15)).astype(int)

        abs_w_score = np.abs(de_df["scores"].to_numpy(dtype=np.float64)[eval_mask])
        top100_w_thresh = np.partition(abs_w_score, -100)[-100]
        lbl_top100_wilcox = (abs_w_score >= top100_w_thresh).astype(int)

        knk_top100_ols = eval_ranking(s_knk, lbl_top100_ols, s_mean, rng)
        coexpr_top100_ols = eval_ranking(s_coexpr, lbl_top100_ols, s_mean, rng)
        mean_top100_ols = eval_ranking(s_mean, lbl_top100_ols, s_mean, rng)

        knk_fdr_ols = eval_ranking(s_knk, lbl_fdr_ols, s_mean, rng)
        coexpr_fdr_ols = eval_ranking(s_coexpr, lbl_fdr_ols, s_mean, rng)

        knk_top100_w = eval_ranking(s_knk, lbl_top100_wilcox, s_mean, rng)
        coexpr_top100_w = eval_ranking(s_coexpr, lbl_top100_wilcox, s_mean, rng)

        rho_knk_t = float(stats.spearmanr(s_knk, abs_t).statistic)
        rho_coexpr_t = float(stats.spearmanr(s_coexpr, abs_t).statistic)
        rho_mean_t = float(stats.spearmanr(s_mean, abs_t).statistic)

        # Top-10 scTenifoldKnk predicted genes & how many are FDR<0.05 DEGs
        top10_knk_idx = np.argsort(s_knk)[::-1][:10]
        top10_knk_genes = [eval_genes[i] for i in top10_knk_idx]
        top10_ols_fdrs = [float(fdr_ols[eval_mask][i]) for i in top10_knk_idx]

        per_target[gene_name] = {
            "n_ko_cells": int(len(ko_idx)),
            "n_ols_fdr05_genes": int(np.sum(fdr_ols[eval_mask] < 0.05)),
            "n_ols_fdr05_beta015_genes": int(lbl_fdr_ols.sum()),
            "n_wilcox_fdr05_lfc025_genes": int(np.sum((wilcox_fdr[eval_mask] < 0.05) & (np.abs(wilcox_lfc[eval_mask]) > 0.25))),
            "ols_top100": {
                "scTenifoldKnk": knk_top100_ols,
                "wt_coexpression": coexpr_top100_ols,
                "wt_mean_expr": mean_top100_ols,
            },
            "ols_fdr05_beta015": {
                "scTenifoldKnk": knk_fdr_ols,
                "wt_coexpression": coexpr_fdr_ols,
            },
            "wilcox_top100": {
                "scTenifoldKnk": knk_top100_w,
                "wt_coexpression": coexpr_top100_w,
            },
            "spearman_vs_ols_abs_t": {
                "scTenifoldKnk": rho_knk_t,
                "wt_coexpression": rho_coexpr_t,
                "wt_mean_expr": rho_mean_t,
            },
            "top10_knk_predicted_genes": top10_knk_genes,
            "top10_knk_ols_fdrs": top10_ols_fdrs,
        }
        print(
            f"  [{gene_name:6s}] n_ko={len(ko_idx):4d} | OLS_FDR05={per_target[gene_name]['n_ols_fdr05_genes']:3d} | "
            f"Top100-OLS AUPRC: Knk={knk_top100_ols['auprc']:.4f} (OR={knk_top100_ols['top100_odds_ratio']:.2f}, p={knk_top100_ols['perm_p_vs_expr_matched']:.3f}) "
            f"vs Coexpr={coexpr_top100_ols['auprc']:.4f} vs Mean={mean_top100_ols['auprc']:.4f}"
        )

    # Aggregate summary across all 8 targets (median and mean, zero cherry-picking)
    knk_auprcs = [v["ols_top100"]["scTenifoldKnk"]["auprc"] for v in per_target.values()]
    co_auprcs = [v["ols_top100"]["wt_coexpression"]["auprc"] for v in per_target.values()]
    mean_auprcs = [v["ols_top100"]["wt_mean_expr"]["auprc"] for v in per_target.values()]

    return {
        "n_control_cells": int(len(ctrl_idx)),
        "n_panel_genes": len(panel_genes),
        "knk_many_wall_s": float(t_knk_s),
        "excluded_low_power_targets": {"MARCH8": "det=0.006 in control", "IFNGR2": "only 4 cells"},
        "per_target": per_target,
        "summary_across_8_targets_ols_top100": {
            "median_auprc_knk": float(np.median(knk_auprcs)),
            "mean_auprc_knk": float(np.mean(knk_auprcs)),
            "median_auprc_coexpr": float(np.median(co_auprcs)),
            "mean_auprc_coexpr": float(np.mean(co_auprcs)),
            "median_auprc_wt_mean": float(np.median(mean_auprcs)),
            "mean_auprc_wt_mean": float(np.mean(mean_auprcs)),
            "targets_knk_beats_coexpr": int(sum(k > c for k, c in zip(knk_auprcs, co_auprcs))),
            "targets_knk_beats_expr_matched_null": int(
                sum(v["ols_top100"]["scTenifoldKnk"]["auprc"] > v["ols_top100"]["scTenifoldKnk"]["expr_matched_null_auprc_mean"] for v in per_target.values())
            ),
        },
    }


def main() -> None:
    out = {
        "visium_lymph_node": run_visium_spatial_benchmark(),
        "papalexi_perturb_seq": run_papalexi_perturb_benchmark(),
    }
    out_path = BENCH_DIR / "sclazy_visium_perturb_results.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
