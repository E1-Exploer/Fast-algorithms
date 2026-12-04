"""Reproducible benchmarks for:
1. Ultra-large real non-resampled cohort: 10x Genomics PBMC-68k (~68,579 real cells)
   testing blocked streaming memory bound & speed-up vs decoupler / pyucell.
2. Competitor breadth on real 10x Genomics PBMC-10k v3 (11,537 real cells):
   - scLazy (exact AUCell / JASMINE / run_rank_family) vs pyucell 0.8.0
     (approximate Mann-Whitney U) on 50 real MSigDB Hallmark pathways.
   - scLazy (VIPER / aREA) vs pyVIPER (viper-in-python 2.1.2) vs decoupler 2.1.4
     on real human CollecTRI TF regulons.
"""

from __future__ import annotations

import gc
import json
import os
import tarfile
import time
import tracemalloc
import urllib.request
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"
os.environ["AUCELLFAST_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"

import anndata as ad
import decoupler as dc
import numpy as np
import pandas as pd
import pyucell
import pyviper
import scanpy as sc
import torch
from scipy import sparse
from scipy.stats import spearmanr

torch.set_num_threads(1)

import sclazy
from reproduce_real_world import (
    fetch_real_pbmc10k,
    get_real_hallmark_sets,
    load_hallmark_cached,
)
from reproduce_sclazy import time_and_mem

ROOT = Path(__file__).resolve().parents[1]
PBMC68K_DIR = ROOT / "data" / "pbmc_68k"
COLLECTRI_PATH = ROOT / "data" / "collectri_human.tsv"
OUT_PATH = ROOT / "benchmarks" / "sclazy_scale68k_competitors.json"


def fetch_real_pbmc68k(n_top_genes: int = 2000) -> ad.AnnData:
    h5ad_cache = PBMC68K_DIR / "pbmc_68k_hvg.h5ad"
    if h5ad_cache.exists():
        return sc.read_h5ad(h5ad_cache)

    mtx_dir = PBMC68K_DIR / "filtered_matrices_mex" / "hg19"
    if not mtx_dir.exists():
        PBMC68K_DIR.mkdir(parents=True, exist_ok=True)
        tar_path = PBMC68K_DIR / "pbmc68k.tar.gz"
        if not tar_path.exists():
            url = (
                "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/"
                "fresh_68k_pbmc_donor_a/fresh_68k_pbmc_donor_a_filtered_gene_bc_matrices.tar.gz"
            )
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=300) as r, open(tar_path, "wb") as f:
                while chunk := r.read(1048576):
                    f.write(chunk)
        with tarfile.open(tar_path, "r:gz") as tf:
            tf.extractall(PBMC68K_DIR)

    adata = sc.read_10x_mtx(mtx_dir, var_names="gene_symbols", cache=False)
    adata.var_names_make_unique()
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=10)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes)
    hm = load_hallmark_cached()
    hm_genes = set(hm["target"].unique())
    keep_mask = adata.var["highly_variable"].to_numpy() | adata.var_names.isin(hm_genes)
    adata = adata[:, keep_mask].copy()
    if sparse.issparse(adata.X):
        adata.X = adata.X.tocsr().astype(np.float64)
    adata.write_h5ad(h5ad_cache)
    return adata


def load_collectri_cached() -> pd.DataFrame:
    if COLLECTRI_PATH.exists():
        return pd.read_csv(COLLECTRI_PATH, sep="\t")
    ct = dc.op.collectri(organism="human")
    COLLECTRI_PATH.parent.mkdir(parents=True, exist_ok=True)
    ct.to_csv(COLLECTRI_PATH, sep="\t", index=False)
    return ct


def bench_pbmc10k_vs_pyucell(adata_10k: ad.AnnData, hm_df: pd.DataFrame, idx_sets, str_sets, set_names) -> dict:
    print("\n[1/3] Real PBMC-10k + 50 Hallmark: scLazy (exact) vs pyucell 0.8.0 (approx Mann-Whitney U) [1 thread]...")
    from aucellfast import aucell
    from sclazy.jasmine import jasmine

    # Use float32/sparse-friendly AnnData copy matching standard Scanpy usage
    ad_sparse = adata_10k.copy()
    if not sparse.issparse(ad_sparse.X):
        ad_sparse.X = sparse.csr_matrix(ad_sparse.X, dtype=np.float64)
    X_dense = ad_sparse.X.toarray().astype(np.float64)
    X_gxc = np.ascontiguousarray(X_dense.T)
    sigs = {name: genes for name, genes in zip(set_names, str_sets)}

    # Warm up Numba AUCell
    _ = aucell(X_dense[:32, :100], [np.arange(10, dtype=np.intp)], seed=21, n_jobs=1)

    def run_pyucell_scipy():
        a_tmp = ad_sparse.copy()
        pyucell.compute_ucell_scores(
            a_tmp, signatures=sigs, max_rank=1500, chunk_size=500, n_jobs=1, device=None
        )
        return a_tmp.obs[[f"{k}_UCell" for k in set_names]].to_numpy()

    def run_pyucell_torch():
        a_tmp = ad_sparse.copy()
        pyucell.compute_ucell_scores(
            a_tmp, signatures=sigs, max_rank=1500, chunk_size=5000, n_jobs=1, device="cpu", ties_method="min"
        )
        return a_tmp.obs[[f"{k}_UCell" for k in set_names]].to_numpy()

    t_uc_scipy, res_uc_scipy = time_and_mem(run_pyucell_scipy, repeats=1)
    t_uc_torch, res_uc_torch = time_and_mem(run_pyucell_torch, repeats=2)

    t_sl_auc, (_, res_auc) = time_and_mem(lambda: aucell(X_dense, idx_sets, seed=21, n_jobs=1), repeats=3)
    t_sl_jas, res_jas = time_and_mem(lambda: jasmine(X_gxc, idx_sets, method="oddsratio")["scores"].T, repeats=3)
    t_sl_stream, res_stream = time_and_mem(
        lambda: sclazy.Session(ad_sparse).run_rank_family(idx_sets, seed=21, sample_chunk=256, n_jobs=1),
        repeats=3,
    )

    # Concordance: UCell is an approximate/alternative estimator, so Spearman vs exact AUCell/JASMINE < 1.0
    rho_uc_vs_auc = [float(spearmanr(res_uc_scipy[:, j], res_auc[:, j]).statistic) for j in range(len(set_names))]
    rho_uc_vs_jas = [float(spearmanr(res_uc_scipy[:, j], res_jas[:, j]).statistic) for j in range(len(set_names))]
    max_diff_stream_auc = float(np.max(np.abs(res_stream["aucell"] - res_auc)))
    max_diff_stream_jas = float(np.max(np.abs(res_stream["jasmine"] - res_jas)))

    print(
        f"  pyucell (SciPy avg, 1t): {t_uc_scipy['median_s']:.3f}s ({t_uc_scipy['peak_mib']:.1f} MiB)\n"
        f"  pyucell (Torch min, 1t): {t_uc_torch['median_s']:.3f}s ({t_uc_torch['peak_mib']:.1f} MiB)\n"
        f"  scLazy AUCell (exact, 1t): {t_sl_auc['median_s']:.3f}s ({t_sl_auc['peak_mib']:.1f} MiB)\n"
        f"  scLazy JASMINE (exact, 1t): {t_sl_jas['median_s']:.3f}s ({t_sl_jas['peak_mib']:.1f} MiB)\n"
        f"  scLazy run_rank_family (AUCell+ssGSEA+JASMINE, 1t): {t_sl_stream['median_s']:.3f}s ({t_sl_stream['peak_mib']:.1f} MiB)\n"
        f"  Spearman(pyucell vs exact AUCell): median={np.median(rho_uc_vs_auc):.4f} (min={np.min(rho_uc_vs_auc):.4f}, max={np.max(rho_uc_vs_auc):.4f})\n"
        f"  Spearman(pyucell vs exact JASMINE): median={np.median(rho_uc_vs_jas):.4f} (min={np.min(rho_uc_vs_jas):.4f})\n"
        f"  scLazy streaming vs standalone exact max_abs_err: AUCell={max_diff_stream_auc:.2e}, JASMINE={max_diff_stream_jas:.2e}"
    )

    return {
        "n_cells": int(adata_10k.n_obs),
        "n_genes": int(adata_10k.n_vars),
        "n_sets": len(set_names),
        "pyucell_scipy": t_uc_scipy,
        "pyucell_torch": t_uc_torch,
        "sclazy_aucell": t_sl_auc,
        "sclazy_jasmine": t_sl_jas,
        "sclazy_stream_rank_family": t_sl_stream,
        "spearman_ucell_vs_aucell": {
            "median": float(np.median(rho_uc_vs_auc)),
            "min": float(np.min(rho_uc_vs_auc)),
            "max": float(np.max(rho_uc_vs_auc)),
        },
        "spearman_ucell_vs_jasmine": {
            "median": float(np.median(rho_uc_vs_jas)),
            "min": float(np.min(rho_uc_vs_jas)),
            "max": float(np.max(rho_uc_vs_jas)),
        },
        "streaming_exact_err": {"aucell": max_diff_stream_auc, "jasmine": max_diff_stream_jas},
    }


def bench_pbmc10k_vs_pyviper(adata_10k: ad.AnnData) -> dict:
    print("\n[2/3] Real PBMC-10k + real CollecTRI TF regulons: scLazy VIPER/aREA vs pyVIPER 2.1.2 vs decoupler 2.1.4 [1 thread]...")
    from viperfast import AreaPlan, Regulon

    ct = load_collectri_cached()
    # Keep target genes in adata_10k, deduplicate (source, target) pairs keeping first, min_targets=30
    var_set = set(map(str, adata_10k.var_names))
    ct_f = ct[ct["target"].isin(var_set)].drop_duplicates(subset=["source", "target"]).copy()
    tf_counts = ct_f.groupby("source")["target"].nunique()
    valid_tfs = sorted(tf_counts[tf_counts >= 30].index.tolist())
    ct_f = ct_f[ct_f["source"].isin(valid_tfs)].copy()
    print(f"  Filtered CollecTRI on PBMC-10k: {len(valid_tfs)} TFs, {len(ct_f)} edges (min_targets=30)")

    # Standardize dense expression matrix (cells x genes) for pyviper / scLazy / decoupler
    # using raw log1p counts (identical input across all three)
    ad_v = adata_10k.copy()
    if sparse.issparse(ad_v.X):
        ad_v.X = ad_v.X.toarray().astype(np.float64)
    else:
        ad_v.X = np.asarray(ad_v.X, dtype=np.float64)
    X_gxc = np.ascontiguousarray(ad_v.X.T)

    # Build scLazy AreaPlan
    regulons = {}
    for tf, grp in ct_f.groupby("source", sort=True):
        targets = grp["target"].astype(str).tolist()
        mode = grp["weight"].to_numpy(dtype=np.float64)
        likelihood = np.ones(len(targets), dtype=np.float64)
        regulons[str(tf)] = Regulon(targets=targets, mode=mode, likelihood=likelihood)
    plan = AreaPlan(list(map(str, ad_v.var_names)), regulons, minsize=30)

    # Build pyviper Interactome
    net_tbl = pd.DataFrame({
        "regulator": ct_f["source"].astype(str).to_numpy(),
        "target": ct_f["target"].astype(str).to_numpy(),
        "mor": ct_f["weight"].to_numpy(dtype=np.float64),
        "likelihood": np.ones(len(ct_f), dtype=np.float64),
    })
    inter = pyviper.Interactome("collectri", net_tbl)
    inter.filter_targets(ad_v.var_names)

    # Build decoupler net dataframe
    dc_net = ct_f[["source", "target", "weight"]].copy()

    t_sl, res_sl = time_and_mem(lambda: plan.score(X_gxc, block_size=256, method="matrix"), repeats=3)
    t_pv_area, res_pv_area = time_and_mem(
        lambda: pyviper.aREA(ad_v, inter, eset_filter=False, min_targets=30, device="cpu", rank_ordinal=False, verbose=False),
        repeats=1,
    )
    t_pv_ord, res_pv_ord = time_and_mem(
        lambda: pyviper.aREA(ad_v, inter, eset_filter=False, min_targets=30, device="cpu", rank_ordinal=True, verbose=False),
        repeats=2,
    )
    # decoupler.mt.viper uses (source, target, weight)
    ad_dc = ad_v.copy()
    t_dc_vip, _ = time_and_mem(
        lambda: dc.mt.viper(ad_dc, net=dc_net, tmin=30, raw=False, verbose=False),
        repeats=1,
    )
    dc_nes_df = ad_dc.obsm["score_viper"]

    # Check concordance across common TFs
    common_tfs = [tf for tf in plan.names if tf in res_pv_area.columns and tf in dc_nes_df.columns]
    sl_df = pd.DataFrame(res_sl.nes.T, index=ad_v.obs_names, columns=list(plan.names))
    a_sl = sl_df[common_tfs].to_numpy()
    a_pv = res_pv_area.loc[ad_v.obs_names, common_tfs].to_numpy()
    a_ord = res_pv_ord.loc[ad_v.obs_names, common_tfs].to_numpy()
    a_dc = dc_nes_df.loc[ad_v.obs_names, common_tfs].to_numpy()

    diff_sl_pv = float(np.max(np.abs(a_sl - a_pv)))
    rho_sl_pv = float(spearmanr(a_sl.ravel(), a_pv.ravel()).statistic)
    rho_sl_ord = float(spearmanr(a_sl.ravel(), a_ord.ravel()).statistic)
    rho_sl_dc = float(spearmanr(a_sl.ravel(), a_dc.ravel()).statistic)

    # Also test Session VIPER + AUCell shared rank reuse
    def run_session_shared():
        sess = sclazy.Session(ad_v)
        r_vip = sess.viper_area(plan, block_size=256, method="matrix")
        return sess.stats, r_vip

    t_sess_vip, (stats_vip, r_sess_vip) = time_and_mem(run_session_shared, repeats=2)

    print(
        f"  scLazy AreaPlan (1t):         {t_sl['median_s']:.3f}s ({t_sl['peak_mib']:.1f} MiB)\n"
        f"  pyVIPER aREA (SciPy avg, 1t): {t_pv_area['median_s']:.3f}s ({t_pv_area['peak_mib']:.1f} MiB) -> scLazy {t_pv_area['median_s']/t_sl['median_s']:.2f}x\n"
        f"  pyVIPER aREA (Torch ord, 1t): {t_pv_ord['median_s']:.3f}s ({t_pv_ord['peak_mib']:.1f} MiB) -> scLazy {t_pv_ord['median_s']/t_sl['median_s']:.2f}x\n"
        f"  decoupler.mt.viper (1t):      {t_dc_vip['median_s']:.3f}s ({t_dc_vip['peak_mib']:.1f} MiB) -> scLazy {t_dc_vip['median_s']/t_sl['median_s']:.2f}x\n"
        f"  scLazy vs pyVIPER exact max_abs_diff={diff_sl_pv:.2e}, Spearman={rho_sl_pv:.6f}\n"
        f"  scLazy vs pyVIPER(ordinal) Spearman={rho_sl_ord:.6f}; vs decoupler Spearman={rho_sl_dc:.6f}"
    )

    return {
        "n_cells": int(ad_v.n_obs),
        "n_genes": int(ad_v.n_vars),
        "n_tfs": len(plan.names),
        "n_edges": int(len(ct_f)),
        "n_common_tfs": len(common_tfs),
        "sclazy_areaplan": t_sl,
        "sclazy_session_viper": t_sess_vip,
        "pyviper_area_avg": t_pv_area,
        "pyviper_area_ordinal": t_pv_ord,
        "decoupler_viper": t_dc_vip,
        "speedup_vs_pyviper_avg": t_pv_area["median_s"] / t_sl["median_s"],
        "speedup_vs_pyviper_ord": t_pv_ord["median_s"] / t_sl["median_s"],
        "speedup_vs_decoupler_viper": t_dc_vip["median_s"] / t_sl["median_s"],
        "concordance": {
            "max_abs_diff_vs_pyviper_avg": diff_sl_pv,
            "spearman_vs_pyviper_avg": rho_sl_pv,
            "spearman_vs_pyviper_ord": rho_sl_ord,
            "spearman_vs_decoupler": rho_sl_dc,
        },
    }


def bench_pbmc68k_streaming(hm_df: pd.DataFrame) -> dict:
    print("\n[3/3] True ultra-large real PBMC-68k (~68k non-resampled cells) streaming & competitor benchmark...")
    ad68 = fetch_real_pbmc68k(n_top_genes=2000)
    if not sparse.issparse(ad68.X):
        ad68.X = sparse.csr_matrix(ad68.X, dtype=np.float64)
    _, set_names, idx_sets, str_sets = get_real_hallmark_sets(list(ad68.var_names), min_genes=5)
    sigs = {n: gs for n, gs in zip(set_names, str_sets)}
    print(f"  Real PBMC-68k matrix (sparse CSR): {ad68.n_obs} cells x {ad68.n_vars} genes, {len(idx_sets)} Hallmark sets")
    dense_full_ranks_gib = (ad68.n_obs * ad68.n_vars * 8 * 3) / (1024**3)
    print(f"  Theoretical full dense 3-rank array requirement: {dense_full_ranks_gib:.2f} GiB")

    # Warmup numba once
    _ = sclazy.Session(ad68[:32]).run_rank_family(idx_sets[:2], seed=21, sample_chunk=32, n_jobs=1)

    t_1t, out_1t = time_and_mem(
        lambda: sclazy.Session(ad68).run_rank_family(idx_sets, seed=21, sample_chunk=256, n_jobs=1),
        repeats=2,
    )
    del out_1t
    gc.collect()

    t_8t, out_8t = time_and_mem(
        lambda: sclazy.Session(ad68).run_rank_family(idx_sets, seed=21, sample_chunk=256, n_jobs=8),
        repeats=2,
    )
    del out_8t
    gc.collect()

    # Also test sparse SharedCellGraph Hotspot + Moran's I? First test decoupler & pyucell on PBMC-68k!
    ad_dc68 = ad68.copy()
    t_dc_68, _ = time_and_mem(
        lambda: dc.mt.aucell(ad_dc68, net=hm_df, tmin=5, raw=False, bsize=5000, verbose=False),
        repeats=1,
    )
    del ad_dc68
    gc.collect()

    ad_uc68 = ad68.copy()
    t_uc_68, _ = time_and_mem(
        lambda: pyucell.compute_ucell_scores(ad_uc68, signatures=sigs, max_rank=1500, chunk_size=5000, n_jobs=1, device="cpu", ties_method="min"),
        repeats=1,
    )
    del ad_uc68
    gc.collect()

    print(
        f"  scLazy run_rank_family (AUCell+ssGSEA+JASMINE, 1t): {t_1t['median_s']:.2f}s | peak traced mem={t_1t['peak_mib']:.1f} MiB\n"
        f"  scLazy run_rank_family (AUCell+ssGSEA+JASMINE, 8t): {t_8t['median_s']:.2f}s | peak traced mem={t_8t['peak_mib']:.1f} MiB\n"
        f"  decoupler AUCell ONLY (1t, sparse 68k):             {t_dc_68['median_s']:.2f}s | peak traced mem={t_dc_68['peak_mib']:.1f} MiB\n"
        f"  pyucell Torch-min ONLY (1t, sparse 68k):           {t_uc_68['median_s']:.2f}s | peak traced mem={t_uc_68['peak_mib']:.1f} MiB"
    )

    return {
        "n_cells": int(ad68.n_obs),
        "n_genes": int(ad68.n_vars),
        "nnz": int(ad68.X.nnz),
        "n_hallmark_sets": len(idx_sets),
        "theoretical_dense_3ranks_gib": dense_full_ranks_gib,
        "sclazy_stream_1t": t_1t,
        "sclazy_stream_8t": t_8t,
        "decoupler_aucell_only_1t": t_dc_68,
        "pyucell_torch_only_1t": t_uc_68,
    }


def main() -> None:
    adata_10k = fetch_real_pbmc10k()
    hm_df, set_names, idx_sets, str_sets = get_real_hallmark_sets(list(adata_10k.var_names), min_genes=5)

    res: dict = {}
    res["pbmc10k_vs_pyucell"] = bench_pbmc10k_vs_pyucell(adata_10k, hm_df, idx_sets, str_sets, set_names)
    OUT_PATH.write_text(json.dumps(res, indent=2), encoding="utf-8")

    res["pbmc10k_vs_pyviper"] = bench_pbmc10k_vs_pyviper(adata_10k)
    OUT_PATH.write_text(json.dumps(res, indent=2), encoding="utf-8")

    res["pbmc68k_streaming"] = bench_pbmc68k_streaming(hm_df)
    OUT_PATH.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(f"\nSaved results to {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
