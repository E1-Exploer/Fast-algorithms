"""Real-world public benchmarks addressing all remaining reviewer gaps:
1. True large-scale public dataset: 10x Genomics PBMC 10k v3 (~11,769 real independent cells,
   no resampling!) + real MSigDB Hallmark 50 human pathways.
2. Direct head-to-head benchmark against modern Python competitor `decoupler` (v2.1.4)
   and `scanpy.tl.score_genes` under strict thread control.
3. Multi-threaded scaling (1 / 2 / 4 / 8 threads) of the newly parallelized
   `Session.run_rank_family()` on true PBMC 10k v3.
4. NK-cell focused biological case study on annotated `pbmc3k_processed` using real
   MSigDB Hallmark pathways + SharedCellGraph Hotspot & Moran's I.
"""

from __future__ import annotations

import gc
import json
import os
import subprocess
import sys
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

import anndata as ad
import decoupler as dc
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from sklearn.metrics import roc_auc_score

import sclazy
from sclazy.graph_stats import SharedCellGraph
from reproduce_sclazy import build_knn_graph, time_and_mem

ROOT = Path(__file__).resolve().parents[1]
DATA_CACHE = ROOT / "data" / "pbmc_10k_v3"


def fetch_real_pbmc10k(n_genes: int = 2000) -> ad.AnnData:
    """Download and preprocess official 10x Genomics 10k PBMC v3 (~11,769 real cells)."""
    h5ad_cache = DATA_CACHE / "pbmc_10k_v3_hvg2000.h5ad"
    if h5ad_cache.exists():
        return sc.read_h5ad(h5ad_cache)

    DATA_CACHE.mkdir(parents=True, exist_ok=True)
    tar_path = DATA_CACHE / "pbmc_10k_v3_filtered_feature_bc_matrix.tar.gz"
    mtx_dir = DATA_CACHE / "filtered_feature_bc_matrix"
    if not mtx_dir.exists():
        if not tar_path.exists():
            url = "https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_10k_v3/pbmc_10k_v3_filtered_feature_bc_matrix.tar.gz"
            print(f"Downloading real 10x PBMC 10k v3 from {url} ...")
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=180) as resp, open(tar_path, "wb") as out_f:
                while True:
                    chunk = resp.read(1024 * 1024)
                    if not chunk:
                        break
                    out_f.write(chunk)
        with tarfile.open(tar_path, "r:gz") as tf:
            tf.extractall(DATA_CACHE)

    adata = sc.read_10x_mtx(mtx_dir, var_names="gene_symbols", cache=False)
    adata.var_names_make_unique()
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=10)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=n_genes)
    # Keep top HVGs plus all expressed Hallmark genes so real pathways have full coverage
    hm = load_hallmark_cached()
    hm_genes = set(hm["target"].unique())
    keep_mask = adata.var["highly_variable"].to_numpy() | adata.var_names.isin(hm_genes)
    # Cap at 3000 genes prioritizing HVGs + Hallmark overlap
    adata = adata[:, keep_mask].copy()
    if sparse.issparse(adata.X):
        adata.X = adata.X.tocsr().astype(np.float64)
    adata.write_h5ad(h5ad_cache)
    return adata


HALLMARK_CACHE = ROOT / "data" / "msigdb_hallmark_human.tsv"


def load_hallmark_cached() -> pd.DataFrame:
    if HALLMARK_CACHE.exists():
        return pd.read_csv(HALLMARK_CACHE, sep="\t")
    HALLMARK_CACHE.parent.mkdir(parents=True, exist_ok=True)
    last_err = None
    for attempt in range(4):
        try:
            hm = dc.op.hallmark(organism="human")
            hm.to_csv(HALLMARK_CACHE, sep="\t", index=False)
            return hm
        except Exception as exc:
            last_err = exc
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed to download MSigDB Hallmark: {last_err}")


def get_real_hallmark_sets(var_names: list[str], min_genes: int = 5) -> tuple[pd.DataFrame, list[str], list[list[int]], list[list[str]]]:
    hm = load_hallmark_cached()
    gene_to_idx = {g: i for i, g in enumerate(var_names)}
    hm_filt = hm[hm["target"].isin(gene_to_idx)].copy()
    counts = hm_filt.groupby("source")["target"].nunique()
    valid_sources = sorted(counts[counts >= min_genes].index.tolist())
    hm_filt = hm_filt[hm_filt["source"].isin(valid_sources)].copy()

    names_list = []
    idx_sets = []
    str_sets = []
    for src in valid_sources:
        genes = sorted(hm_filt.loc[hm_filt["source"] == src, "target"].unique().tolist())
        names_list.append(src)
        str_sets.append(genes)
        idx_sets.append([gene_to_idx[g] for g in genes])
    return hm_filt, names_list, idx_sets, str_sets


def run_decoupler_head_to_head(adata_10k: ad.AnnData, hm_df: pd.DataFrame, idx_sets: list[list[int]], str_sets: list[list[str]]) -> dict:
    print("\n[1/3] Head-to-head on REAL 10x PBMC-10k + REAL MSigDB Hallmark (1 thread)...")
    X = adata_10k.X.toarray().astype(np.float64) if sparse.issparse(adata_10k.X) else np.asarray(adata_10k.X, dtype=np.float64)
    X_gxc = np.ascontiguousarray(X.T)
    n_cells, n_genes = X.shape
    print(f"  Real PBMC-10k matrix: {n_cells} cells x {n_genes} genes, {len(idx_sets)} real Hallmark pathways")

    from addmodulescorefast import add_module_score
    from aucellfast import aucell
    from gsvafast import ssgsea, zscore
    from sclazy.jasmine import jasmine

    # 1a. AUCell: decoupler vs scLazy
    ad_dc = adata_10k.copy()
    ad_dc.X = X.copy()
    t_dc_auc, _ = time_and_mem(
        lambda: dc.mt.aucell(ad_dc, net=hm_df, tmin=5, raw=False, bsize=5000, verbose=False),
        repeats=2,
    )
    t_sl_auc, _ = time_and_mem(
        lambda: aucell(X, idx_sets, seed=21, auc_threshold=0.05, n_jobs=1),
        repeats=3,
    )
    print(f"  AUCell (Hallmark): decoupler={t_dc_auc['median_s']:.3f}s ({t_dc_auc['peak_mib']:.0f}MiB) vs scLazy={t_sl_auc['median_s']:.3f}s ({t_sl_auc['peak_mib']:.0f}MiB) -> {t_dc_auc['median_s']/t_sl_auc['median_s']:.2f}x")

    # 1b. z-score: decoupler vs scLazy
    t_dc_z, _ = time_and_mem(
        lambda: dc.mt.zscore(ad_dc, net=hm_df, tmin=5, raw=False, bsize=5000, verbose=False),
        repeats=2,
    )
    t_sl_z, _ = time_and_mem(
        lambda: zscore(X_gxc, idx_sets).T,
        repeats=3,
    )
    print(f"  z-score (Hallmark): decoupler={t_dc_z['median_s']:.3f}s vs scLazy={t_sl_z['median_s']:.3f}s -> {t_dc_z['median_s']/t_sl_z['median_s']:.2f}x")

    # 1c. AddModuleScore: scanpy.tl.score_genes vs scLazy
    def run_scanpy_hm():
        ad_tmp = ad_dc.copy()
        for j, gs in enumerate(str_sets):
            sc.tl.score_genes(ad_tmp, gene_list=gs, ctrl_size=50, n_bins=24, score_name=f"hm_{j}", random_state=1)
        return None

    t_sc_ams, _ = time_and_mem(run_scanpy_hm, repeats=1)
    t_sl_ams, _ = time_and_mem(
        lambda: add_module_score(X, idx_sets, nbin=24, ctrl=50, seed=1),
        repeats=3,
    )
    print(f"  AddModuleScore (Hallmark): scanpy={t_sc_ams['median_s']:.3f}s vs scLazy={t_sl_ams['median_s']:.3f}s -> {t_sc_ams['median_s']/t_sl_ams['median_s']:.2f}x")

    # 1d. Cross-method streaming on REAL 10k cells (AUCell + ssGSEA + JASMINE)
    def famB_indep():
        _, a = aucell(X, idx_sets, seed=21, n_jobs=1)
        s = ssgsea(X_gxc, idx_sets, normalize=True).T
        j = jasmine(X_gxc, idx_sets, method="oddsratio")["scores"].T
        return a, s, j

    def famB_stream():
        sess = sclazy.Session(X)
        return sess.run_rank_family(idx_sets, seed=21, sample_chunk=256, n_jobs=1)

    t_ind, _ = time_and_mem(famB_indep, repeats=2)
    t_str, _ = time_and_mem(famB_stream, repeats=3)
    mem_red = 100.0 * (1.0 - t_str["peak_mib"] / t_ind["peak_mib"])
    print(f"  Real PBMC-10k FamB streaming (1t): indep={t_ind['median_s']:.2f}s ({t_ind['peak_mib']:.0f}MiB) -> stream={t_str['median_s']:.2f}s ({t_str['peak_mib']:.0f}MiB) [{t_ind['median_s']/t_str['median_s']:.2f}x, mem -{mem_red:.1f}%]")

    return {
        "n_cells": n_cells,
        "n_genes": n_genes,
        "n_hallmark_sets": len(idx_sets),
        "AUCell_vs_decoupler": {
            "decoupler": t_dc_auc, "sclazy": t_sl_auc,
            "speedup": t_dc_auc["median_s"] / t_sl_auc["median_s"],
        },
        "zscore_vs_decoupler": {
            "decoupler": t_dc_z, "sclazy": t_sl_z,
            "speedup": t_dc_z["median_s"] / t_sl_z["median_s"],
        },
        "AddModuleScore_vs_Scanpy": {
            "scanpy": t_sc_ams, "sclazy": t_sl_ams,
            "speedup": t_sc_ams["median_s"] / t_sl_ams["median_s"],
        },
        "FamilyB_streaming_real10k": {
            "independent": t_ind, "streaming": t_str,
            "speedup": t_ind["median_s"] / t_str["median_s"],
            "mem_reduction_pct": mem_red,
        },
    }


def run_parallel_streaming_scaling(h5ad_path: Path) -> list[dict]:
    print("\n[2/3] Multi-thread scaling of parallelized Session.run_rank_family on REAL PBMC-10k (1/2/4/8 threads)...")
    worker = r"""
import json, sys, time
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
import sclazy
from aucellfast import aucell

h5ad_path = sys.argv[1]
hm_path = sys.argv[2]
threads = int(sys.argv[3])

adata = sc.read_h5ad(h5ad_path)
X = adata.X.toarray().astype(np.float64) if sparse.issparse(adata.X) else np.asarray(adata.X, dtype=np.float64)
hm = pd.read_csv(hm_path, sep="\t")
g2i = {g: i for i, g in enumerate(adata.var_names)}
hm_f = hm[hm["target"].isin(g2i)]
cnt = hm_f.groupby("source")["target"].nunique()
srcs = sorted(cnt[cnt >= 5].index.tolist())
idx_sets = [[g2i[g] for g in sorted(hm_f.loc[hm_f["source"] == s, "target"].unique())] for s in srcs]

# Warm up numba once
_ = sclazy.Session(X[:128]).run_rank_family(idx_sets[:2], seed=21, sample_chunk=64, n_jobs=threads)

ts_str = []
for _ in range(3):
    t0 = time.perf_counter()
    _ = sclazy.Session(X).run_rank_family(idx_sets, seed=21, sample_chunk=256, n_jobs=threads)
    ts_str.append(time.perf_counter() - t0)

ts_auc = []
for _ in range(3):
    t0 = time.perf_counter()
    _ = aucell(X, idx_sets, seed=21, n_jobs=threads)
    ts_auc.append(time.perf_counter() - t0)

print(json.dumps({
    "threads": threads,
    "stream_rank_median_s": float(np.median(ts_str)),
    "aucell_median_s": float(np.median(ts_auc)),
}))
"""
    rows = []
    base_str = None
    base_auc = None
    for th in [1, 2, 4, 8]:
        env = os.environ.copy()
        env["PYTHONUTF8"] = "0"
        env["OMP_NUM_THREADS"] = str(th)
        env["OPENBLAS_NUM_THREADS"] = str(th)
        env["MKL_NUM_THREADS"] = str(th)
        env["NUMBA_NUM_THREADS"] = str(th)
        env["AUCELLFAST_NUM_THREADS"] = str(th)
        proc = subprocess.run([sys.executable, "-c", worker, str(h5ad_path), str(HALLMARK_CACHE), str(th)], env=env, capture_output=True, text=True, check=True)
        rec = json.loads(proc.stdout.strip().splitlines()[-1])
        if base_str is None:
            base_str = rec["stream_rank_median_s"]
            base_auc = rec["aucell_median_s"]
        rec["stream_speedup_vs_1t"] = base_str / rec["stream_rank_median_s"]
        rec["aucell_speedup_vs_1t"] = base_auc / rec["aucell_median_s"]
        rows.append(rec)
        print(f"  threads={th} | Parallel StreamRankFamily: {rec['stream_rank_median_s']:.3f}s ({rec['stream_speedup_vs_1t']:.2f}x) | AUCell: {rec['aucell_median_s']:.3f}s ({rec['aucell_speedup_vs_1t']:.2f}x)")
    return rows


def run_nk_cell_case_study() -> dict:
    print("\n[3/3] NK-cell biological case study on annotated pbmc3k (real MSigDB Hallmark + Hotspot/Moran's I)...")
    # Use raw log-normalized pbmc3k aligned to official cell-type labels & UMAP from pbmc3k_processed
    ad_proc = sc.datasets.pbmc3k_processed()
    ad_raw = sc.datasets.pbmc3k()
    sc.pp.normalize_total(ad_raw, target_sum=1e4)
    sc.pp.log1p(ad_raw)
    # Align cells to pbmc3k_processed (2,638 annotated cells)
    ad_raw = ad_raw[ad_proc.obs_names].copy()
    ad_raw.obs["cell_type"] = ad_proc.obs["louvain"].astype(str).to_numpy()
    ad_raw.obsm["X_umap"] = ad_proc.obsm["X_umap"].copy()
    ad_raw.obsm["X_pca"] = ad_proc.obsm["X_pca"].copy()

    # Keep all genes expressed in >= 10 cells (~10,000+ genes for rich Hallmark & NK marker coverage)
    sc.pp.filter_genes(ad_raw, min_cells=10)
    # Focus on top 3,000 HVGs + Hallmark genes + classic NK cytotoxic markers
    sc.pp.highly_variable_genes(ad_raw, n_top_genes=2500)
    hm = load_hallmark_cached()
    nk_markers = {"NKG7", "GNLY", "PRF1", "GZMB", "GZMA", "KLRD1", "KLRB1", "CST7", "CCL5", "FCGR3A", "NCAM1", "CD3D", "CD79A", "LYZ", "MS4A1"}
    keep = ad_raw.var["highly_variable"].to_numpy() | ad_raw.var_names.isin(set(hm["target"].unique()) | nk_markers)
    ad_raw = ad_raw[:, keep].copy()
    X = ad_raw.X.toarray().astype(np.float64) if sparse.issparse(ad_raw.X) else np.asarray(ad_raw.X, dtype=np.float64)

    _, pathway_names, idx_sets, _ = get_real_hallmark_sets(ad_raw.var_names.tolist(), min_genes=10)
    print(f"  Annotated PBMC: {X.shape[0]} cells x {X.shape[1]} genes, {len(pathway_names)} real Hallmark pathways")

    # Build shared KNN graph on official PCA embedding
    from sklearn.neighbors import NearestNeighbors
    from sclazy.graph_stats import weights_from_distances

    pcs = np.asarray(ad_raw.obsm["X_pca"][:, :20], dtype=np.float64)
    nn = NearestNeighbors(n_neighbors=21, metric="euclidean", n_jobs=1).fit(pcs)
    dists, idx = nn.kneighbors(pcs)
    knn_idx = idx[:, 1:]
    knn_w = weights_from_distances(dists[:, 1:])

    t0 = time.perf_counter()
    sess = sclazy.Session(X)
    sess.set_graph(indices=knn_idx, weights=knn_w)
    fam_a = sess.run_moment_family(idx_sets, nbin=24, ctrl=50, seed=1, vam_gamma=True, vam_seed=21)
    fam_b = sess.run_rank_family(idx_sets, seed=21, sample_chunk=256, n_jobs=4)
    vis_auc = sess.vision_consistency(fam_b["aucell"])
    hs = sess.hotspot()
    mi = sess.morans_i()
    total_wall = time.perf_counter() - t0
    print(f"  Full 9-method multi-family scLazy analysis finished in {total_wall:.3f}s! Session stats: {sess.stats}")

    cell_types = ad_raw.obs["cell_type"].to_numpy()
    is_nk = (cell_types == "NK cells").astype(int)
    print(f"  NK cells count: {int(is_nk.sum())} / {len(is_nk)}")

    # Compute NK-vs-rest AUROC for every Hallmark pathway across AUCell, ssGSEA, JASMINE, AddModuleScore, GSVA z-score
    methods_scores = {
        "AUCell": fam_b["aucell"],
        "ssGSEA": fam_b["ssgsea"],
        "JASMINE": fam_b["jasmine"],
        "AddModuleScore": fam_a["add_module_score"],
        "GSVA_zscore": fam_a["gsva_zscore"],
    }
    nk_pathway_aurocs = {}
    for mname, mat in methods_scores.items():
        aurocs = {pw: float(roc_auc_score(is_nk, mat[:, j])) for j, pw in enumerate(pathway_names)}
        nk_pathway_aurocs[mname] = aurocs

    # Rank pathways by mean AUROC in NK cells across all 5 methods
    mean_auroc = {
        pw: float(np.mean([nk_pathway_aurocs[m][pw] for m in methods_scores]))
        for pw in pathway_names
    }
    top_nk_pathways = sorted(pathway_names, key=lambda p: -mean_auroc[p])[:8]
    print("  Top NK-enriched Hallmark pathways (mean AUROC across 5 methods):")
    for pw in top_nk_pathways:
        print(f"    {pw:40s} | mean AUROC={mean_auroc[pw]:.3f} | AUCell={nk_pathway_aurocs['AUCell'][pw]:.3f} | JASMINE={nk_pathway_aurocs['JASMINE'][pw]:.3f} | AMS={nk_pathway_aurocs['AddModuleScore'][pw]:.3f}")

    # NK marker gene statistics from Hotspot & Moran's I
    gene_names = ad_raw.var_names.tolist()
    nk_gene_table = []
    hs_order = np.argsort(-np.nan_to_num(hs["Z"], nan=-np.inf))
    hs_rank = {gene_names[g]: int(r + 1) for r, g in enumerate(hs_order)}
    mi_order = np.argsort(-np.nan_to_num(mi["z_score"], nan=-np.inf))
    mi_rank = {gene_names[g]: int(r + 1) for r, g in enumerate(mi_order)}

    for g in ["NKG7", "GNLY", "PRF1", "GZMB", "GZMA", "KLRD1", "CST7", "CCL5", "FCGR3A"]:
        if g in gene_names:
            gi = gene_names.index(g)
            nk_gene_table.append({
                "gene": g,
                "NK_mean_expr": float(X[is_nk == 1, gi].mean()),
                "Other_mean_expr": float(X[is_nk == 0, gi].mean()),
                "Hotspot_C": float(hs["C"][gi]),
                "Hotspot_Z": float(hs["Z"][gi]),
                "Hotspot_rank": hs_rank[g],
                "Morans_I": float(mi["I"][gi]),
                "Morans_Z": float(mi["z_score"][gi]),
                "Morans_rank": mi_rank[g],
            })
    print("  Classic NK cytotoxic genes in Hotspot & Moran's I:")
    for row in nk_gene_table:
        print(f"    {row['gene']:8s} | NK={row['NK_mean_expr']:.2f} vs Other={row['Other_mean_expr']:.2f} | Hotspot C={row['Hotspot_C']:.3f} (rank {row['Hotspot_rank']}) | Moran's I={row['Morans_I']:.3f} (rank {row['Morans_rank']})")

    # Save plotting payload for Fig. 6 (NK-cell case study)
    ct_order = ["NK cells", "CD8 T cells", "CD4 T cells", "B cells", "CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells", "Megakaryocytes"]
    ct_means_aucell = {}
    for pw in top_nk_pathways:
        j = pathway_names.index(pw)
        vals = fam_b["aucell"][:, j]
        # Z-score across cells for clean heatmap display
        zvals = (vals - vals.mean()) / (vals.std() + 1e-12)
        ct_means_aucell[pw] = {ct: float(zvals[cell_types == ct].mean()) for ct in ct_order}

    # Save UMAP coordinates + key scores to npz for fast plotting
    np.savez_compressed(
        ROOT / "benchmarks" / "nk_case_study_plotdata.npz",
        umap=ad_raw.obsm["X_umap"],
        cell_type=cell_types,
        nkg7_expr=X[:, gene_names.index("NKG7")],
        gnly_expr=X[:, gene_names.index("GNLY")],
        top_pw_aucell=fam_b["aucell"][:, pathway_names.index(top_nk_pathways[0])],
        top_pw_jasmine=fam_b["jasmine"][:, pathway_names.index(top_nk_pathways[0])],
        hs_C=hs["C"],
        mi_I=mi["I"],
        gene_names=np.array(gene_names),
    )

    return {
        "n_cells": int(X.shape[0]),
        "n_genes": int(X.shape[1]),
        "n_nk_cells": int(is_nk.sum()),
        "n_hallmark_pathways": len(pathway_names),
        "full_9method_wall_s": total_wall,
        "session_stats": sess.stats,
        "top_nk_pathways": top_nk_pathways,
        "mean_nk_auroc": {pw: mean_auroc[pw] for pw in top_nk_pathways},
        "per_method_nk_auroc": {
            m: {pw: nk_pathway_aurocs[m][pw] for pw in top_nk_pathways}
            for m in methods_scores
        },
        "ct_order": ct_order,
        "ct_means_aucell_z": ct_means_aucell,
        "nk_marker_graph_stats": nk_gene_table,
    }


def main():
    adata_10k = fetch_real_pbmc10k(n_genes=2000)
    hm_df, _, idx_sets, str_sets = get_real_hallmark_sets(adata_10k.var_names.tolist(), min_genes=5)
    h5ad_path = DATA_CACHE / "pbmc_10k_v3_hvg2000.h5ad"

    res = {
        "real_pbmc10k_decoupler": run_decoupler_head_to_head(adata_10k, hm_df, idx_sets, str_sets),
        "parallel_streaming_threads": run_parallel_streaming_scaling(h5ad_path),
        "nk_cell_case_study": run_nk_cell_case_study(),
    }
    out_path = ROOT / "benchmarks" / "sclazy_real_world_results.json"
    out_path.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(f"\nSaved real-world benchmark & NK case study results to {out_path}")


if __name__ == "__main__":
    main()
