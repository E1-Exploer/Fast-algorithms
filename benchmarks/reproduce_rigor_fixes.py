"""Track A rigor verification benchmarks for scLazy v1.0.

Covers:
1. Real R GSVA (ssGSEA, zscore, PLAGE) exact score comparison on pbmc3k (2,700 x 2,000, 50 sets)
   fixing the hardcoded 0.0 placeholder, plus VAM fixed-permutation distance vs Gamma CDF error split.
2. PBMC-10k (11,537 x 5,154, 50 real MSigDB Hallmark sets, 1 thread):
   - decoupler 2.1.4 AUCell & zscore with explicit cold-JIT vs post-warmup 3-repeat steady-state median.
   - Native R AUCell::AUCell_run & UCell::ScoreSignatures_UCell on sparse dgCMatrix (1 core),
     plus pyucell 0.8.0 and per-pathway across-cell Spearman concordance.
"""

from __future__ import annotations

import gc
import json
import os
import statistics
import subprocess
import tempfile
import time
import tracemalloc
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
import pyucell
from scipy import sparse
from scipy.io import mmwrite
from scipy.stats import spearmanr

import sclazy
from aucellfast import aucell
from gsvafast import plage, ssgsea, zscore, zscore_sparse
from reproduce_real_world import get_real_hallmark_sets
from reproduce_sclazy import load_pbmc3k, naive_vam_full
from sclazy.jasmine import jasmine
from sclazy.vam_full import vam_full

ROOT = Path(__file__).resolve().parents[1]
BENCH_DIR = Path(__file__).resolve().parent


def bench_repeats(fn, repeats: int = 3) -> dict:
    times = []
    peaks = []
    out = None
    for _ in range(repeats):
        gc.collect()
        tracemalloc.start()
        t0 = time.perf_counter()
        out = fn()
        dt = time.perf_counter() - t0
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        times.append(float(dt))
        peaks.append(float(peak / (1024.0 * 1024.0)))
    return {
        "times_s": times,
        "median_s": float(statistics.median(times)),
        "mean_s": float(statistics.mean(times)),
        "peak_mib": float(max(peaks)),
    }, out


def check_pbmc3k_r_exact_and_vam() -> dict:
    print("[1/2] Checking pbmc3k exact equivalence vs real R GSVA (ssGSEA/zscore/PLAGE) + VAM split...")
    adata = load_pbmc3k(n_genes=2000)
    X = np.asarray(adata.X, dtype=np.float64)
    X_gxc = np.ascontiguousarray(X.T)
    rng = np.random.RandomState(21)
    valid = np.flatnonzero((X.mean(axis=0) > 0) & (X.var(axis=0, ddof=1) > 0))
    gene_sets = [
        sorted(rng.choice(valid, size=int(rng.randint(15, 80)), replace=False).tolist())
        for _ in range(50)
    ]
    gene_sets_names = [[adata.var_names[i] for i in gs] for gs in gene_sets]
    set_names = [f"Set_{j}" for j in range(len(gene_sets))]

    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        pd.DataFrame(X_gxc, index=adata.var_names, columns=adata.obs_names).to_csv(
            tmp_path / "pbmc3k_expr_gxc.csv"
        )
        with (tmp_path / "pbmc3k_genesets.tsv").open("w", encoding="utf-8") as fh:
            for name, gs in zip(set_names, gene_sets_names):
                fh.write(f"{name}\t" + "\t".join(gs) + "\n")

        out_dir = tmp_path / "r_out"
        proc = subprocess.run(
            ["Rscript", str(BENCH_DIR / "r_rigor_check.R"), "pbmc3k_export", str(tmp_path), str(out_dir)],
            capture_output=True,
            text=True,
            check=True,
        )
        r_ss = pd.read_csv(out_dir / "r_ssgsea.csv", index_col=0).loc[set_names, adata.obs_names].to_numpy(dtype=np.float64)
        r_zs = pd.read_csv(out_dir / "r_zscore.csv", index_col=0).loc[set_names, adata.obs_names].to_numpy(dtype=np.float64)
        r_pl = pd.read_csv(out_dir / "r_plage.csv", index_col=0).loc[set_names, adata.obs_names].to_numpy(dtype=np.float64)

    py_ss = ssgsea(X_gxc, gene_sets, alpha=0.25, normalize=True)
    py_zs = zscore(X_gxc, gene_sets)
    py_pl = plage(X_gxc, gene_sets)
    # PLAGE singular vectors are sign-ambiguous; align row sign against R output
    signs = np.where(np.sum(py_pl * r_pl, axis=1, keepdims=True) < 0, -1.0, 1.0)
    py_pl_aligned = py_pl * signs

    ss_diff = np.abs(py_ss - r_ss)
    zs_diff = np.abs(py_zs - r_zs)
    pl_diff = np.abs(py_pl_aligned - r_pl)

    ss_corrs = [float(np.corrcoef(py_ss[i], r_ss[i])[0, 1]) for i in range(len(gene_sets))]
    zs_corrs = [float(np.corrcoef(py_zs[i], r_zs[i])[0, 1]) for i in range(len(gene_sets))]
    pl_corrs = [float(np.corrcoef(py_pl_aligned[i], r_pl[i])[0, 1]) for i in range(len(gene_sets))]

    # VAM exactness split with identical explicit permutations (`null_permutations`):
    # (a) Exact Mahalanobis distances vs analytical definition
    # (b) Gamma CDF & p-values vs naive reference with identical permutation matrix
    # (c) Session moment-reused vam() vs standalone vam_full()
    from scipy.stats import gamma as gamma_dist
    n_cells = X.shape[0]
    perm_rng = np.random.RandomState(21)
    null_perms = []
    dist_ref = np.empty((n_cells, len(gene_sets)), dtype=np.float64)
    cdf_ref = np.empty((n_cells, len(gene_sets)), dtype=np.float64)
    pval_ref = np.empty((n_cells, len(gene_sets)), dtype=np.float64)
    for j, gs in enumerate(gene_sets):
        sub = X[:, gs]
        mu = sub.mean(axis=0)
        var = sub.var(axis=0, ddof=1)
        keep = (mu > 0) & (var > 0)
        sub_k = sub[:, keep]
        var_k = var[keep]
        d_obs = np.sum((sub_k ** 2) / var_k, axis=1)
        dist_ref[:, j] = d_obs
        perm_mat = np.column_stack([perm_rng.permutation(n_cells) for _ in range(sub_k.shape[1])])
        null_perms.append(perm_mat)
        d_null = np.sum((sub_k[perm_mat, np.arange(sub_k.shape[1])] ** 2) / var_k, axis=1)
        pos = d_null[d_null > 0]
        m, v = pos.mean(), pos.var(ddof=1)
        shape, scale = m * m / v, v / m
        c_val = np.where(d_obs > 0, gamma_dist.cdf(d_obs, a=shape, scale=scale), 0.0)
        cdf_ref[:, j] = c_val
        pval_ref[:, j] = 1.0 - c_val

    vam_fixed = vam_full(X, gene_sets, center=False, gamma=True, null_permutations=null_perms)
    vam_fast = vam_full(X, gene_sets, center=False, gamma=True, n_null_perms=1, seed=21)
    sess_vam = sclazy.Session(X).vam(gene_sets, center=False, gamma=True, n_null_perms=1, seed=21)

    vam_dist_err = float(np.max(np.abs(vam_fixed["distance"] - dist_ref)))
    vam_cdf_err = float(np.max(np.abs(vam_fixed["cdf"] - cdf_ref)))
    vam_pval_err = float(np.max(np.abs(vam_fixed["p_value"] - pval_ref)))
    vam_sess_dist_err = float(np.max(np.abs(sess_vam["distance"] - vam_fast["distance"])))
    vam_sess_cdf_err = float(np.max(np.abs(sess_vam["cdf"] - vam_fast["cdf"])))

    res = {
        "pbmc3k_shape": [int(X.shape[0]), int(X.shape[1])],
        "n_sets": len(gene_sets),
        "r_gsva_ssgsea_vs_sclazy": {
            "max_abs_err": float(np.max(ss_diff)),
            "median_abs_err": float(np.median(ss_diff)),
            "min_pearson_r": float(np.min(ss_corrs)),
        },
        "r_gsva_zscore_vs_sclazy": {
            "max_abs_err": float(np.max(zs_diff)),
            "median_abs_err": float(np.median(zs_diff)),
            "min_pearson_r": float(np.min(zs_corrs)),
        },
        "r_gsva_plage_vs_sclazy": {
            "sign_aligned_max_abs_err": float(np.max(pl_diff)),
            "sign_aligned_median_abs_err": float(np.median(pl_diff)),
            "min_pearson_r": float(np.min(pl_corrs)),
        },
        "vam_exactness_split": {
            "fixed_perm_distance_max_abs_err": vam_dist_err,
            "fixed_perm_cdf_max_abs_err": vam_cdf_err,
            "fixed_perm_p_value_max_abs_err": vam_pval_err,
            "session_vs_standalone_distance_max_abs_err": vam_sess_dist_err,
            "session_vs_standalone_cdf_max_abs_err": vam_sess_cdf_err,
        },
    }
    print("  R GSVA max_abs_err: ssGSEA=%.3e, zscore=%.3e, PLAGE=%.3e" % (
        res["r_gsva_ssgsea_vs_sclazy"]["max_abs_err"],
        res["r_gsva_zscore_vs_sclazy"]["max_abs_err"],
        res["r_gsva_plage_vs_sclazy"]["sign_aligned_max_abs_err"],
    ))
    print("  VAM exactness (fixed perm): distance=%.3e, cdf=%.3e, p_value=%.3e | session cdf=%.3e" % (
        vam_dist_err, vam_cdf_err, vam_pval_err, vam_sess_cdf_err
    ))
    return res


def check_pbmc10k_competitors() -> dict:
    print("\n[2/2] Running PBMC-10k (11,537 x 5,154, 50 Hallmark) warmed decoupler + sparse R AUCell/UCell + scLazy...")
    adata_10k = ad.read_h5ad(ROOT / "data" / "pbmc_10k_v3" / "pbmc_10k_v3_hvg2000.h5ad")
    hm_df, set_names, idx_sets, str_sets = get_real_hallmark_sets(list(adata_10k.var_names), min_genes=5)

    X_csr = adata_10k.X.tocsr() if sparse.issparse(adata_10k.X) else sparse.csr_matrix(adata_10k.X)
    X_csr = X_csr.astype(np.float64)
    X_dense = X_csr.toarray()
    X_gxc = np.ascontiguousarray(X_dense.T)
    ad_dc = ad.AnnData(X=X_dense.copy(), obs=adata_10k.obs.copy(), var=adata_10k.var.copy())

    # 1. decoupler AUCell: explicit cold repeat 1 + warmed 3 repeats
    t0 = time.perf_counter()
    dc.mt.aucell(ad_dc, net=hm_df, tmin=5, raw=False, bsize=5000, verbose=False)
    dc_auc_cold_s = time.perf_counter() - t0
    dc_auc_warm, _ = bench_repeats(
        lambda: dc.mt.aucell(ad_dc, net=hm_df, tmin=5, raw=False, bsize=5000, verbose=False),
        repeats=3,
    )

    # 2. decoupler z-score: explicit cold repeat 1 + warmed 3 repeats
    t0 = time.perf_counter()
    dc.mt.zscore(ad_dc, net=hm_df, tmin=5, raw=False, bsize=5000, verbose=False)
    dc_z_cold_s = time.perf_counter() - t0
    dc_z_warm, _ = bench_repeats(
        lambda: dc.mt.zscore(ad_dc, net=hm_df, tmin=5, raw=False, bsize=5000, verbose=False),
        repeats=3,
    )

    # 3. scLazy AUCell (warmed Numba) & zscore (dense and sparse)
    _ = aucell(X_dense[:32, :100], [np.arange(10, dtype=np.intp)], seed=21, n_jobs=1)
    sl_auc, (_, res_auc) = bench_repeats(
        lambda: aucell(X_dense, idx_sets, seed=21, auc_threshold=0.05, n_jobs=1),
        repeats=3,
    )
    sl_jas, res_jas = bench_repeats(
        lambda: jasmine(X_gxc, idx_sets, method="oddsratio")["scores"].T,
        repeats=3,
    )
    sl_z_dense, _ = bench_repeats(lambda: zscore(X_gxc, idx_sets).T, repeats=3)
    sl_z_sparse, _ = bench_repeats(lambda: zscore_sparse(X_csr, idx_sets, block_size=1024), repeats=3)
    sl_stream_1t, _ = bench_repeats(
        lambda: sclazy.Session(X_csr).run_rank_family(idx_sets, seed=21, sample_chunk=256, n_jobs=1),
        repeats=3,
    )
    sl_stream_4t, _ = bench_repeats(
        lambda: sclazy.Session(X_csr).run_rank_family(idx_sets, seed=21, sample_chunk=256, n_jobs=4),
        repeats=3,
    )

    # 4. pyucell (SciPy average & Torch min)
    sigs = {name: genes for name, genes in zip(set_names, str_sets)}
    ad_uc = ad.AnnData(X=X_csr.copy(), obs=adata_10k.obs.copy(), var=adata_10k.var.copy())

    def _run_pyucell_scipy():
        a_tmp = ad_uc.copy()
        pyucell.compute_ucell_scores(
            a_tmp, signatures=sigs, max_rank=1500, chunk_size=500, n_jobs=1, device=None
        )
        return a_tmp.obs[[f"{k}_UCell" for k in set_names]].to_numpy()

    def _run_pyucell_torch():
        a_tmp = ad_uc.copy()
        pyucell.compute_ucell_scores(
            a_tmp, signatures=sigs, max_rank=1500, chunk_size=5000, n_jobs=1, device="cpu", ties_method="min"
        )
        return a_tmp.obs[[f"{k}_UCell" for k in set_names]].to_numpy()

    uc_scipy, res_uc_scipy = bench_repeats(_run_pyucell_scipy, repeats=1)
    uc_torch, res_uc_torch = bench_repeats(_run_pyucell_torch, repeats=3)

    # 5. Native R AUCell::AUCell_run & UCell::ScoreSignatures_UCell on sparse dgCMatrix
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        mmwrite(tmp_path / "matrix.mtx", X_csr.T.tocoo())
        with (tmp_path / "genes.tsv").open("w", encoding="utf-8") as fh:
            for g in adata_10k.var_names:
                fh.write(f"{g}\n")
        with (tmp_path / "barcodes.tsv").open("w", encoding="utf-8") as fh:
            for c in adata_10k.obs_names:
                fh.write(f"{c}\n")
        sets_tsv = tmp_path / "hallmark.tsv"
        with sets_tsv.open("w", encoding="utf-8") as fh:
            for name, genes in zip(set_names, str_sets):
                fh.write(f"{name}\t" + "\t".join(genes) + "\n")
        r_out_json = tmp_path / "r_10k.json"
        subprocess.run(
            ["Rscript", str(BENCH_DIR / "r_rigor_check.R"), "pbmc10k_sparse", str(tmp_path), str(sets_tsv), str(r_out_json)],
            check=True,
            capture_output=True,
            text=True,
        )
        r_bench = json.loads(r_out_json.read_text(encoding="utf-8"))
        r_uc_df = pd.read_csv(tmp_path / "r_ucell_10k.csv", index_col=0)
        r_uc_cols = [f"{name}_UCell" for name in set_names]
        r_uc_mat = r_uc_df.loc[adata_10k.obs_names, r_uc_cols].to_numpy(dtype=np.float64)

    # Per-pathway across-cell Spearman correlation
    def pathway_spearman(A: np.ndarray, B: np.ndarray) -> dict:
        rhos = [float(spearmanr(A[:, j], B[:, j]).statistic) for j in range(len(set_names))]
        return {
            "median": float(np.median(rhos)),
            "min": float(np.min(rhos)),
            "max": float(np.max(rhos)),
        }

    res = {
        "dataset_shape": [int(adata_10k.n_obs), int(adata_10k.n_vars)],
        "nnz": int(X_csr.nnz),
        "n_sets": len(set_names),
        "decoupler_aucell": {
            "cold_jit_first_s": float(dc_auc_cold_s),
            "warmed": dc_auc_warm,
        },
        "decoupler_zscore": {
            "cold_jit_first_s": float(dc_z_cold_s),
            "warmed": dc_z_warm,
        },
        "sclazy_aucell_1t": sl_auc,
        "sclazy_jasmine_1t": sl_jas,
        "sclazy_zscore_dense_1t": sl_z_dense,
        "sclazy_zscore_sparse_1t": sl_z_sparse,
        "sclazy_rank_family_3methods_1t": sl_stream_1t,
        "sclazy_rank_family_3methods_4t": sl_stream_4t,
        "pyucell_scipy_avg_1t": uc_scipy,
        "pyucell_torch_min_1t": uc_torch,
        "r_native_sparse_1t": r_bench,
        "speedups": {
            "sclazy_aucell_vs_warmed_decoupler_aucell": float(dc_auc_warm["median_s"] / sl_auc["median_s"]),
            "sclazy_zscore_dense_vs_warmed_decoupler_zscore": float(dc_z_warm["median_s"] / sl_z_dense["median_s"]),
            "sclazy_zscore_sparse_vs_warmed_decoupler_zscore": float(dc_z_warm["median_s"] / sl_z_sparse["median_s"]),
            "sclazy_aucell_vs_r_aucell_sparse": float(r_bench["r_aucell_sparse_s"] / sl_auc["median_s"]),
            "sclazy_aucell_vs_r_ucell_sparse": float(r_bench["r_ucell_sparse_s"] / sl_auc["median_s"]),
            "sclazy_aucell_vs_pyucell_scipy": float(uc_scipy["median_s"] / sl_auc["median_s"]),
            "sclazy_aucell_vs_pyucell_torch": float(uc_torch["median_s"] / sl_auc["median_s"]),
        },
        "per_pathway_across_cell_spearman": {
            "r_ucell_vs_pyucell_scipy": pathway_spearman(r_uc_mat, res_uc_scipy),
            "r_ucell_vs_sclazy_aucell": pathway_spearman(r_uc_mat, res_auc),
            "r_ucell_vs_sclazy_jasmine": pathway_spearman(r_uc_mat, res_jas),
            "pyucell_scipy_vs_sclazy_aucell": pathway_spearman(res_uc_scipy, res_auc),
            "pyucell_scipy_vs_sclazy_jasmine": pathway_spearman(res_uc_scipy, res_jas),
        },
    }
    print(f"  decoupler AUCell: cold={dc_auc_cold_s:.3f}s, warmed median={dc_auc_warm['median_s']:.3f}s ({dc_auc_warm['times_s']})")
    print(f"  decoupler zscore: cold={dc_z_cold_s:.3f}s, warmed median={dc_z_warm['median_s']:.3f}s ({dc_z_warm['times_s']})")
    print(f"  scLazy AUCell={sl_auc['median_s']:.3f}s (vs warmed decoupler: {res['speedups']['sclazy_aucell_vs_warmed_decoupler_aucell']:.2f}x)")
    print(f"  scLazy zscore dense={sl_z_dense['median_s']:.3f}s, sparse={sl_z_sparse['median_s']:.3f}s")
    print(f"  R sparse (1c): AUCell={r_bench['r_aucell_sparse_s']:.3f}s, UCell={r_bench['r_ucell_sparse_s']:.3f}s")
    print(f"  pyucell (1t): SciPy={uc_scipy['median_s']:.3f}s, Torch={uc_torch['median_s']:.3f}s")
    print(f"  Spearman(R_UCell vs pyucell_scipy)={res['per_pathway_across_cell_spearman']['r_ucell_vs_pyucell_scipy']['median']:.4f}")
    print(f"  Spearman(R_UCell vs scLazy AUCell)={res['per_pathway_across_cell_spearman']['r_ucell_vs_sclazy_aucell']['median']:.4f}")
    print(f"  Spearman(R_UCell vs scLazy JASMINE)={res['per_pathway_across_cell_spearman']['r_ucell_vs_sclazy_jasmine']['median']:.4f}")
    return res


def main():
    results = {
        "pbmc3k_r_exact": check_pbmc3k_r_exact_and_vam(),
        "pbmc10k_competitors": check_pbmc10k_competitors(),
    }
    out_path = BENCH_DIR / "sclazy_rigor_results.json"
    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
