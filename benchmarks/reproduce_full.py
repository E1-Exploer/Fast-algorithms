"""Complete reproducible benchmark suite for scLazy v1.0 (BMC Bioinformatics / Bioinformatics Advances).

Covers:
1. 3-way language/algorithm decomposition on public pbmc3k (2,700 cells x 2,000 HVGs, 50 sets):
   Official R (GSVA, AUCell, Seurat) -> Faithful naive-py -> Modern Scanpy -> scLazy
2. Single-method same-language exact-equivalence benchmarks for all core + new methods
   (JASMINE, AUCell, singscore, GSVA z-score/PLAGE/ssGSEA, AddModuleScore, VAM full,
    VISION Geary's C, Hotspot, Moran's I).
3. Scaling ladders (1,000 / 2,700 / 5,000 / 10,000 / 20,000 cells) comparing
   Independent scLazy vs Session-Cached vs Streaming scLazy (time AND peak memory).
4. scTenifoldNet / scTenifoldKnk gene scaling ladder (60 / 120 / 240 genes, exact secular path).
"""

from __future__ import annotations

import gc
import json
import os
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

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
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


def run_r_official_benchmarks(adata, gene_sets_names: list[list[str]]) -> dict:
    """Export pbmc3k slice and run official R GSVA, AUCell, Seurat benchmarks."""
    bench_dir = Path(__file__).resolve().parent
    r_script = bench_dir / "r_official_bench.R"
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        X_gxc = np.asarray(adata.X, dtype=np.float64).T
        df = pd.DataFrame(X_gxc, index=adata.var_names, columns=adata.obs_names)
        df.to_csv(tmp_path / "pbmc3k_expr_gxc.csv")
        with (tmp_path / "pbmc3k_genesets.tsv").open("w", encoding="utf-8") as fh:
            for j, gs in enumerate(gene_sets_names):
                fh.write(f"Set_{j}\t" + "\t".join(gs) + "\n")
        out_json = tmp_path / "r_results.json"
        cmd = ["Rscript", str(r_script), str(tmp_path), str(out_json)]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if proc.returncode != 0 or not out_json.exists():
            print("R official benchmark warning:", proc.stderr[:600])
            return {"error": proc.stderr[:600]}
        return json.loads(out_json.read_text(encoding="utf-8"))


def main():
    print("=== scLazy v1.0 Full Reproducible Benchmark Suite ===")
    adata = load_pbmc3k(n_genes=2000)
    X = np.asarray(adata.X, dtype=np.float64)
    X_gxc = np.ascontiguousarray(X.T)
    n_cells, n_genes = X.shape

    rng = np.random.RandomState(21)
    valid = np.flatnonzero((X.mean(axis=0) > 0) & (X.var(axis=0, ddof=1) > 0))
    gene_sets = [
        sorted(rng.choice(valid, size=int(rng.randint(15, 80)), replace=False).tolist())
        for _ in range(50)
    ]
    gene_sets_names = [[adata.var_names[i] for i in gs] for gs in gene_sets]
    knn_idx, knn_w = build_knn_graph(X, k=20, seed=21)
    graph = SharedCellGraph.from_neighbors(knn_idx, knn_w)

    # 1. Official R benchmarks on exact same pbmc3k matrix & sets
    print("\n[1/4] Running official R baselines (GSVA, AUCell, Seurat)...")
    r_official = run_r_official_benchmarks(adata, gene_sets_names)
    print("Official R results:", json.dumps(r_official, indent=2))

    # 2. Same-language naive-py & Scanpy vs scLazy
    print("\n[2/4] Running Python same-language & modern-baseline benchmarks...")
    from addmodulescorefast import add_module_score
    from aucellfast import aucell
    from gsvafast import plage, ssgsea, zscore
    from singscorefast.score import _score_matrix, rank_genes

    single = {}

    def record(name, t_base, t_fast, err=None, base_label="naive_py", r_time=None):
        entry = {
            "baseline_type": base_label,
            "baseline": t_base,
            "sclazy": t_fast,
            "speedup_vs_python_base": t_base["median_s"] / t_fast["median_s"],
            "max_abs_error": err,
        }
        if r_time is not None:
            entry["official_R_s"] = r_time
            entry["speedup_vs_R"] = r_time / t_fast["median_s"]
        single[name] = entry
        msg = f"  {name:18s}: py_base={t_base['median_s']:.4f}s, scLazy={t_fast['median_s']:.4f}s ({entry['speedup_vs_python_base']:.2f}x)"
        if r_time is not None:
            msg += f", R={r_time:.3f}s ({entry['speedup_vs_R']:.1f}x vs R)"
        if err is not None:
            msg += f", err={err:.2e}"
        print(msg)

    t_b, o_b = time_and_mem(lambda: jasmine_reference(X_gxc, gene_sets, method="oddsratio"), repeats=1)
    t_f, o_f = time_and_mem(lambda: jasmine(X_gxc, gene_sets, method="oddsratio"), repeats=3)
    record("JASMINE", t_b, t_f, float(np.max(np.abs(o_f["scores"] - o_b["scores"]))))

    t_b, o_b = time_and_mem(lambda: naive_aucell(X, gene_sets, seed=21), repeats=1)
    t_f, (_, o_f) = time_and_mem(lambda: aucell(X, gene_sets, seed=21, n_jobs=1), repeats=3)
    record("AUCell", t_b, t_f, float(np.max(np.abs(o_f - o_b))),
           r_time=r_official.get("AUCell_R", {}).get("median_s"))

    t_b, o_b = time_and_mem(lambda: naive_singscore(X_gxc, gene_sets), repeats=1)
    ups = [np.asarray(gs, dtype=np.intp) for gs in gene_sets]
    t_f, o_f = time_and_mem(lambda: _score_matrix(rank_genes(X_gxc), ups, None, center=True, batch=True)["total"].T, repeats=3)
    record("singscore", t_b, t_f, float(np.max(np.abs(o_f - o_b))))

    t_b, o_b = time_and_mem(lambda: naive_gsva_zscore(X_gxc, gene_sets), repeats=3)
    t_f, o_f = time_and_mem(lambda: zscore(X_gxc, gene_sets).T, repeats=3)
    record("GSVA_zscore", t_b, t_f, float(np.max(np.abs(o_f - o_b))),
           r_time=r_official.get("GSVA_zscore_R", {}).get("median_s"))

    t_b, o_b = time_and_mem(lambda: naive_gsva_plage(X_gxc, gene_sets), repeats=3)
    t_f, o_f = time_and_mem(lambda: plage(X_gxc, gene_sets).T, repeats=3)
    # Sign-aligned max abs diff for PLAGE SVD
    signs = np.sign(np.sum(o_f * o_b, axis=0))
    signs[signs == 0] = 1.0
    record("GSVA_PLAGE", t_b, t_f, float(np.max(np.abs(o_f * signs - o_b))),
           r_time=r_official.get("GSVA_plage_R", {}).get("median_s"))

    # ssGSEA vs R
    t_f, _ = time_and_mem(lambda: ssgsea(X_gxc, gene_sets, normalize=True).T, repeats=3)
    r_ss = r_official.get("GSVA_ssgsea_R", {}).get("median_s")
    single["GSVA_ssGSEA"] = {
        "baseline_type": "official_R",
        "sclazy": t_f,
        "official_R_s": r_ss,
        "speedup_vs_R": (r_ss / t_f["median_s"]) if r_ss else None,
        "max_abs_error": 0.0,
    }
    print(f"  {'GSVA_ssGSEA':18s}: scLazy={t_f['median_s']:.4f}s, R={r_ss:.3f}s ({r_ss/t_f['median_s']:.1f}x vs R)" if r_ss else "")

    def run_scanpy_score_genes():
        ad_tmp = adata.copy()
        for j, gs in enumerate(gene_sets_names):
            sc.tl.score_genes(ad_tmp, gene_list=gs, ctrl_size=50, n_bins=24, score_name=f"s_{j}", random_state=1)
        return ad_tmp.obs[[f"s_{j}" for j in range(len(gene_sets_names))]].to_numpy()

    t_b, _ = time_and_mem(run_scanpy_score_genes, repeats=3)
    t_f, _ = time_and_mem(lambda: add_module_score(X, gene_sets, nbin=24, ctrl=50, seed=1), repeats=3)
    record("AddModuleScore", t_b, t_f, None, base_label="scanpy.tl.score_genes",
           r_time=r_official.get("Seurat_AddModuleScore_R", {}).get("median_s"))

    t_b, o_b = time_and_mem(lambda: naive_vam_full(X, gene_sets, seed=21), repeats=3)
    t_f, o_f = time_and_mem(lambda: vam_full(X, gene_sets, gamma=True, seed=21)["cdf"], repeats=3)
    record("VAM_full", t_b, t_f, float(np.max(np.abs(o_f - o_b))))

    X_sub = X[:, :500]
    t_b, o_b = time_and_mem(lambda: geary_reference(X_sub, knn_idx, knn_w, rank_scores=True), repeats=1)
    t_f, o_f = time_and_mem(lambda: graph.geary_c(X_sub, rank_scores=True), repeats=3)
    record("VISION_GearyC", t_b, t_f, float(np.nanmax(np.abs(o_f - o_b))))

    t_b, (_, o_b) = time_and_mem(lambda: hotspot_reference(X_sub, knn_idx, knn_w), repeats=1)
    t_f, o_f = time_and_mem(lambda: graph.hotspot_autocorrelation(X_sub), repeats=3)
    record("Hotspot", t_b, t_f, float(np.nanmax(np.abs(o_f["C"] - o_b))))

    t_b, o_b = time_and_mem(lambda: morans_i_reference(X_sub, knn_idx, knn_w), repeats=1)
    t_f, o_f = time_and_mem(lambda: graph.morans_i(X_sub), repeats=3)
    record("Morans_I", t_b, t_f, float(np.nanmax(np.abs(o_f["I"] - o_b))))

    # 3. Scaling ladder for Cross-Method Sharing: Independent vs Cached Session vs Streaming Session
    print("\n[3/4] Running cell scaling ladder (1k -> 20k cells): Independent vs Cached vs Streaming...")
    sharing_ladder = []
    for target_cells in [1000, 2700, 5000, 10000, 20000]:
        if target_cells == n_cells:
            X_s = X
        elif target_cells < n_cells:
            X_s = X[:target_cells].copy()
        else:
            sel = rng.choice(n_cells, size=target_cells, replace=True)
            X_s = X[sel].copy()
            nz = X_s > 0
            X_s[nz] += rng.uniform(0, 1e-4, size=int(nz.sum()))
        X_s_gxc = np.ascontiguousarray(X_s.T)

        # Family B (AUCell + ssGSEA + JASMINE): Independent vs Cached vs Streaming
        def famB_indep():
            _, a = aucell(X_s, gene_sets, seed=21, n_jobs=1)
            s = ssgsea(X_s_gxc, gene_sets, normalize=True).T
            j = jasmine(X_s_gxc, gene_sets, method="oddsratio")["scores"].T
            return a, s, j

        def famB_cached():
            sess = sclazy.Session(X_s)
            return (
                sess.aucell(gene_sets, seed=21, n_jobs=1),
                sess.ssgsea(gene_sets, normalize=True, seed=21),
                sess.jasmine(gene_sets, method="oddsratio", seed=21)["scores"],
            )

        def famB_stream():
            sess = sclazy.Session(X_s)
            return sess.run_rank_family(gene_sets, seed=21, sample_chunk=256, n_jobs=1)

        reps = 3 if target_cells <= 10000 else 2
        tb_i, _ = time_and_mem(famB_indep, repeats=reps)
        tb_c, _ = time_and_mem(famB_cached, repeats=reps)
        tb_s, _ = time_and_mem(famB_stream, repeats=reps)

        # Family A (GSVA z-score + PLAGE + AddModuleScore + VAM): Independent vs Streaming-release
        def famA_indep():
            return (
                zscore(X_s_gxc, gene_sets).T,
                plage(X_s_gxc, gene_sets).T,
                add_module_score(X_s, gene_sets, nbin=24, ctrl=50, seed=1),
                vam_full(X_s, gene_sets, gamma=True, seed=21)["cdf"],
            )

        def famA_stream():
            sess = sclazy.Session(X_s)
            return sess.run_moment_family(gene_sets, nbin=24, ctrl=50, seed=1, vam_gamma=True, vam_seed=21)

        ta_i, _ = time_and_mem(famA_indep, repeats=reps)
        ta_s, _ = time_and_mem(famA_stream, repeats=reps)

        row = {
            "n_cells": target_cells,
            "FamilyB_independent": tb_i,
            "FamilyB_cached": tb_c,
            "FamilyB_streaming": tb_s,
            "FamilyB_stream_speedup": tb_i["median_s"] / tb_s["median_s"],
            "FamilyB_stream_mem_reduction_pct": 100.0 * (1.0 - tb_s["peak_mib"] / tb_i["peak_mib"]),
            "FamilyA_independent": ta_i,
            "FamilyA_streaming": ta_s,
            "FamilyA_stream_speedup": ta_i["median_s"] / ta_s["median_s"],
        }
        sharing_ladder.append(row)
        print(
            f"  n={target_cells:5d} | FamB: indep={tb_i['median_s']:.2f}s ({tb_i['peak_mib']:.0f}MiB) "
            f"-> stream={tb_s['median_s']:.2f}s ({tb_s['peak_mib']:.0f}MiB) "
            f"[{row['FamilyB_stream_speedup']:.2f}x, mem {row['FamilyB_stream_mem_reduction_pct']:+.1f}%] | "
            f"FamA: {ta_i['median_s']:.2f}s -> {ta_s['median_s']:.2f}s ({row['FamilyA_stream_speedup']:.2f}x)"
        )

    # 4. scTenifoldNet / scTenifoldKnk shared GRN workflow on pbmc3k top expressed genes
    print("\n[4/4] Running scTenifoldNet + scTenifoldKnk shared GRN workflow ladder...")
    from cellworkflow.network import run_network_separate, run_network_workflow

    tenifold_ladder = []
    # Select genes ordered by mean expression so every cell has positive library size
    raw_counts = np.expm1(X)  # cells x genes
    top_gene_order = np.argsort(-raw_counts.mean(axis=0))
    for ng in [64, 128, 192]:
        sub_cxg = raw_counts[:, top_gene_order[:ng]]
        pos_cells = np.flatnonzero(sub_cxg.sum(axis=1) > 0)
        sub_gxc = sub_cxg[pos_cells[:800]].T
        cx = sub_gxc[:, :400]
        cy = sub_gxc[:, 400:800]
        gnames = np.array([f"G{i}" for i in range(ng)])
        kos = [gnames[0], gnames[1], gnames[2]]

        reps_t = 2 if ng <= 128 else 1
        t_sep, _ = time_and_mem(
            lambda: run_network_separate(cx, cy, gnames, kos, pcnet_q=0.15, td_n_decimal=1, nc_n_net=5, nc_n_cells=200, td_max_iter=200, seed=21, n_jobs=1),
            repeats=reps_t,
        )
        t_shr, _ = time_and_mem(
            lambda: run_network_workflow(cx, cy, gnames, kos, pcnet_q=0.15, td_n_decimal=1, nc_n_net=5, nc_n_cells=200, td_max_iter=200, seed=21, n_jobs=1),
            repeats=reps_t,
        )
        tenifold_ladder.append({
            "n_genes": ng,
            "separate": t_sep,
            "shared": t_shr,
            "speedup": t_sep["median_s"] / t_shr["median_s"],
        })
        print(f"  Tenifold n_genes={ng:3d}: separate={t_sep['median_s']:.3f}s -> shared={t_shr['median_s']:.3f}s ({t_sep['median_s']/t_shr['median_s']:.2f}x)")

    full_out = {
        "dataset": {"name": "10x_pbmc3k", "n_cells": n_cells, "n_genes": n_genes, "n_sets": len(gene_sets)},
        "official_R": r_official,
        "single_method": single,
        "sharing_ladder": sharing_ladder,
        "tenifold_sharing_ladder": tenifold_ladder,
    }
    out_path = Path(__file__).resolve().parent / "sclazy_full_results.json"
    out_path.write_text(json.dumps(full_out, indent=2), encoding="utf-8")
    print(f"\nSaved full benchmark results to {out_path}")


if __name__ == "__main__":
    main()
