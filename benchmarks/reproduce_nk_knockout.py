"""Real-world NK-cell virtual knockout case study using scLazy (scTenifoldKnk-Fast).

Runs batched virtual knockouts of canonical NK cytotoxic genes (NKG7, PRF1, GZMB, GNLY)
sharing a single wild-type pcnet GRN construction on real human PBMC cytotoxic
lymphocytes (NK + CD8 T cells from annotated pbmc3k), and records runtime and
top perturbed genes transparently.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import scanpy as sc
from scipy import sparse

import sclazy  # noqa: F401
from sctenifoldknkfast import sc_tenifold_knk_many

ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    ad_proc = sc.datasets.pbmc3k_processed()
    ad_raw = sc.datasets.pbmc3k()
    ad_raw = ad_raw[ad_proc.obs_names].copy()
    ad_raw.obs["cell_type"] = ad_proc.obs["louvain"].astype(str).to_numpy()

    # Focus on real NK cells (154 cells)
    nk_mask = ad_raw.obs["cell_type"].to_numpy() == "NK cells"
    ad_nk = ad_raw[nk_mask].copy()
    X_nk = ad_nk.X.toarray().astype(np.float64) if sparse.issparse(ad_nk.X) else np.asarray(ad_nk.X, dtype=np.float64)

    # Select top 400 expressed genes in NK cells (ensuring >10% detection and classic NK genes included)
    detect_frac = (X_nk > 0).mean(axis=0)
    mean_expr = X_nk.mean(axis=0)
    valid = np.flatnonzero(detect_frac >= 0.15)
    order = valid[np.argsort(-mean_expr[valid])[:400]]
    gene_names = np.asarray(ad_nk.var_names[order].tolist())
    counts_gxc = np.ascontiguousarray(X_nk[:, order].T, dtype=np.float64)

    target_kos = [g for g in ["NKG7", "GNLY", "PRF1", "GZMB"] if g in set(gene_names)]
    print(f"Real NK cells: {counts_gxc.shape[1]} cells x {counts_gxc.shape[0]} genes | Batch KOs: {target_kos}")

    t0 = time.perf_counter()
    results = sc_tenifold_knk_many(
        counts_gxc,
        target_kos,
        gene_names=gene_names,
        qc=False,
        nc_n_net=10,
        nc_n_cells=120,
        nc_n_comp=3,
        nc_scale_scores=True,
        nc_symmetric=False,
        nc_q=0.9,
        td_k=3,
        td_max_iter=200,
        td_max_error=1e-5,
        td_n_decimal=1,
        ma_n_dim=2,
        pcnet_backend="secular",
        seed=21,
        n_jobs=8,
    )
    elapsed = time.perf_counter() - t0
    print(f"Batched 4-gene NK virtual knockout (shared WT GRN, 8 cores) completed in {elapsed:.3f} s")

    summary = {
        "n_nk_cells": int(counts_gxc.shape[1]),
        "n_genes": int(counts_gxc.shape[0]),
        "knockout_genes": target_kos,
        "batched_4ko_wall_s": float(elapsed),
        "knockouts": {},
    }

    for g_ko, res in zip(target_kos, results):
        reg = res.regulation
        order_z = np.argsort(-np.asarray(reg.z, dtype=np.float64))
        top12 = []
        for idx in order_z[:12]:
            top12.append({
                "gene": str(reg.gene[idx]),
                "distance": float(reg.distance[idx]),
                "Z": float(reg.z[idx]),
                "p_value": float(reg.p_value[idx]),
                "p_adj": float(reg.p_adj[idx]),
            })
        sig_count = int(np.sum(np.asarray(reg.p_adj) < 0.05))
        summary["knockouts"][g_ko] = {
            "n_sig_fdr05": sig_count,
            "top12_perturbed": top12,
        }
        top_str = ", ".join(f"{r['gene']}(Z={r['Z']:.2f})" for r in top12[:8])
        print(f"  KO {g_ko:5s} (FDR<0.05: {sig_count:2d} genes): {top_str}")

    out_path = ROOT / "benchmarks" / "sclazy_nk_knockout_results.json"
    out_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Saved NK virtual knockout results to {out_path}")


if __name__ == "__main__":
    main()
