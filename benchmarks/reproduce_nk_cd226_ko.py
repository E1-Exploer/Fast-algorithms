"""Reproducible CD226 (DNAM-1) virtual knockout on human CD16+ CD56-dim NK cells.

Uses the public CZ CELLxGENE human T, NK and ILC atlas
(https://datasets.cellxgene.cziscience.com/03a99fe4-e8ce-47c6-b912-d088271cc319.h5ad)
to run `scTenifoldKnk` virtual knockout of `CD226` on mature cytotoxic
CD16+ CD56-dim NK cells (n = 687) via `scLazy` (`pcnet_backend="secular"`).
"""

from __future__ import annotations

import json
import time
import urllib.request
from pathlib import Path

import anndata as ad
import numpy as np
from scipy import sparse

import sclazy  # noqa: F401
from sctenifoldknkfast import sc_tenifold_knk

ROOT = Path(__file__).resolve().parents[1]
H5AD = ROOT / "data" / "cellxgene_nk_ilc.h5ad"
URL = "https://datasets.cellxgene.cziscience.com/03a99fe4-e8ce-47c6-b912-d088271cc319.h5ad"


def main() -> None:
    H5AD.parent.mkdir(parents=True, exist_ok=True)
    if not H5AD.exists():
        req = urllib.request.Request(URL, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=180) as r, open(H5AD, "wb") as f:
            while True:
                chunk = r.read(1024 * 1024)
                if not chunk:
                    break
                f.write(chunk)

    adata = ad.read_h5ad(H5AD)
    gene_syms = adata.var["feature_name"].astype(str).to_numpy()
    cd_i = int(np.where(gene_syms == "CD226")[0][0])
    X_src = adata.raw.X if adata.raw is not None and adata.raw.X.shape == adata.X.shape else adata.X
    X_csr = X_src.tocsr() if sparse.issparse(X_src) else sparse.csr_matrix(X_src)

    ct_col = adata.obs["cell_type"].astype(str)
    m_dim = (ct_col == "CD16-positive, CD56-dim natural killer cell, human").to_numpy()
    m_bri = (ct_col == "CD16-negative, CD56-bright natural killer cell, human").to_numpy()

    cd_all = X_csr[:, cd_i].toarray().ravel()
    dim_pct = float(100.0 * (cd_all[m_dim] > 0).mean())
    bri_pct = float(100.0 * (cd_all[m_bri] > 0).mean())

    X_dim = X_csr[m_dim].toarray().astype(np.float64)
    if not np.allclose(X_dim[:20, :20], np.round(X_dim[:20, :20])):
        X_dim = np.expm1(np.maximum(X_dim, 0.0))

    detect = (X_dim > 0).mean(axis=0)
    means = X_dim.mean(axis=0)
    non_ribo = np.array([not (g.startswith("RPL") or g.startswith("RPS") or g.startswith("MT-")) for g in gene_syms])
    cand = np.flatnonzero((detect >= 0.10) & non_ribo)
    top_idx = cand[np.argsort(-means[cand])[:499]].tolist()
    if cd_i not in top_idx:
        top_idx.append(cd_i)
    top_idx = sorted(set(top_idx))
    _, up = np.unique(gene_syms[top_idx], return_index=True)
    top_idx = [top_idx[p] for p in np.sort(up)]
    sub_g = gene_syms[top_idx]
    counts = np.ascontiguousarray(X_dim[:, top_idx].T, dtype=np.float64)
    counts = counts[:, counts.sum(axis=0) > 0]

    t0 = time.perf_counter()
    res = sc_tenifold_knk(
        counts,
        gene_ko="CD226",
        gene_names=sub_g,
        qc=False,
        nc_n_net=10,
        nc_n_cells=400,
        nc_n_comp=3,
        nc_q=0.9,
        td_k=3,
        td_max_iter=300,
        td_n_decimal=3,
        ma_n_dim=2,
        pcnet_backend="secular",
        seed=21,
        n_jobs=8,
    )
    dt = time.perf_counter() - t0
    reg = res.regulation
    ord_z = np.argsort(-np.asarray(reg.z))

    top15 = []
    for idx in ord_z[:15]:
        top15.append({
            "gene": str(reg.gene[idx]),
            "distance": float(reg.distance[idx]),
            "Z": float(reg.z[idx]),
            "p_value": float(reg.p_value[idx]),
            "p_adj": float(reg.p_adj[idx]),
        })

    out = {
        "dataset": "CZ CELLxGENE T, NK and ILC (03a99fe4-e8ce-47c6-b912-d088271cc319)",
        "n_dim_nk_cells": int(counts.shape[1]),
        "n_bright_nk_cells": int(m_bri.sum()),
        "n_genes": int(counts.shape[0]),
        "cd226_detect_pct_dim_nk": dim_pct,
        "cd226_detect_pct_bright_nk": bri_pct,
        "wall_s_8cores": float(dt),
        "n_sig_fdr05": int(np.sum(np.asarray(reg.p_adj) < 0.05)),
        "top15_perturbed": top15,
    }
    out_path = ROOT / "benchmarks" / "sclazy_nk_cd226_results.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Saved CD226 KO results ({dt:.3f}s, FDR<0.05: {out['n_sig_fdr05']}) to {out_path}")


if __name__ == "__main__":
    main()
