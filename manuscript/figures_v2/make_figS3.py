"""Generate Supplementary Fig. S3 (2x2 layout):
10x Visium V1_Human_Lymph_Node Spatial Transcriptomics Single-Graph Sharing Validation.
A. Spatial expression of germinal-center / FDC marker FDCSP (Moran's I = 0.694, Z = 76.0)
B. Spatial expression of T-cell zone chemokine CCL21 (Moran's I = 0.684, Z = 74.9)
C. Canonical lymph-node anatomical markers (Moran's I & Hotspot Z vs spatial permutation null q99)
D. VISION spatial consistency across 50 real MSigDB Hallmark pathways vs within-slice permutation null
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

ROOT = Path(__file__).resolve().parents[2]
VIS_DIR = ROOT / "data" / "visium_lymph_node"
RES_PATH = ROOT / "benchmarks" / "sclazy_visium_perturb_results.json"
OUT_DIR = Path(__file__).resolve().parent

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.2,
    "axes.titlesize": 10.2,
    "axes.labelsize": 9.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
})


def main() -> None:
    res = json.loads(RES_PATH.read_text(encoding="utf-8"))["visium_lymph_node"]

    # Load spatial coordinates & normalized expression for FDCSP and CCL21
    adata = sc.read_10x_h5(VIS_DIR / "filtered_feature_bc_matrix.h5")
    adata.var_names_make_unique()
    pos = pd.read_csv(
        VIS_DIR / "spatial" / "tissue_positions_list.csv",
        header=None,
        names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"],
    ).set_index("barcode")
    coords_df = pos.loc[adata.obs_names]
    px_x = coords_df["pxl_col"].to_numpy(dtype=np.float64)
    px_y = coords_df["pxl_row"].to_numpy(dtype=np.float64)

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    def get_expr(gene: str) -> np.ndarray:
        v = adata[:, gene].X
        return v.toarray().ravel() if sparse.issparse(v) else np.asarray(v).ravel()

    expr_fdcsp = get_expr("FDCSP")
    expr_ccl21 = get_expr("CCL21")

    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(13.2, 9.6))

    # Panel A: FDCSP spatial map (germinal centers / B-cell follicles)
    ord_a = np.argsort(expr_fdcsp)
    sc1 = ax1.scatter(
        px_x[ord_a], px_y[ord_a], c=expr_fdcsp[ord_a],
        cmap="magma_r", s=8, linewidths=0, vmin=0, vmax=np.quantile(expr_fdcsp, 0.995)
    )
    ax1.invert_yaxis()
    ax1.set_aspect("equal")
    ax1.set_xticks([])
    ax1.set_yticks([])
    for sp in ax1.spines.values():
        sp.set_visible(False)
    ax1.set_title("A. Germinal-center marker FDCSP (Moran's I = 0.694, Z = 76.0)")
    cb1 = fig.colorbar(sc1, ax=ax1, fraction=0.04, pad=0.02)
    cb1.set_label("log1p(CP10k)", fontsize=8.2)
    cb1.ax.tick_params(labelsize=7.5)

    # Panel B: CCL21 spatial map (T-cell zone / paracortex)
    ord_b = np.argsort(expr_ccl21)
    sc2 = ax2.scatter(
        px_x[ord_b], px_y[ord_b], c=expr_ccl21[ord_b],
        cmap="viridis", s=8, linewidths=0, vmin=0, vmax=np.quantile(expr_ccl21, 0.995)
    )
    ax2.invert_yaxis()
    ax2.set_aspect("equal")
    ax2.set_xticks([])
    ax2.set_yticks([])
    for sp in ax2.spines.values():
        sp.set_visible(False)
    ax2.set_title("B. T-cell zone chemokine CCL21 (Moran's I = 0.684, Z = 74.9)")
    cb2 = fig.colorbar(sc2, ax=ax2, fraction=0.04, pad=0.02)
    cb2.set_label("log1p(CP10k)", fontsize=8.2)
    cb2.ax.tick_params(labelsize=7.5)

    # Panel C: 12 canonical lymph-node microanatomical markers (Moran's I & Hotspot Z)
    markers = sorted(res["lymph_node_markers"], key=lambda r: r["morans_I"], reverse=True)
    m_genes = [r["gene"] for r in markers]
    m_I = [r["morans_I"] for r in markers]
    m_Z = [r["hotspot_Z"] for r in markers]
    zone_map = {
        "FDCSP": "GC / B-follicle", "CR2": "GC / B-follicle", "CXCL13": "GC / B-follicle",
        "MS4A1": "GC / B-follicle", "BCL6": "GC / B-follicle",
        "CCL21": "T-cell zone", "CCL19": "T-cell zone", "CCR7": "T-cell zone", "CD3D": "T-cell zone",
        "IGHG1": "Plasma / Medulla", "JCHAIN": "Plasma / Medulla", "MZB1": "Plasma / Medulla",
    }
    color_map = {
        "GC / B-follicle": "#D95F02",
        "T-cell zone": "#1B9E77",
        "Plasma / Medulla": "#7570B3",
    }
    m_colors = [color_map[zone_map[g]] for g in m_genes]
    yc = np.arange(len(m_genes))
    ax3.barh(yc, m_I, height=0.62, color=m_colors)
    null_q99_I = res["spatial_summary"]["rand200_null_moran_I_q99"]
    ax3.axvline(null_q99_I, color="#333333", linestyle="--", linewidth=1.2, label=f"Perm. null q99 ({null_q99_I:.3f})")
    ax3.set_yticks(yc)
    ax3.set_yticklabels(m_genes, fontsize=8.4)
    ax3.invert_yaxis()
    ax3.set_xlim(0, 0.92)
    ax3.set_xlabel("Spatial Moran's I (shared 6-NN physical graph)")
    ax3.set_title("C. Microanatomical markers (19,813 genes, max err ≤ 2.5e-15)")
    for yi, iv, zv in zip(yc, m_I, m_Z):
        ax3.text(iv + 0.015, yi, f"I={iv:.2f} | HS Z={zv:.1f}", va="center", ha="left", fontsize=7.5)

    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    handles_c = [
        Patch(facecolor="#D95F02", label="GC / B-follicle"),
        Patch(facecolor="#1B9E77", label="T-cell zone"),
        Patch(facecolor="#7570B3", label="Plasma / Medulla"),
        Line2D([0], [0], color="#333333", linestyle="--", lw=1.2, label=f"Perm. null q99 ({null_q99_I:.3f})"),
    ]
    ax3.legend(handles=handles_c, frameon=False, fontsize=7.6, loc="lower right")

    # Panel D: Top 10 VISION spatially consistent Hallmark pathways vs permutation null
    top_v = res["top10_vision_hallmarks"]
    v_names = [
        r["pathway"].replace("_", " ").title().replace("Tnfa", "TNFα").replace("Nfkb", "NF-κB").replace("Myc", "MYC").replace("E2F", "E2F")
        for r in top_v
    ]
    v_vals = [r["consistency"] for r in top_v]
    yd = np.arange(len(v_names))
    ax4.barh(yd, v_vals, height=0.60, color="#0072B2")
    null_q99_v = res["spatial_summary"]["vision_null_q99"]
    med_v = res["spatial_summary"]["vision_hallmark_median"]
    ax4.axvline(null_q99_v, color="#333333", linestyle="--", linewidth=1.2, label=f"Perm. null q99 ({null_q99_v:.3f})")
    ax4.axvline(med_v, color="#D95F02", linestyle=":", linewidth=1.4, label=f"50-Hallmark median ({med_v:.3f})")
    ax4.set_yticks(yd)
    ax4.set_yticklabels(v_names, fontsize=8.0)
    ax4.invert_yaxis()
    ax4.set_xlim(0, 0.72)
    ax4.set_xlabel("VISION spatial consistency (1 - Geary's C)")
    ax4.set_title("D. Hallmark spatial consistency (50/50 sig., err = 4.3e-15)")
    for yi, vv in zip(yd, v_vals):
        ax4.text(vv + 0.008, yi, f"{vv:.3f}", va="center", ha="left", fontsize=7.6)
    ax4.legend(frameon=False, fontsize=7.6, loc="lower right")

    fig.tight_layout(h_pad=2.0, w_pad=2.4)
    for ext_f in ("png", "pdf"):
        fig.savefig(OUT_DIR / f"figS3_visium_spatial_lymph_node.{ext_f}", bbox_inches="tight")
    plt.close(fig)
    print(f"Generated 2x2 Fig. S3 in {OUT_DIR}")


if __name__ == "__main__":
    main()
