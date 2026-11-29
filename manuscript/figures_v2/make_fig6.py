"""Generate Fig. 6: Real 10x PBMC-10k + MSigDB Hallmark head-to-head vs decoupler (A)
and NK-cell biological case study on annotated PBMC (B: pathway heatmap across immune lineages,
C: SharedCellGraph Hotspot & Moran's I highlighting cytotoxic NK markers).
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RW_PATH = ROOT / "benchmarks" / "sclazy_real_world_results.json"
NPZ_PATH = ROOT / "benchmarks" / "nk_case_study_plotdata.npz"
OUT_DIR = Path(__file__).resolve().parent

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
})


def main() -> None:
    rw = json.loads(RW_PATH.read_text(encoding="utf-8"))
    npz = np.load(NPZ_PATH, allow_pickle=True)

    p10k = rw["real_pbmc10k_decoupler"]
    nk = rw["nk_cell_case_study"]

    fig, (ax1, ax2, ax3) = plt.subplots(
        1, 3, figsize=(16.5, 4.8), gridspec_kw={"width_ratios": [1.05, 1.35, 1.05]}
    )

    # Panel A: Head-to-head on REAL PBMC-10k (11,537 cells x 5,154 genes, 50 real Hallmark sets)
    tasks = [
        ("AUCell\n(vs decoupler)", p10k["AUCell_vs_decoupler"]["decoupler"]["median_s"], p10k["AUCell_vs_decoupler"]["sclazy"]["median_s"], p10k["AUCell_vs_decoupler"]["speedup"]),
        ("z-score\n(vs decoupler)", p10k["zscore_vs_decoupler"]["decoupler"]["median_s"], p10k["zscore_vs_decoupler"]["sclazy"]["median_s"], p10k["zscore_vs_decoupler"]["speedup"]),
        ("AddModuleScore\n(vs Scanpy)", p10k["AddModuleScore_vs_Scanpy"]["scanpy"]["median_s"], p10k["AddModuleScore_vs_Scanpy"]["sclazy"]["median_s"], p10k["AddModuleScore_vs_Scanpy"]["speedup"]),
        ("FamB Streaming\n(3 methods)", p10k["FamilyB_streaming_real10k"]["independent"]["median_s"], p10k["FamilyB_streaming_real10k"]["streaming"]["median_s"], p10k["FamilyB_streaming_real10k"]["speedup"]),
    ]
    x = np.arange(len(tasks))
    w = 0.34
    base_t = [t[1] for t in tasks]
    fast_t = [t[2] for t in tasks]
    spds = [t[3] for t in tasks]

    ax1.bar(x - w / 2, base_t, w, label="Baseline / Independent", color="#999999")
    ax1.bar(x + w / 2, fast_t, w, label="scLazy", color="#1B9E77")
    ax1.set_yscale("log")
    ax1.set_ylim(0.3, 120)
    ax1.set_xticks(x)
    ax1.set_xticklabels([t[0] for t in tasks], fontsize=7.5)
    ax1.set_ylabel("Median runtime (s, log scale)")
    ax1.set_title("A. Real PBMC-10k + Hallmark (1 thread)")
    ax1.legend(frameon=False, fontsize=8, loc="upper left")
    for xi, ft, sp in zip(x, fast_t, spds):
        ax1.text(xi + w / 2 + 0.03, ft * 1.18, f"{sp:.1f}×", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#1B9E77")

    # Panel B: NK-enriched real MSigDB Hallmark pathway activity heatmap across 8 PBMC lineages
    ct_order = nk["ct_order"]
    ct_short = ["NK", "CD8 T", "CD4 T", "B", "CD14\nMono", "FCGR3A\nMono", "DC", "Mega"]
    top_pws = nk["top_nk_pathways"][:7]
    pw_labels = [
        p.replace("HALLMARK_", "").replace("_", " ").title().replace("Mtorc1", "mTORC1").replace("Pi3K Akt Mtor", "PI3K-AKT-mTOR")
        for p in top_pws
    ]
    heat = np.array([[nk["ct_means_aucell_z"][pw][ct] for ct in ct_order] for pw in top_pws])

    im = ax2.imshow(heat, cmap="RdBu_r", vmin=-1.3, vmax=1.3, aspect="auto")
    ax2.set_xticks(np.arange(len(ct_short)))
    ax2.set_xticklabels(ct_short, fontsize=8)
    ax2.set_yticks(np.arange(len(pw_labels)))
    ax2.set_yticklabels(pw_labels, fontsize=8)
    ax2.set_title("B. Real Hallmark activity (NK-enriched, AUCell Z)")
    # Highlight NK column with a clean frame
    rect = plt.Rectangle((-0.5, -0.5), 1.0, len(top_pws), fill=False, edgecolor="#D95F02", linewidth=2.0)
    ax2.add_patch(rect)
    cbar = fig.colorbar(im, ax=ax2, fraction=0.04, pad=0.03)
    cbar.set_label("Mean pathway Z-score", fontsize=8)
    cbar.ax.tick_params(labelsize=7.5)

    # Panel C: Hotspot C vs NK mean expression across all 4,627 genes, highlighting NK cytotoxic markers
    hs_C = npz["hs_C"]
    mi_I = npz["mi_I"]
    gnames = npz["gene_names"].tolist()
    nk_tbl = nk["nk_marker_graph_stats"]

    valid = np.isfinite(hs_C) & np.isfinite(mi_I)
    ax3.scatter(hs_C[valid], mi_I[valid], s=6, alpha=0.25, color="#999999", edgecolors="none", label="All 4,627 genes")

    hi_genes = [r for r in nk_tbl if r["gene"] in {"NKG7", "GZMB", "CST7", "FCGR3A", "PRF1", "GNLY"}]
    hx = [r["Hotspot_C"] for r in hi_genes]
    hy = [r["Morans_I"] for r in hi_genes]
    ax3.scatter(hx, hy, s=42, color="#D95F02", zorder=4, label="NK cytotoxic markers")

    # Non-overlapping label offsets
    offsets = {
        "NKG7": (-0.18, 0.05),
        "GZMB": (0.04, -0.07),
        "CST7": (-0.21, 0.05),
        "FCGR3A": (0.05, -0.06),
        "PRF1": (-0.20, 0.06),
        "GNLY": (0.05, -0.06),
    }
    for r in hi_genes:
        dx, dy = offsets[r["gene"]]
        ax3.annotate(
            f"{r['gene']} (#{r['Hotspot_rank']})",
            xy=(r["Hotspot_C"], r["Morans_I"]),
            xytext=(r["Hotspot_C"] + dx, r["Morans_I"] + dy),
            arrowprops=dict(arrowstyle="-", color="#D95F02", lw=0.8),
            fontsize=7.8,
            fontweight="bold",
            color="#B34700",
        )
    ax3.set_xlabel("Hotspot local autocorrelation (C)")
    ax3.set_ylabel("Cliff–Ord Moran's I")
    ax3.set_xlim(-0.08, 0.98)
    ax3.set_ylim(-0.08, 0.98)
    ax3.set_title("C. Shared-graph NK marker discovery")
    ax3.legend(frameon=False, fontsize=8, loc="upper left")

    fig.tight_layout()
    for ext_f in ("png", "pdf"):
        fig.savefig(OUT_DIR / f"fig6_nk_case_study_and_decoupler.{ext_f}", bbox_inches="tight")
    plt.close(fig)
    print(f"Generated Fig. 6 in {OUT_DIR}")


if __name__ == "__main__":
    main()
