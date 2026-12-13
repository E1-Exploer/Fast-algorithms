"""Generate Fig. 6 (2x2 layout):
A. Real 10x PBMC-10k + MSigDB Hallmark head-to-head vs decoupler & Scanpy
B. NK-enriched real Hallmark pathway heatmap across 8 PBMC immune lineages
C. Shared-graph Hotspot & Moran's I highlighting NK cytotoxic markers
D. Real NK-cell batched scTenifoldKnk virtual knockout (NKG7, GNLY, PRF1, GZMB; 0.43 s total)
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
RIGOR_PATH = ROOT / "benchmarks" / "sclazy_rigor_results.json"
KO_PATH = ROOT / "benchmarks" / "sclazy_nk_cd226_results.json"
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
    rig = json.loads(RIGOR_PATH.read_text(encoding="utf-8"))["pbmc10k_competitors"]
    ko = json.loads(KO_PATH.read_text(encoding="utf-8"))
    npz = np.load(NPZ_PATH, allow_pickle=True)

    p10k = rw["real_pbmc10k_decoupler"]
    nk = rw["nk_cell_case_study"]

    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(12.6, 8.6))

    # Panel A: Head-to-head on REAL PBMC-10k (11,537 cells x 5,154 genes, 50 real Hallmark sets)
    # Using warmed steady-state decoupler 2.1.4 timings from sclazy_rigor_results.json
    tasks = [
        ("AUCell\n(vs warmed\ndecoupler)", rig["decoupler_aucell"]["warmed"]["median_s"], rig["sclazy_aucell_1t"]["median_s"], rig["speedups"]["sclazy_aucell_vs_warmed_decoupler_aucell"]),
        ("z-score\n(vs warmed\ndecoupler)", rig["decoupler_zscore"]["warmed"]["median_s"], rig["sclazy_zscore_dense_1t"]["median_s"], rig["speedups"]["sclazy_zscore_dense_vs_warmed_decoupler_zscore"]),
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
    ax1.set_xticklabels([t[0] for t in tasks], fontsize=8.2)
    ax1.set_ylabel("Median runtime (s, log scale)")
    ax1.set_title("A. Real PBMC-10k + MSigDB Hallmark (1 thread)")
    ax1.legend(frameon=False, fontsize=8.5, loc="upper left")
    for xi, ft, sp in zip(x, fast_t, spds):
        ax1.text(xi + w / 2 + 0.02, ft * 1.18, f"{sp:.1f}×", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#1B9E77")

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
    rect = plt.Rectangle((-0.5, -0.5), 1.0, len(top_pws), fill=False, edgecolor="#D95F02", linewidth=2.0)
    ax2.add_patch(rect)
    cbar = fig.colorbar(im, ax=ax2, fraction=0.04, pad=0.03)
    cbar.set_label("Mean pathway Z-score", fontsize=8)
    cbar.ax.tick_params(labelsize=7.5)

    # Panel C: Shared-graph Hotspot C vs Moran's I across all 4,627 genes
    hs_C = npz["hs_C"]
    mi_I = npz["mi_I"]
    nk_tbl = nk["nk_marker_graph_stats"]

    valid = np.isfinite(hs_C) & np.isfinite(mi_I)
    ax3.scatter(hs_C[valid], mi_I[valid], s=7, alpha=0.25, color="#999999", edgecolors="none", label="All 4,627 genes")

    hi_genes = [r for r in nk_tbl if r["gene"] in {"NKG7", "GZMB", "CST7", "FCGR3A", "PRF1", "GNLY"}]
    hx = [r["Hotspot_C"] for r in hi_genes]
    hy = [r["Morans_I"] for r in hi_genes]
    ax3.scatter(hx, hy, s=46, color="#D95F02", zorder=4, label="NK cytotoxic markers")

    offsets = {
        "NKG7": (-0.20, 0.05),
        "GZMB": (0.04, -0.07),
        "CST7": (-0.22, 0.05),
        "FCGR3A": (0.05, -0.06),
        "PRF1": (-0.21, 0.06),
        "GNLY": (0.05, -0.06),
    }
    for r in hi_genes:
        dx, dy = offsets[r["gene"]]
        ax3.annotate(
            f"{r['gene']} (#{r['Hotspot_rank']})",
            xy=(r["Hotspot_C"], r["Morans_I"]),
            xytext=(r["Hotspot_C"] + dx, r["Morans_I"] + dy),
            arrowprops=dict(arrowstyle="-", color="#D95F02", lw=0.8),
            fontsize=8.0,
            fontweight="bold",
            color="#B34700",
        )
    ax3.set_xlabel("Hotspot local autocorrelation (C)")
    ax3.set_ylabel("Cliff–Ord Moran's I")
    ax3.set_xlim(-0.08, 0.98)
    ax3.set_ylim(-0.08, 0.98)
    ax3.set_title("C. Shared-graph NK marker discovery")
    ax3.legend(frameon=False, fontsize=8.5, loc="upper left")

    # Panel D: Real CD16+ CD56-dim NK-cell CD226 virtual knockout (CELLxGENE, 687 cells)
    cd226_top = ko["top15_perturbed"][:8]
    genes_d = [r["gene"] for r in cd226_top][::-1]
    z_d = [r["Z"] for r in cd226_top][::-1]
    padj_d = [r["p_adj"] for r in cd226_top][::-1]
    colors_d = [
        "#D95F02" if g == "CD226" else ("#1B9E77" if g in {"JUN", "JUNB", "CD69", "FOS", "DUSP1"} else "#8DA0CB")
        for g in genes_d
    ]
    yd = np.arange(len(genes_d))
    bars_d = ax4.barh(yd, z_d, color=colors_d, height=0.65)
    ax4.set_yticks(yd)
    ax4.set_yticklabels(genes_d, fontsize=8.5)
    ax4.set_xlim(0, 5.4)
    ax4.set_xlabel("Perturbation Z-score (CD226 virtual knockout)")
    ax4.set_title(f"D. CD16+ CD56-dim NK CD226 KO ({ko['wall_s_8cores']:.2f} s, 8c)")
    for b, zv, pv in zip(bars_d, z_d, padj_d):
        star = " ***" if pv < 1e-3 else (" *" if pv < 0.05 else "")
        ax4.text(zv + 0.08, b.get_y() + b.get_height() / 2, f"{zv:.2f}{star}", va="center", ha="left", fontsize=8, fontweight=("bold" if star else "normal"))

    from matplotlib.patches import Patch
    handles_d = [
        Patch(facecolor="#D95F02", label="KO target (CD226)"),
        Patch(facecolor="#1B9E77", label="AP-1 / NK activation"),
        Patch(facecolor="#8DA0CB", label="Other early-response"),
    ]
    ax4.legend(handles=handles_d, frameon=False, fontsize=7.8, loc="lower right")

    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig6_nk_case_study_and_decoupler.png", bbox_inches="tight", pad_inches=0.1)
    fig.savefig(OUT_DIR / "fig6_nk_case_study_and_decoupler.pdf", bbox_inches="tight", pad_inches=0.65)
    plt.close(fig)
    print(f"Generated 2x2 Fig. 6 in {OUT_DIR}")


if __name__ == "__main__":
    main()
