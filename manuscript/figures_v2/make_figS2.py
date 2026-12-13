"""Generate upgraded 2x2 Supplementary Fig. S2 from:
- benchmarks/sclazy_rigor_results.json (warmed decoupler, native sparse R AUCell & UCell 2.16.0, pyucell)
- benchmarks/sclazy_scale68k_competitors.json (PBMC-10k VIPER/aREA vs pyVIPER & decoupler)
- benchmarks/sclazy_68k_108k_results.json (PBMC-68k 4-method shared-sort ablation, sparse moments, 108k backed='r' OOC)
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RIGOR_PATH = ROOT / "benchmarks" / "sclazy_rigor_results.json"
COMP_PATH = ROOT / "benchmarks" / "sclazy_scale68k_competitors.json"
SCALE_PATH = ROOT / "benchmarks" / "sclazy_68k_108k_results.json"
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
    rig = json.loads(RIGOR_PATH.read_text(encoding="utf-8"))["pbmc10k_competitors"]
    vp = json.loads(COMP_PATH.read_text(encoding="utf-8"))["pbmc10k_vs_pyviper"]
    sc_d = json.loads(SCALE_PATH.read_text(encoding="utf-8"))

    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(14.4, 9.2))

    # ------------------------------------------------------------------
    # Panel A: PBMC-10k (11,537 x 5,154, 50 Hallmark) 1-thread competitors
    # ------------------------------------------------------------------
    a_labels = [
        "scLazy AUCell\n(exact, 1t)",
        "pyucell Torch\n(min, alt. est.)",
        "pyucell SciPy\n(avg, alt. est.)",
        "scLazy Stream\n(3 exact methods)",
        "decoupler AUCell\n(warmed, 1t)",
        "Native R AUCell\n(sparse, 1c)",
        "Native R UCell\n(sparse, 1c)",
    ]
    a_times = [
        rig["sclazy_aucell_1t"]["median_s"],
        rig["pyucell_torch_min_1t"]["median_s"],
        rig["pyucell_scipy_avg_1t"]["median_s"],
        rig["sclazy_rank_family_3methods_1t"]["median_s"],
        rig["decoupler_aucell"]["warmed"]["median_s"],
        rig["r_native_sparse_1t"]["r_aucell_sparse_s"],
        rig["r_native_sparse_1t"]["r_ucell_sparse_s"],
    ]
    rho_uc_auc = rig["per_pathway_across_cell_spearman"]["r_ucell_vs_sclazy_aucell"]["median"]
    a_notes = [
        "exact ref",
        f"1.27× | alt. est. (maxRank=1500)",
        f"1.29× | vs R UCell ρ=1.000",
        "3 methods < warmed decoupler!",
        f"2.08× slower than scLazy AUCell",
        f"5.71× slower (dgCMatrix)",
        f"7.89× | vs AUCell ρ={rho_uc_auc:.2f}",
    ]
    a_colors = ["#1B9E77", "#D95F02", "#E6AB02", "#0072B2", "#7570B3", "#8C564B", "#999999"]

    y_a = np.arange(len(a_labels))
    ax1.barh(y_a, a_times, height=0.60, color=a_colors)
    ax1.set_xscale("log")
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(a_labels, fontsize=8.3)
    ax1.invert_yaxis()
    ax1.set_xlim(1.5, 420.0)
    ax1.set_xlabel("Runtime on real PBMC-10k (s, log scale, 1 thread)")
    ax1.set_title("A. PBMC-10k rank competitors (warmed Python + native R)")
    for yi, tv, note in zip(y_a, a_times, a_notes):
        ax1.text(tv * 1.12, yi, f"{tv:.2f} s ({note})", va="center", ha="left", fontsize=7.6)

    # ------------------------------------------------------------------
    # Panel B: PBMC-10k + 188 CollecTRI TFs vs pyVIPER & decoupler
    # ------------------------------------------------------------------
    b_labels = [
        "scLazy AreaPlan\n(exact avg ties)",
        "pyVIPER aREA\n(SciPy avg ties)",
        "pyVIPER aREA\n(Torch ordinal)",
        "decoupler\n(dc.mt.viper)",
    ]
    b_times = [
        vp["sclazy_areaplan"]["median_s"],
        vp["pyviper_area_avg"]["median_s"],
        vp["pyviper_area_ordinal"]["median_s"],
        vp["decoupler_viper"]["median_s"],
    ]
    b_mems = [
        vp["sclazy_areaplan"]["peak_mib"],
        vp["pyviper_area_avg"]["peak_mib"],
        vp["pyviper_area_ordinal"]["peak_mib"],
        vp["decoupler_viper"]["peak_mib"],
    ]
    b_tags = [
        f"ref | {b_mems[0]:.0f} MiB",
        f"1.23× | ρ=1.000 | {b_mems[1]:.0f} MiB",
        f"1.65× | ρ={vp['concordance']['spearman_vs_pyviper_ord']:.3f} | {b_mems[2]:.0f} MiB",
        f"110.0× | ρ={vp['concordance']['spearman_vs_decoupler']:.3f} | {b_mems[3]:.0f} MiB",
    ]
    b_colors = ["#1B9E77", "#7570B3", "#E6AB02", "#999999"]

    y_b = np.arange(len(b_labels))
    ax2.barh(y_b, b_times, height=0.55, color=b_colors)
    ax2.set_xscale("log")
    ax2.set_yticks(y_b)
    ax2.set_yticklabels(b_labels, fontsize=8.3)
    ax2.invert_yaxis()
    ax2.set_xlim(1.0, 55000.0)
    ax2.set_xlabel("Runtime on 188 CollecTRI TFs (s, log scale, 1 thread)")
    ax2.set_title("B. VIPER/aREA vs. pyVIPER & decoupler (PBMC-10k)")
    for yi, tv, tag in zip(y_b, b_times, b_tags):
        ax2.text(tv * 1.18, yi, f"{tv:.2f} s ({tag})", va="center", ha="left", fontsize=7.6)

    # ------------------------------------------------------------------
    # Panel C: PBMC-68k 4-method Controlled Shared-Sorting Ablation
    # ------------------------------------------------------------------
    ab = sc_d["pbmc68k_4method_ablation"]
    m68 = sc_d["pbmc68k_sparse_moments"]
    c_labels = [
        "4 methods separate\n(chunked 256, 1t)",
        "Shared-sort 4 methods\n(run_rank_family, 1t)",
        "Shared-sort 4 methods\n(run_rank_family, 4t)",
        "Sparse AddModuleScore\n(no densification)",
        "Sparse GSVA z-score\n(no densification)",
    ]
    c_times = [
        ab["separate_1t"]["wall_s"],
        ab["shared_1t"]["wall_s"],
        ab["shared_4t"]["wall_s"],
        m68["add_module_score"]["wall_s"],
        m68["gsva_zscore"]["wall_s"],
    ]
    c_notes = [
        f"274,204 sorts | ΔRSS {ab['separate_1t']['delta_rss_mib']:.0f} MiB",
        f"{ab['speedup_shared1t_vs_separate1t']:.2f}× | 68,551 sorts (-75%) | err=0.0",
        f"{ab['speedup_shared4t_vs_separate1t']:.2f}× | 68,551 sorts | ΔRSS {ab['shared_4t']['delta_rss_mib']:.0f} MiB",
        f"ΔRSS {m68['add_module_score']['delta_rss_mib']:.1f} MiB | err=0.0",
        f"ΔRSS {m68['gsva_zscore']['delta_rss_mib']:.1f} MiB | err=3.8e-13",
    ]
    c_colors = ["#999999", "#1B9E77", "#0072B2", "#66A61E", "#66A61E"]

    y_c = np.arange(len(c_labels))
    ax3.barh(y_c, c_times, height=0.58, color=c_colors)
    ax3.set_xscale("log")
    ax3.set_yticks(y_c)
    ax3.set_yticklabels(c_labels, fontsize=8.2)
    ax3.invert_yaxis()
    ax3.set_xlim(0.4, 3800.0)
    ax3.set_xlabel("Pure wall-clock runtime on PBMC-68k CSR (s, log scale)")
    ax3.set_title("C. PBMC-68k (68,551 cells): 4-method ablation & sparse moments")
    for yi, tv, note in zip(y_c, c_times, c_notes):
        ax3.text(tv * 1.15, yi, f"{tv:.2f} s ({note})", va="center", ha="left", fontsize=7.6)

    # ------------------------------------------------------------------
    # Panel D: True OS Peak RSS / ΔRSS on PBMC-68k & 108,717-cell backed='r'
    # ------------------------------------------------------------------
    r108 = sc_d["human108k_backed_rank_family"]
    m108 = sc_d["human108k_backed_moments"]
    theo_108k_mib = (r108["n_cells"] * r108["n_genes"] * (8 + 4 + 4 + 8)) / (1024**2)
    theo_68k_ranks_mib = sc_d["pbmc68k_theoretical_memory"]["shared_ranks_only_1f64_2u32_gib"] * 1024.0

    d_labels = [
        "108k dense X + 3 ranks\n(theoretical)",
        "68k dense 3 ranks only\n(1 f64 + 2 u32)",
        "108k backed='r' 4-rank\n(peak OS RSS)",
        "108k backed='r' 4-rank\n(ΔRSS above baseline)",
        "108k backed='r' z-score\n(ΔRSS, 3.90 s)",
        "108k backed='r' AMS\n(ΔRSS, 2.38 s)",
    ]
    d_mems = [
        theo_108k_mib,
        theo_68k_ranks_mib,
        r108["peak_rss_mib"],
        r108["delta_rss_mib"],
        m108["gsva_zscore"]["delta_rss_mib"],
        m108["add_module_score"]["delta_rss_mib"],
    ]
    d_notes = [
        f"{theo_108k_mib / 1024.0:.1f} GiB (ranks only: 35.1 GiB)",
        f"{theo_68k_ranks_mib / 1024.0:.2f} GiB (with X: 7.38 GiB)",
        f"{r108['peak_rss_mib']:.0f} MiB | 285 s | disk {r108['memmap_disk_mib']:.0f} MiB",
        f"{r108['delta_rss_mib']:.0f} MiB | 512-cell err=0.0",
        f"{m108['gsva_zscore']['delta_rss_mib']:.1f} MiB (peak {m108['gsva_zscore']['peak_rss_mib']:.0f} MiB)",
        f"{m108['add_module_score']['delta_rss_mib']:.1f} MiB (peak {m108['add_module_score']['peak_rss_mib']:.0f} MiB)",
    ]
    d_colors = ["#BBBBBB", "#999999", "#0072B2", "#1B9E77", "#66A61E", "#66A61E"]

    y_d = np.arange(len(d_labels))
    ax4.barh(y_d, d_mems, height=0.58, color=d_colors)
    ax4.set_xscale("log")
    ax4.set_yticks(y_d)
    ax4.set_yticklabels(d_labels, fontsize=8.2)
    ax4.invert_yaxis()
    ax4.set_xlim(25.0, 2200000.0)
    ax4.set_xlabel("Subprocess OS RSS / memory footprint (MiB, log scale)")
    ax4.set_title("D. Out-of-core backed='r' streaming on 108,717 × 21,648 .h5ad")
    for yi, mv, note in zip(y_d, d_mems, d_notes):
        ax4.text(mv * 1.15, yi, note, va="center", ha="left", fontsize=7.6)

    fig.tight_layout(h_pad=2.2, w_pad=2.8)
    for stem in ("fig5_scale68k_and_competitors", "figS2_scale68k_and_competitors"):
        fig.savefig(OUT_DIR / f"{stem}.png", bbox_inches="tight", pad_inches=0.1)
        fig.savefig(OUT_DIR / f"{stem}.pdf", bbox_inches="tight", pad_inches=0.65)
    plt.close(fig)
    print(f"Generated upgraded 2x2 Fig. 5 in {OUT_DIR}")


if __name__ == "__main__":
    main()
