"""Generate Supplementary Fig. S2 from benchmarks/sclazy_scale68k_competitors.json."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA_PATH = ROOT / "benchmarks" / "sclazy_scale68k_competitors.json"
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
    d = json.loads(DATA_PATH.read_text(encoding="utf-8"))
    uc = d["pbmc10k_vs_pyucell"]
    vp = d["pbmc10k_vs_pyviper"]
    p68 = d["pbmc68k_streaming"]

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16.5, 4.8))

    # ------------------------------------------------------------------
    # Panel A: Real PBMC-10k (11,537 cells, 50 Hallmark) vs pyucell 0.8.0
    # ------------------------------------------------------------------
    a_labels = [
        "scLazy AUCell\n(exact)",
        "scLazy JASMINE\n(exact)",
        "pyucell Torch\n(min, approx)",
        "pyucell SciPy\n(avg, approx)",
        "scLazy Streaming\n(3 exact methods)",
    ]
    a_times = [
        uc["sclazy_aucell"]["median_s"],
        uc["sclazy_jasmine"]["median_s"],
        uc["pyucell_torch"]["median_s"],
        uc["pyucell_scipy"]["median_s"],
        uc["sclazy_stream_rank_family"]["median_s"],
    ]
    a_mems = [
        uc["sclazy_aucell"]["peak_mib"],
        uc["sclazy_jasmine"]["peak_mib"],
        uc["pyucell_torch"]["peak_mib"],
        uc["pyucell_scipy"]["peak_mib"],
        uc["sclazy_stream_rank_family"]["peak_mib"],
    ]
    a_notes = [
        "err=0 | 1,588 MiB",
        "err=0 | 61 MiB",
        "approx (max_rank=1500)\n301 MiB",
        f"rho vs AUCell={uc['spearman_ucell_vs_aucell']['median']:.2f}\n132 MiB",
        "3 methods, err=0\n83 MiB",
    ]
    a_colors = ["#1B9E77", "#1B9E77", "#D95F02", "#E6AB02", "#0072B2"]

    y_a = np.arange(len(a_labels))
    ax1.barh(y_a, a_times, height=0.58, color=a_colors)
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(a_labels, fontsize=8.5)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 12.2)
    ax1.set_xlabel("Runtime on real PBMC-10k (s, 1 thread)")
    ax1.set_title("A. Exact scLazy vs. approx. pyucell (PBMC-10k)")
    for yi, tv, note in zip(y_a, a_times, a_notes):
        ax1.text(tv + 0.18, yi, f"{tv:.2f} s ({note})", va="center", ha="left", fontsize=7.6)

    # ------------------------------------------------------------------
    # Panel B: Real PBMC-10k + 188 CollecTRI TFs vs pyVIPER & decoupler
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
        f"ref\n{b_mems[0]:.0f} MiB",
        f"1.23× | rho=1.000\n{b_mems[1]:.0f} MiB",
        f"1.65× | rho={vp['concordance']['spearman_vs_pyviper_ord']:.3f}\n{b_mems[2]:.0f} MiB",
        f"110.0× | rho={vp['concordance']['spearman_vs_decoupler']:.3f}\n{b_mems[3]:.0f} MiB",
    ]
    b_colors = ["#1B9E77", "#7570B3", "#E6AB02", "#999999"]

    y_b = np.arange(len(b_labels))
    ax2.barh(y_b, b_times, height=0.56, color=b_colors)
    ax2.set_xscale("log")
    ax2.set_yticks(y_b)
    ax2.set_yticklabels(b_labels, fontsize=8.5)
    ax2.invert_yaxis()
    ax2.set_xlim(1.0, 28000.0)
    ax2.set_xlabel("Runtime on 188 CollecTRI TFs (s, log, 1 thread)")
    ax2.set_title("B. VIPER/aREA vs. pyVIPER & decoupler (PBMC-10k)")
    for yi, tv, tag in zip(y_b, b_times, b_tags):
        ax2.text(tv * 1.20, yi, f"{tv:.2f} s ({tag})", va="center", ha="left", fontsize=7.6)

    # ------------------------------------------------------------------
    # Panel C: Real 68,551 PBMC-68k Peak Memory & Runtime Scaling
    # ------------------------------------------------------------------
    c_labels = [
        "Full dense 3-rank\n(theoretical)",
        "scLazy Stream 8t\n(3 exact methods)",
        "decoupler AUCell 1t\n(1 exact method)",
        "scLazy Stream 1t\n(3 exact methods)",
        "pyucell Torch 1t\n(1 approx method)",
    ]
    c_mems = [
        p68["theoretical_dense_3ranks_gib"] * 1024.0,
        p68["sclazy_stream_8t"]["peak_mib"],
        p68["decoupler_aucell_only_1t"]["peak_mib"],
        p68["sclazy_stream_1t"]["peak_mib"],
        p68["pyucell_torch_only_1t"]["peak_mib"],
    ]
    c_notes = [
        f"{p68['theoretical_dense_3ranks_gib']:.2f} GiB",
        f"{c_mems[1]:.1f} MiB | {p68['sclazy_stream_8t']['median_s']:.1f} s",
        f"{c_mems[2]:.1f} MiB | {p68['decoupler_aucell_only_1t']['median_s']:.1f} s",
        f"{c_mems[3]:.1f} MiB (-97.2%) | {p68['sclazy_stream_1t']['median_s']:.1f} s",
        f"{c_mems[4]:.1f} MiB | {p68['pyucell_torch_only_1t']['median_s']:.1f} s",
    ]
    c_colors = ["#BBBBBB", "#0072B2", "#7570B3", "#1B9E77", "#D95F02"]

    y_c = np.arange(len(c_labels))
    ax3.barh(y_c, c_mems, height=0.58, color=c_colors)
    ax3.set_xscale("log")
    ax3.set_yticks(y_c)
    ax3.set_yticklabels(c_labels, fontsize=8.5)
    ax3.invert_yaxis()
    ax3.set_xlim(30.0, 350000.0)
    ax3.set_xlabel("Peak traced working memory (MiB, log)")
    ax3.set_title("C. Non-resampled PBMC-68k (68,551 cells)")
    for yi, mv, note in zip(y_c, c_mems, c_notes):
        ax3.text(mv * 1.18, yi, note, va="center", ha="left", fontsize=7.6)

    fig.tight_layout(w_pad=3.0)
    for ext_f in ("png", "pdf"):
        fig.savefig(OUT_DIR / f"figS2_scale68k_and_competitors.{ext_f}", bbox_inches="tight")
    plt.close(fig)
    print(f"Generated Fig. S2 in {OUT_DIR}")


if __name__ == "__main__":
    main()
