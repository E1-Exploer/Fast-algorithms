"""Generate clean, publication-grade figures (300 DPI PNG + PDF) from benchmarks/sclazy_full_results.json."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA_PATH = ROOT / "benchmarks" / "sclazy_full_results.json"
OUT_DIR = Path(__file__).resolve().parent

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
})


def make_fig2(data: dict) -> None:
    """Fig. 2: Single-method same-language speedups & R -> naive-py -> scLazy decomposition."""
    single = data["single_method"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), gridspec_kw={"width_ratios": [1.25, 1.0]})

    # Panel A: Same-language Python speedup (sorted descending)
    items = []
    for name, rec in single.items():
        if "speedup_vs_python_base" in rec and rec["speedup_vs_python_base"] is not None:
            label = name.replace("_", " ")
            if rec.get("baseline_type") == "scanpy.tl.score_genes":
                label = "AddModuleScore\n(vs Scanpy)"
            elif name == "VAM_full":
                label = "VAM (full Gamma)"
            elif name == "VISION_GearyC":
                label = "VISION Geary's C"
            elif name == "Morans_I":
                label = "Moran's I (new)"
            elif name == "JASMINE":
                label = "JASMINE (new)"
            elif name == "Hotspot":
                label = "Hotspot (new)"
            items.append((label, rec["speedup_vs_python_base"], rec.get("baseline_type")))
    items.sort(key=lambda x: x[1])

    labels = [x[0] for x in items]
    vals = [x[1] for x in items]
    colors = ["#D95F02" if "new" in x[0] or "Gamma" in x[0] else ("#7570B3" if "Scanpy" in x[0] else "#1B9E77") for x in items]

    y = np.arange(len(labels))
    bars = ax1.barh(y, vals, color=colors, height=0.65, edgecolor="none")
    ax1.axvline(1.0, color="#666666", linestyle="--", linewidth=1.0)
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=9)
    ax1.set_xscale("log")
    ax1.set_xlabel("Speed-up over same-language Python baseline (fold, log scale)")
    ax1.set_title("A. Same-language acceleration on pbmc3k (1 thread)")
    ax1.set_xlim(0.8, max(vals) * 2.2)
    for bar, v in zip(bars, vals):
        ax1.text(v * 1.08, bar.get_y() + bar.get_height() / 2, f"{v:.2f}×", va="center", ha="left", fontsize=8.5, fontweight="bold")

    # Panel B: 3-way decomposition Official R -> naive-py -> scLazy
    r_methods = [
        ("AUCell", "AUCell"),
        ("GSVA_ssGSEA", "GSVA ssGSEA"),
        ("GSVA_PLAGE", "GSVA PLAGE"),
        ("GSVA_zscore", "GSVA z-score"),
        ("AddModuleScore", "AddModuleScore"),
    ]
    x = np.arange(len(r_methods))
    width = 0.25
    r_times = [single[k]["official_R_s"] for k, _ in r_methods]
    py_times = [single[k]["baseline"]["median_s"] if "baseline" in single[k] else np.nan for k, _ in r_methods]
    fast_times = [single[k]["sclazy"]["median_s"] for k, _ in r_methods]

    ax2.bar(x - width, r_times, width, label="Official R", color="#999999")
    for idx, pt in enumerate(py_times):
        if np.isfinite(pt):
            lbl = "Python baseline (naive-py / Scanpy)" if idx == 0 else None
            ax2.bar(x[idx], pt, width, label=lbl, color="#66A61E")
    ax2.bar(x + width, fast_times, width, label="scLazy", color="#1B9E77")
    ax2.set_yscale("log")
    ax2.set_ylim(0.04, 22.0)
    ax2.set_xticks(x)
    ax2.set_xticklabels([m[1] for m in r_methods], rotation=22, ha="right", fontsize=8.5)
    ax2.set_ylabel("Median kernel time (s, log scale)")
    ax2.set_title("B. Language vs. algorithm decomposition")
    ax2.legend(frameon=False, fontsize=8, loc="upper left", ncol=1)

    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig2_single_method_decomposition.png", bbox_inches="tight", pad_inches=0.1)
    fig.savefig(OUT_DIR / "fig2_single_method_decomposition.pdf", bbox_inches="tight", pad_inches=0.65)
    plt.close(fig)


def make_fig3(data: dict) -> None:
    """Fig. 3: Exact equivalence (A), scTenifoldNet/Knk large-scale speed-up (B), and shared GRN (C)."""
    import pandas as pd

    single = data["single_method"]
    tenifold = data["tenifold_sharing_ladder"]
    readme_df = pd.read_excel(ROOT / "manuscript" / "data" / "fig8_tenifold_readme.xlsx")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.5, 4.4), gridspec_kw={"width_ratios": [1.05, 1.35, 0.9]})

    # Panel A: Max absolute errors
    nice_names = {
        "JASMINE": "JASMINE",
        "AUCell": "AUCell",
        "singscore": "singscore",
        "GSVA_zscore": "GSVA z-score",
        "GSVA_PLAGE": "GSVA PLAGE",
        "GSVA_ssGSEA": "GSVA ssGSEA",
        "VAM_full": "VAM (full)",
        "VISION_GearyC": "VISION Geary's C",
        "Hotspot": "Hotspot",
        "Morans_I": "Moran's I",
    }
    err_items = []
    for k, rec in single.items():
        if rec.get("max_abs_error") is not None:
            err_items.append((nice_names.get(k, k.replace("_", " ")), rec["max_abs_error"]))
    labels = [x[0] for x in err_items]
    raw_errs = [x[1] for x in err_items]
    plot_errs = [max(e, 1e-17) for e in raw_errs]

    y = np.arange(len(labels))
    ax1.hlines(y, 1e-17, plot_errs, color="#1B9E77", linewidth=2.0)
    ax1.scatter(plot_errs, y, color="#1B9E77", s=40, zorder=3)
    ax1.axvline(1e-12, color="#D95F02", linestyle="--", linewidth=1.2, label="Tolerance ($10^{-12}$)")
    ax1.set_xscale("log")
    ax1.set_xlim(5e-18, 2e-10)
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=8.5)
    ax1.set_xlabel("Max absolute error vs. reference")
    ax1.set_title("A. Exact numerical equivalence")
    for yi, re, pe in zip(y, raw_errs, plot_errs):
        txt = "0" if re == 0.0 else f"{re:.1e}"
        ax1.text(pe * 1.8, yi, txt, va="center", ha="left", fontsize=7.5)
    ax1.legend(frameon=False, fontsize=8, loc="lower right")

    # Panel B: Same-machine Official R vs scLazy (scTenifoldKnk 1-core & 8-core, scTenifoldNet 1-core)
    sm_path = ROOT / "benchmarks" / "sclazy_tenifold_same_machine.json"
    sm = json.loads(sm_path.read_text(encoding="utf-8"))
    knk1 = sm["knk_1core"]
    knk8 = sm["knk_8core"]
    net1 = sm["net_1core"]

    g_all = [r["n_genes"] for r in knk1]
    xr = np.arange(len(g_all))

    # Plot completed Official R points (80, 160, 320); mark 640g >240s timeout line
    r_k1 = [r["official_R_s"] for r in knk1 if r["official_R_s"] is not None]
    r_k8 = [r["official_R_s"] for r in knk8 if r["official_R_s"] is not None]
    r_n1 = [r["official_R_s"] for r in net1 if r["official_R_s"] is not None]

    ax2.plot(xr[:len(r_n1)], r_n1, "s--", color="#666666", linewidth=1.7, label="Official R Net (1c)")
    ax2.plot(xr[:len(r_k1)], r_k1, "o--", color="#999999", linewidth=1.7, label="Official R Knk (1c / 8c)")
    ax2.axhline(240.0, color="#D95F02", linestyle=":", linewidth=1.1, label="R timeout limit (240 s)")
    ax2.plot(xr[:len(net1)], [r["sclazy_s"] for r in net1], "s-", color="#7570B3", linewidth=2.0, label="scLazy Net (1c)")
    ax2.plot(xr, [r["sclazy_s"] for r in knk1], "^-", color="#1B9E77", linewidth=2.2, label="scLazy Knk (1c)")
    ax2.plot(xr, [r["sclazy_s"] for r in knk8], "D-", color="#D95F02", linewidth=2.2, label="scLazy Knk (8c)")

    ax2.set_yscale("log")
    ax2.set_ylim(0.12, 1200)
    ax2.set_xticks(xr)
    ax2.set_xticklabels([f"{g}g" for g in g_all], fontsize=8.5)
    ax2.set_ylabel("Runtime (s, log scale)")
    ax2.set_title("B. Same-machine Official R vs. scLazy (pbmc3k)")
    ax2.legend(frameon=False, fontsize=7.5, loc="upper left", ncol=2)
    ax2.annotate(
        "468.5× (8c)\n224.9× (1c)",
        xy=(2, knk8[2]["sclazy_s"]),
        xytext=(1.6, 3.2),
        arrowprops=dict(arrowstyle="->", color="#D95F02", lw=1.2),
        fontsize=8.2,
        fontweight="bold",
        color="#B34700",
    )
    ax2.text(3, knk8[3]["sclazy_s"] * 0.55, "0.43 s\n(R >240 s)", ha="center", va="top", fontsize=7.5, fontweight="bold", color="#D95F02")

    # Panel C: scTenifoldNet + scTenifoldKnk shared GRN ladder
    genes = [row["n_genes"] for row in tenifold]
    sep_t = [row["separate"]["median_s"] for row in tenifold]
    shr_t = [row["shared"]["median_s"] for row in tenifold]
    spds = [row["speedup"] for row in tenifold]

    x = np.arange(len(genes))
    w = 0.34
    ax3.bar(x - w / 2, sep_t, w, label="Separate Net + 3×Knk", color="#8DA0CB")
    ax3.bar(x + w / 2, shr_t, w, label="Shared pcnet (scLazy)", color="#1B9E77")
    for xi, st, sp in zip(x, shr_t, spds):
        ax3.text(xi + w / 2, st + 0.4, f"{sp:.2f}×", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax3.set_xticks(x)
    ax3.set_xticklabels([f"{g}g" for g in genes])
    ax3.set_ylabel("Median runtime (s)")
    ax3.set_title("C. Additional shared-GRN gain")
    ax3.legend(frameon=False, fontsize=8, loc="upper left")

    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig3_equivalence_and_tenifold.png", bbox_inches="tight", pad_inches=0.1)
    fig.savefig(OUT_DIR / "fig3_equivalence_and_tenifold.pdf", bbox_inches="tight", pad_inches=0.65)
    plt.close(fig)


def make_fig4(data: dict) -> None:
    """Fig. 4: 1k -> 20k cell scaling ladder: Independent vs Session Cached vs Streaming scLazy."""
    ladder = data["sharing_ladder"]
    cells = [row["n_cells"] for row in ladder]
    t_ind = [row["FamilyB_independent"]["median_s"] for row in ladder]
    t_cac = [row["FamilyB_cached"]["median_s"] for row in ladder]
    t_str = [row["FamilyB_streaming"]["median_s"] for row in ladder]

    m_ind = [row["FamilyB_independent"]["peak_mib"] for row in ladder]
    m_cac = [row["FamilyB_cached"]["peak_mib"] for row in ladder]
    m_str = [row["FamilyB_streaming"]["peak_mib"] for row in ladder]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.3))

    ax1.plot(cells, t_ind, "o-", color="#999999", linewidth=2.0, label="Independent scLazy calls")
    ax1.plot(cells, t_cac, "s--", color="#E7298A", linewidth=2.0, label="Session cached (in-memory)")
    ax1.plot(cells, t_str, "^-", color="#1B9E77", linewidth=2.4, label="Session streaming (blocked)")
    ax1.set_xlabel("Number of cells (2,000 HVGs, 50 gene sets)")
    ax1.set_ylabel("Median runtime (s)")
    ax1.set_title("A. Runtime scaling: AUCell + ssGSEA + JASMINE")
    ax1.legend(frameon=False, fontsize=8.5, loc="upper left")
    ax1.annotate(
        f"{t_ind[-1]/t_str[-1]:.2f}× faster",
        xy=(cells[-1], t_str[-1]),
        xytext=(cells[-1] * 0.60, 1.3),
        arrowprops=dict(arrowstyle="->", color="#1B9E77", lw=1.3),
        fontsize=9,
        fontweight="bold",
        color="#1B9E77",
    )

    ax2.plot(cells, m_ind, "o-", color="#999999", linewidth=2.0, label="Independent scLazy calls")
    ax2.plot(cells, m_cac, "s--", color="#E7298A", linewidth=2.0, label="Session cached (in-memory)")
    ax2.plot(cells, m_str, "^-", color="#1B9E77", linewidth=2.4, label="Session streaming (blocked)")
    ax2.set_xlabel("Number of cells (2,000 HVGs, 50 gene sets)")
    ax2.set_ylabel("Peak traced memory (MiB)")
    ax2.set_title("B. Peak memory scaling: time–memory trade-off")
    ax2.legend(frameon=False, fontsize=8.5, loc="upper left")
    red_pct = 100.0 * (1.0 - m_str[-1] / m_ind[-1])
    ax2.annotate(
        f"-{red_pct:.1f}% peak memory\n({m_ind[-1]:.0f} → {m_str[-1]:.0f} MiB)",
        xy=(cells[-1], m_str[-1]),
        xytext=(cells[-1] * 0.50, 260),
        arrowprops=dict(arrowstyle="->", color="#1B9E77", lw=1.3),
        fontsize=9,
        fontweight="bold",
        color="#1B9E77",
    )

    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig4_streaming_sharing_scale.png", bbox_inches="tight", pad_inches=0.1)
    fig.savefig(OUT_DIR / "fig4_streaming_sharing_scale.pdf", bbox_inches="tight", pad_inches=0.65)
    plt.close(fig)


def main() -> None:
    data = json.loads(DATA_PATH.read_text(encoding="utf-8"))
    make_fig2(data)
    make_fig3(data)
    make_fig4(data)
    print(f"Generated Fig. 2, Fig. 3, and Fig. 4 in {OUT_DIR}")


if __name__ == "__main__":
    main()
