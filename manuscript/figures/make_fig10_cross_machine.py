"""Figure 5 (legacy filename fig10_cross_machine): Large-tier direction and relative Fast runtime.

Reads manuscript/data/ed_table4_cross_machine.xlsx sheet S4明细.
Panel A encodes the speedup sign (Official / Fast > 1 or < 1).
Panel B plots relative Fast runtime (Fast seconds / fastest machine on that algorithm)
with clear color-coding separating:
  - Core scLazy algorithms (AUCell, GSVA, scTenifoldKnk)
  - Stable companion Fast modules (Arboreto, WGCNA, CellChat, NicheNet, NMF)
  - Excluded CellOracle regression module (causing the 121x-395x right-tail outliers)
plus per-machine median markers (excluding CellOracle).
"""

from __future__ import annotations

from pathlib import Path
import statistics

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import openpyxl
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch

plt.rcParams["font.family"] = ["DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "data" / "ed_table4_cross_machine.xlsx"
FIG = ROOT / "figures"

MACHINES = [
    ("i5-10300H · 32 GB · GTX 1660 Ti", "i5-10300H", "10th"),
    ("i5-1135G7 · 16 GB · MX450", "i5-1135G7", "11th"),
    ("i7-1195G7 · 16 GB · MX450", "i7-1195G7", "11th"),
    ("i7-11800H · 16 GB · RTX 3050", "11800H · 16 GB", "11th"),
    ("i7-11800H · 24 GB · RTX 3050", "11800H · 24 GB", "11th"),
    ("i7-1260P · 16 GB", "i7-1260P", "12th"),
    ("i7-14650HX · 16 GB · RTX 5070", "i7-14650HX", "14th"),
    ("Ultra 5 125H · 32 GB", "Ultra 5 125H", "Ultra"),
    ("Ultra 7 155H · 32 GB · Win10", "155H · Win 10", "Ultra"),
    ("Ultra 7 155H · 32 GB · Win11", "155H · Win 11", "Ultra"),
    ("Core 5 220H · 24 GB", "Core 5 220H", "Core 5"),
    ("Ryzen 7 7800X3D · 32 GB · RTX 5070", "7800X3D", "Zen 4"),
    ("Mac x86_64 · 8 GB", "Mac x86_64", "x86_64"),
    ("Mac arm64 · 16 GB", "Mac arm64", "arm64"),
]

ALGORITHMS = [
    "AUCell",
    "GSVA",
    "Arboreto",
    "WGCNA",
    "CellChat",
    "NicheNet",
    "NMF",
    "scTenifoldKnk",
    "CellOracle",
    "scTenifoldNet",
]

CORE_SCLAZY = {"AUCell", "GSVA", "scTenifoldKnk"}
COMPANION_STABLE = {"Arboreto", "WGCNA", "CellChat", "NicheNet", "NMF"}
EXCLUDED_CO = {"CellOracle"}

BLUE = "#0072B2"
ORANGE = "#D55E00"
TEAL = "#1B9E77"
SLATE_BLUE = "#5B84B1"
MISSING = "#E6E6E6"
INK = "#222222"


def load_detail():
    book = openpyxl.load_workbook(SRC, read_only=True, data_only=True)
    rows = list(book["S4明细"].iter_rows(values_only=True))
    header = rows[0]
    wanted = ("算法", "机型", "档位", "官方秒", "Fast秒", "时间比（来源）")
    index = {name: header.index(name) for name in wanted}
    return [{name: row[index[name]] for name in wanted} for row in rows[1:]]


def tile(ax, x, y, color):
    ax.add_patch(
        FancyBboxPatch(
            (x - 0.36, y - 0.30),
            0.72,
            0.60,
            boxstyle="round,pad=0.012,rounding_size=0.08",
            facecolor=color,
            edgecolor="none",
            mutation_aspect=0.45,
            zorder=2,
        )
    )


def main():
    detail = load_detail()
    lookup = {(r["算法"], r["机型"], r["档位"]): r for r in detail}

    fastest = {}
    for algo in ALGORITHMS:
        times = []
        for key, _label, _group in MACHINES:
            rec = lookup.get((algo, key, "Large"))
            if rec is not None and rec["Fast秒"] and rec["Fast秒"] > 0:
                times.append(rec["Fast秒"])
        fastest[algo] = min(times) if times else None

    comparable_algorithms = [
        algo for algo in ALGORITHMS
        if sum((algo, key, "Large") in lookup for key, _, _ in MACHINES) >= 2
    ]

    n = len(MACHINES)
    fig = plt.figure(figsize=(8.6, 5.85), layout="constrained")
    grid = fig.add_gridspec(1, 3, width_ratios=[0.16, 1.24, 1.25], wspace=0.05)
    ax_g = fig.add_subplot(grid[0, 0])
    ax_a = fig.add_subplot(grid[0, 1])
    ax_b = fig.add_subplot(grid[0, 2], sharey=ax_a)

    bands = {}
    for i, (_k, _lab, group) in enumerate(MACHINES):
        bands.setdefault(group, []).append(i)
    ax_g.set_xlim(0, 1)
    ax_g.set_ylim(n - 0.5, -0.5)
    ax_g.axis("off")
    for group, idxs in bands.items():
        y = 0.5 * (min(idxs) + max(idxs))
        ax_g.plot([0.18, 0.18], [min(idxs) - 0.28, max(idxs) + 0.28], color="#BDBDBD", lw=1.0, solid_capstyle="round")
        ax_g.text(0.36, y, group, ha="left", va="center", fontsize=7.2, color="#444444")

    for j, algo in enumerate(ALGORITHMS):
        for i, (key, _label, _group) in enumerate(MACHINES):
            rec = lookup.get((algo, key, "Large"))
            if rec is None:
                tile(ax_a, j, i, MISSING)
            elif rec["时间比（来源）"] > 1:
                tile(ax_a, j, i, BLUE)
            elif rec["时间比（来源）"] < 1:
                tile(ax_a, j, i, ORANGE)
            else:
                tile(ax_a, j, i, "#FFFFFF")

    ax_a.set_xlim(-0.55, len(ALGORITHMS) - 0.45)
    ax_a.set_ylim(n - 0.5, -0.5)
    ax_a.set_xticks(range(len(ALGORITHMS)))
    ax_a.set_xticklabels(ALGORITHMS, rotation=40, ha="right", fontsize=7.5)
    ax_a.set_yticks(range(n))
    ax_a.set_yticklabels([lab for _k, lab, _g in MACHINES], fontsize=7.8)
    ax_a.tick_params(length=0, colors=INK)
    ax_a.set_title("A   Direction (Large tier)", loc="left", fontsize=9.8, fontweight="bold", color=INK, pad=6)
    for spine in ax_a.spines.values():
        spine.set_visible(False)

    # Same-CPU pair shading (Ultra 7 155H Win10 vs Win11)
    for ax in (ax_a, ax_b):
        ax.axhspan(7.5, 9.5, color="#F4F7FB", zorder=0)

    # Panel B: Relative Fast time with distinct algorithm-group encoding & median ticks
    relative_times = []
    stable_by_row: dict[int, list[float]] = {i: [] for i in range(n)}
    for j, algo in enumerate(comparable_algorithms):
        if fastest[algo] is None:
            continue
        for i, (key, _label, _group) in enumerate(MACHINES):
            rec = lookup.get((algo, key, "Large"))
            if rec is None or not rec["Fast秒"] or rec["Fast秒"] <= 0:
                continue
            rel = rec["Fast秒"] / fastest[algo]
            relative_times.append(rel)
            dy = (j - (len(comparable_algorithms) - 1) / 2) * 0.032

            if algo in CORE_SCLAZY:
                ax_b.scatter(
                    rel, i + dy, s=26, c=TEAL, edgecolors="white", linewidths=0.4, zorder=4
                )
                stable_by_row[i].append(rel)
            elif algo in EXCLUDED_CO:
                ax_b.scatter(
                    rel, i + dy, s=24, facecolors="none", edgecolors=ORANGE, linewidths=1.2, zorder=3.5
                )
            else:
                ax_b.scatter(
                    rel, i + dy, s=16, c=SLATE_BLUE, alpha=0.85, linewidths=0, zorder=3
                )
                stable_by_row[i].append(rel)

    # Per-machine median marker (vertical tick across stable algorithms, excl. CellOracle)
    for i in range(n):
        vals = stable_by_row[i]
        if vals:
            med = statistics.median(vals)
            ax_b.plot([med, med], [i - 0.25, i + 0.25], color=INK, lw=1.7, solid_capstyle="round", zorder=5)

    ax_b.axvline(1.0, color="#666666", lw=0.8, ls="--", zorder=1)
    ax_b.set_xscale("log")
    ax_b.set_xlim(0.75, max(relative_times, default=1) * 1.35)
    ax_b.grid(axis="x", which="major", color="#EFEFEF", lw=0.7, zorder=0)
    ax_b.grid(axis="y", color="#EEEEEE", lw=0.6, zorder=0)
    ax_b.set_xlabel("Fast seconds / fastest machine on that algorithm (log)", fontsize=8)
    ax_b.set_title("B   Relative Fast time (≥2 machines)", loc="left", fontsize=9.8, fontweight="bold", color=INK, pad=6)
    ax_b.tick_params(axis="y", left=False, labelleft=False)
    ax_b.tick_params(axis="x", labelsize=7.5, colors=INK)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.spines["left"].set_visible(False)

    handles_a = [
        Line2D([0], [0], marker="s", color="none", markerfacecolor=BLUE, markersize=7.5, label="Fast >1× faster"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=ORANGE, markersize=7.5, label="Fast slower (<1×)"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=MISSING, markeredgecolor="#CCCCCC", markersize=7.5, label="Not available"),
    ]
    ax_a.legend(
        handles=handles_a,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.24),
        ncol=3,
        frameon=False,
        fontsize=7.2,
        handletextpad=0.3,
        columnspacing=0.8,
    )

    handles_b = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=TEAL, markeredgecolor="none", markersize=6.2, label="Core scLazy"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=SLATE_BLUE, markeredgecolor="none", markersize=5.0, label="Companion Fast"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor="none", markeredgecolor=ORANGE, markeredgewidth=1.2, markersize=5.8, label="CellOracle (excl.)"),
        Line2D([0], [0], color=INK, linestyle="none", marker="|", markeredgewidth=1.7, markersize=9, label="Median (excl. CellOracle)"),
    ]
    ax_b.legend(
        handles=handles_b,
        loc="upper center",
        bbox_to_anchor=(0.48, -0.24),
        ncol=2,
        frameon=False,
        fontsize=7.2,
        handletextpad=0.35,
        columnspacing=0.9,
    )

    FIG.mkdir(parents=True, exist_ok=True)
    png = FIG / "fig10_cross_machine.png"
    pdf = FIG / "fig10_cross_machine.pdf"
    fig.savefig(png, dpi=300)
    fig.savefig(pdf)
    print("wrote", png, pdf)


if __name__ == "__main__":
    main()
