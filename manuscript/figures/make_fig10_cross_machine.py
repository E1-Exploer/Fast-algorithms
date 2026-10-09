"""Figure 10. Large-tier direction, and Fast time relative to the fastest machine.

Reads manuscript/data/table_S4_cross_machine.xlsx sheet S4明细.
Does not recompute timings. The time ratio is 时间比（来源）.
Panel A encodes only the sign of that ratio.
Panel B is Fast seconds divided by the shortest Fast seconds of the same
algorithm at the large tier. The reference is 1, the fastest machine
on that algorithm. Absolute seconds are not compared across algorithms.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import openpyxl
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
from openpyxl import Workbook

plt.rcParams["font.family"] = ["DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

ROOT = Path("/root/data/github/Fast-algorithms/manuscript")
SRC = ROOT / "data" / "table_S4_cross_machine.xlsx"
FIG = ROOT / "figures"
OUT_XLSX = ROOT / "data" / "fig10_cross_machine.xlsx"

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

BLUE = "#0072B2"
ORANGE = "#D55E00"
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

    wb = Workbook()
    ws = wb.active
    ws.title = "fig10"
    ws.append(
        [
            "panel",
            "algorithm",
            "machine",
            "group",
            "tier",
            "official_s",
            "fast_s",
            "time_ratio",
            "direction",
            "fastest_fast_s",
            "fast_over_fastest",
        ]
    )
    for algo in ALGORITHMS:
        for key, _label, group in MACHINES:
            rec = lookup.get((algo, key, "Large"))
            if rec is None:
                ws.append(["A", algo, key, group, "Large", None, None, None, "not returned", fastest[algo], None])
                continue
            ratio = rec["时间比（来源）"]
            direction = "rewrite faster" if ratio > 1 else "official faster"
            rel = rec["Fast秒"] / fastest[algo]
            ws.append(
                [
                    "A",
                    algo,
                    key,
                    group,
                    "Large",
                    rec["官方秒"],
                    rec["Fast秒"],
                    ratio,
                    direction,
                    fastest[algo],
                    rel,
                ]
            )
            ws.append(
                [
                    "B",
                    algo,
                    key,
                    group,
                    "Large",
                    rec["官方秒"],
                    rec["Fast秒"],
                    ratio,
                    direction,
                    fastest[algo],
                    rel,
                ]
            )
    ws2 = wb.create_sheet("来源")
    ws2.append(["field", "value"])
    ws2.append(["source", str(SRC)])
    ws2.append(["sheet", "S4明细"])
    ws2.append(["panel_A", "Large tier; tile color is the sign of 时间比（来源） only"])
    ws2.append(["panel_B", "fast_s / minimum fast_s of the same algorithm at the large tier"])
    ws2.append(["reference", "1 is the shortest Fast time on that algorithm"])
    ws2.append(["omitted", "scTenifoldNet has no usable large-tier row"])
    wb.save(OUT_XLSX)

    n = len(MACHINES)
    fig = plt.figure(figsize=(7.7, 5.55), layout="constrained")
    grid = fig.add_gridspec(1, 3, width_ratios=[0.16, 1.28, 1.05], wspace=0.04)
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
        ax_g.text(0.38, y, group, ha="left", va="center", fontsize=7, color="#444444")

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
    ax_a.set_yticklabels([lab for _k, lab, _g in MACHINES], fontsize=7.5)
    ax_a.tick_params(length=0, colors=INK)
    ax_a.set_title("A   Direction", loc="left", fontsize=10, color=INK, pad=6)
    for spine in ax_a.spines.values():
        spine.set_visible(False)

    # Same-CPU pair: a quiet band behind the two 155H rows.
    for ax in (ax_a, ax_b):
        ax.axhspan(7.5, 9.5, color="#F4F7FB", zorder=0)

    for j, algo in enumerate(ALGORITHMS):
        if fastest[algo] is None:
            continue
        for i, (key, _label, _group) in enumerate(MACHINES):
            rec = lookup.get((algo, key, "Large"))
            if rec is None or not rec["Fast秒"] or rec["Fast秒"] <= 0:
                continue
            rel = rec["Fast秒"] / fastest[algo]
            dy = (j - (len(ALGORITHMS) - 1) / 2) * 0.028
            ax_b.scatter(
                rel,
                i + dy,
                s=16,
                c=BLUE,
                linewidths=0,
                zorder=3,
            )
    ax_b.axvline(1, color=INK, lw=0.7, zorder=1)
    ax_b.set_xscale("log")
    ax_b.set_xlim(0.8, 180)
    ax_b.set_xlabel("Fast seconds / fastest machine on that algorithm", fontsize=8)
    ax_b.set_title("B   Relative Fast time", loc="left", fontsize=10, color=INK, pad=6)
    ax_b.tick_params(axis="y", left=False, labelleft=False)
    ax_b.tick_params(axis="x", labelsize=7.5, colors=INK)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.spines["left"].set_visible(False)
    ax_b.grid(axis="y", color="#EEEEEE", lw=0.6, zorder=0)

    handles = [
        Line2D([0], [0], marker="s", color="none", markerfacecolor=BLUE, markersize=8, label="Ratio > 1"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=ORANGE, markersize=8, label="Ratio < 1"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=MISSING, markeredgecolor="#CCCCCC", markersize=8, label="Not returned"),
    ]
    ax_a.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.28),
        ncol=3,
        frameon=False,
        fontsize=7.5,
        handletextpad=0.3,
        columnspacing=1.0,
    )

    FIG.mkdir(parents=True, exist_ok=True)
    png = FIG / "fig10_cross_machine.png"
    pdf = FIG / "fig10_cross_machine.pdf"
    fig.savefig(png, dpi=300)
    fig.savefig(pdf)
    print("wrote", png, pdf, OUT_XLSX)


if __name__ == "__main__":
    main()
