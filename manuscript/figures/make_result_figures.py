"""Build the manuscript result workbook and figures from paper-benchmark rows.

Times are kernel seconds. Peak RSS is rss_kb / 1024 (MiB), including the
interpreter. Each point is the median of three fresh processes. Whiskers are
the minimum and maximum of those three, not a confidence interval. Ratios are
author median / rewritten median within one unit and are not averaged.
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.family"] = ["DejaVu Sans", "Droid Sans Fallback"]
plt.rcParams["font.weight"] = "normal"
plt.rcParams["axes.labelweight"] = "normal"
plt.rcParams["axes.titleweight"] = "normal"
plt.rcParams["axes.unicode_minus"] = False
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from openpyxl import Workbook
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter

RUNS = Path("/root/data/outputs/paper-benchmark/runs")
BENCH = Path("/root/data/outputs/paper-benchmark")
LADDER = BENCH / "csomap_ladder_summary.json"
PAPER_SUBSETS = {
    "pbmc3k__c800_g2000",
    "pbmc3k__c800_g10000",
    "pbmc3k__c2700_g2000",
    "pbmc3k__c2700_g10000",
    "pbmc3k__c80_g40",
    "kang__c800_g2000",
    "luad__c800_g2000",
    "ov_cd4__c788_g2000",
    "gse39582__n585_g2000",
    "gse17536__n177_g2000",
}
SKIP_METHODS = {
    "celloracle_bagging",
    "celloracle_net_partial",
    "cistarget_recovery",
    "vision_blocks",
    # scTenifoldNet / scTenifoldKnk README ladders are figure 7 only.
    "sctenifold_net",
    "sctenifold_knk",
}
OUT_XLSX = Path("/root/data/github/Fast-algorithms/manuscript/data/results_source.xlsx")
FIG = Path("/root/data/github/Fast-algorithms/manuscript/figures")

DEJAVU = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"
DROID = "/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf"
font_manager.fontManager.addfont(DEJAVU)
font_manager.fontManager.addfont(DROID)
LATIN = font_manager.FontProperties(fname=DEJAVU)
CJK = font_manager.FontProperties(fname=DROID)

OKABE = {
    "score": "#0072B2",
    "viper": "#56B4E9",
    "pagoda": "#E69F00",
    "brunet": "#009E73",
    "ligand": "#D55E00",
    "oracle": "#CC79A7",
    "affinity": "#000000",
    "tree": "#882255",
    "cellchat": "#332288",
    "wgcna": "#117733",
    "net": "#44AA99",
    "author": "#D55E00",
    "rewritten": "#0072B2",
}
OPERATOR_COLOR = ["#0072B2", "#009E73", "#E69F00", "#D55E00"]


def tint(hex_color, toward=0.62):
    red = int(hex_color[1:3], 16) / 255
    green = int(hex_color[3:5], 16) / 255
    blue = int(hex_color[5:7], 16) / 255
    return tuple(channel + (1 - channel) * toward for channel in (red, green, blue))


def load_rows():
    rows = []
    for path in RUNS.glob("*/row.json"):
        with path.open() as handle:
            row = json.load(handle)
        row["_dir"] = path.parent.name
        rows.append(row)
    return rows


def mib(kb):
    return None if kb is None else kb / 1024.0


def median(values):
    xs = sorted(values)
    n = len(xs)
    if n == 0:
        return None
    if n % 2:
        return xs[n // 2]
    return 0.5 * (xs[n // 2 - 1] + xs[n // 2])


def family_of(method):
    if method in {
        "singscore",
        "gsva_zscore",
        "gsva_plage",
        "gsva_ssgsea",
        "aucell",
        "vam",
        "addmodulescore",
    }:
        return "score"
    if method == "viper":
        return "viper"
    if method.startswith("pagoda"):
        return "pagoda"
    if "nmf" in method or method == "brunet":
        return "brunet"
    if "nichenet" in method:
        return "ligand"
    if "celloracle" in method:
        return "oracle"
    if "csomap" in method:
        return "affinity"
    if method in {"genie3", "grnboost2", "arboreto_genie3", "arboreto_grnboost2"}:
        return "tree"
    return "score"


def short_task(method, gene_sets):
    names = {
        "singscore": "singscore",
        "gsva_zscore": "GSVA z-score",
        "gsva_plage": "GSVA PLAGE",
        "gsva_ssgsea": "GSVA ssGSEA",
        "aucell": "AUCell",
        "vam": "VAM",
        "addmodulescore": "AddModuleScore",
        "viper": "VIPER",
        "pagoda_pc1": "PAGODA2 Gram",
        "pagoda_pc1_irlba": "PAGODA2 irlba",
        "nmf_iterative_brunet": "Brunet",
        "nichenet_ligand_activity": "NicheNet single=TRUE",
        "nichenet_single_false": "NicheNet single=FALSE",
        "celloracle_full_net": "CellOracle",
        "arboreto_genie3": "GENIE3",
        "arboreto_grnboost2": "GRNBoost2",
    }
    label = names.get(method, method)
    if gene_sets == "kegg":
        label += " KEGG"
    return label


def short_subset(subset):
    names = {
        "pbmc3k__c800_g2000": "PBMC 800×2000",
        "pbmc3k__c800_g10000": "PBMC 800×10000",
        "pbmc3k__c2700_g2000": "PBMC 2700×2000",
        "pbmc3k__c2700_g10000": "PBMC 2700×10000",
        "pbmc3k__c80_g40": "PBMC 80×40",
        "kang__c800_g2000": "刺激后 PBMC 800×2000",
        "luad__c800_g2000": "肺腺癌 800×2000",
        "ov_cd4__c788_g2000": "卵巢 CD4 788×2000",
        "gse39582__n585_g2000": "GSE39582 585×2000",
        "gse17536__n177_g2000": "GSE17536 177×2000",
    }
    return names.get(subset, subset)


def aggregate(rows):
    groups = {}
    for row in rows:
        if row.get("status") not in (None, "ok"):
            continue
        if row.get("kernel_s") is None:
            continue
        key = (
            row.get("grid"),
            row.get("subset"),
            row.get("method"),
            row.get("gene_sets"),
            int(row.get("threads") or 1),
            row.get("arm"),
            row.get("ablation") or "default",
        )
        groups.setdefault(key, []).append(row)
    units = []
    for key, items in groups.items():
        grid, subset, method, gene_sets, threads, arm, ablation = key
        times = [float(item["kernel_s"]) for item in items]
        rss = [mib(item["rss_kb"]) for item in items if item.get("rss_kb") is not None]
        abs_err = [item.get("max_abs") for item in items if item.get("max_abs") is not None]
        coef = [
            item.get("max_abs_coef_mean")
            for item in items
            if item.get("max_abs_coef_mean") is not None
        ]
        units.append(
            {
                "grid": grid,
                "subset": subset,
                "subset_zh": short_subset(subset),
                "method": method,
                "task": short_task(method, gene_sets),
                "gene_sets": gene_sets,
                "threads": threads,
                "arm": arm,
                "ablation": ablation,
                "n": len(times),
                "times": times,
                "t_med": median(times),
                "t_min": min(times),
                "t_max": max(times),
                "rss_med": median(rss) if rss else None,
                "max_abs": max(abs_err) if abs_err else None,
                "max_abs_coef": max(coef) if coef else None,
                "family": family_of(method),
            }
        )
    return units


def pair_units(units):
    index = {}
    for unit in units:
        if unit["ablation"] != "default":
            continue
        key = (unit["grid"], unit["subset"], unit["method"], unit["gene_sets"], unit["threads"])
        index.setdefault(key, {})[unit["arm"]] = unit
    pairs = []
    for key, arms in index.items():
        if "fast" not in arms or "official" not in arms:
            continue
        fast, official = arms["fast"], arms["official"]
        ratio = official["t_med"] / fast["t_med"] if fast["t_med"] else None
        pairs.append(
            {
                "grid": key[0],
                "subset": key[1],
                "subset_zh": fast["subset_zh"],
                "method": key[2],
                "task": fast["task"],
                "gene_sets": key[3],
                "threads": key[4],
                "family": fast["family"],
                "fast": fast,
                "official": official,
                "ratio": ratio,
            }
        )
    return pairs


def in_paper(pair):
    return pair["subset"] in PAPER_SUBSETS and pair["method"] not in SKIP_METHODS


def on_time_figure(pair):
    if not in_paper(pair):
        return False
    # Knk/Net ratios are fig7. GRNBoost2 is an early-stop counterexample, not a fig2 speedup.
    if pair["method"] in {"sctenifold_net", "sctenifold_knk", "arboreto_grnboost2"} or "tenifold" in pair["method"]:
        return False
    if pair["threads"] != 1 or pair["grid"] == "threads":
        return False
    if pair["subset"] in {
        "pbmc3k__c800_g10000",
        "pbmc3k__c2700_g2000",
        "pbmc3k__c2700_g10000",
    }:
        return False
    if pair["grid"] == "extra" and "csomap" in pair["method"]:
        return False
    return True


def write_sheet(wb, title, headers, records):
    ws = wb.create_sheet(title)
    ws.append(headers)
    for cell in ws[1]:
        cell.font = Font(bold=True)
    for record in records:
        ws.append([record.get(header) for header in headers])
    for column in ws.columns:
        letter = get_column_letter(column[0].column)
        width = min(max(len(str(cell.value or "")) for cell in column) + 2, 42)
        ws.column_dimensions[letter].width = width
    ws.auto_filter.ref = ws.dimensions
    ws.freeze_panes = "A2"


def pair_record(pair, figure):
    fast, official = pair["fast"], pair["official"]
    return {
        "图": figure,
        "网格": pair["grid"],
        "子集": pair["subset_zh"],
        "任务": pair["task"],
        "基因集": pair["gene_sets"],
        "线程上限": pair["threads"],
        "改写三次秒": ";".join(f"{value:.6g}" for value in fast["times"]),
        "改写中位秒": fast["t_med"],
        "改写最小秒": fast["t_min"],
        "改写最大秒": fast["t_max"],
        "作者三次秒": ";".join(f"{value:.6g}" for value in official["times"]),
        "作者中位秒": official["t_med"],
        "作者最小秒": official["t_min"],
        "作者最大秒": official["t_max"],
        "中位数之比": pair["ratio"],
        "改写峰值MiB": fast["rss_med"],
        "作者峰值MiB": official["rss_med"],
        "最大绝对误差": fast["max_abs"] if fast["max_abs"] is not None else official["max_abs"],
        "系数均值最大绝对误差": fast["max_abs_coef"],
        "重复次数": fast["n"],
    }


def style_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=8)


def cjk_text(ax, x, y, text, **kwargs):
    ax.text(x, y, text, **kwargs)


def save(fig, stem):
    fig.savefig(FIG / f"{stem}.png", dpi=200)
    fig.savefig(FIG / f"{stem}.pdf")
    plt.close(fig)


SUBSET_EN = {
    "pbmc3k__c800_g2000": "PBMC",
    "pbmc3k__c80_g40": "PBMC 80×40",
    "kang__c800_g2000": "Stim. PBMC",
    "luad__c800_g2000": "LUAD",
    "ov_cd4__c788_g2000": "OV CD4",
    "gse39582__n585_g2000": "GSE39582",
    "gse17536__n177_g2000": "GSE17536",
}


def pair_label(pair):
    subset = SUBSET_EN.get(pair["subset"], pair["subset"])
    return f"{subset}, {pair['task']}"


def _bar_xerr(meds, los, his):
    return [
        [med - lo for med, lo in zip(meds, los)],
        [hi - med for med, hi in zip(meds, his)],
    ]


def _maybe_xerr(meds, los, his):
    if all(abs(hi - lo) < 1e-12 for lo, hi in zip(los, his)):
        return None
    return _bar_xerr(meds, los, his)


def grouped_hbar(ax, rows, xlabel):
    """rows: label, author median/min/max, rewritten median/min/max. Bars start at 0."""
    style_ax(ax)
    rows = list(rows)
    y = list(range(len(rows)))
    height = 0.36
    author = [row[1] for row in rows]
    rewritten = [row[4] for row in rows]
    ax.barh(
        [i - height / 2 for i in y], author, height=height, color="#9a9a9a",
        xerr=_maybe_xerr(author, [row[2] for row in rows], [row[3] for row in rows]),
        error_kw={"ecolor": "#444444", "capsize": 1.2, "elinewidth": 0.5},
        label="Author",
    )
    ax.barh(
        [i + height / 2 for i in y], rewritten, height=height, color="#222222",
        xerr=_maybe_xerr(rewritten, [row[5] for row in rows], [row[6] for row in rows]),
        error_kw={"ecolor": "#444444", "capsize": 1.2, "elinewidth": 0.5},
        label="Rewritten",
    )
    ax.set_yticks(y)
    ax.set_yticklabels([row[0] for row in rows], fontsize=6.2)
    ax.set_xlabel(xlabel, fontsize=8)
    ax.set_xlim(0, None)
    ax.invert_yaxis()
    return ax


FAMILY_EN = {
    "score": "Gene-set scores",
    "viper": "VIPER",
    "pagoda": "PAGODA2",
    "brunet": "Brunet",
    "ligand": "NicheNet",
    "oracle": "CellOracle",
    "affinity": "CSOmap",
    "tree": "Trees",
    "cellchat": "CellChat",
    "wgcna": "WGCNA",
    "net": "scTenifold",
}


def _fmt_ratio(ratio):
    if ratio >= 100:
        return f"{ratio:.0f}×"
    if ratio >= 10:
        return f"{ratio:.1f}×"
    return f"{ratio:.2f}×"


def draw_ratio_panel(ax, items, xlabel):
    style_ax(ax)
    items = sorted(items, key=lambda item: item[1], reverse=True)
    y = list(range(len(items)))
    logs = [math.log10(item[1]) for item in items]
    ax.barh(
        y, logs, height=0.72, zorder=2, linewidth=0,
        color=[OKABE[item[2]] for item in items],
    )
    ax.axvline(0, color="#222222", lw=0.7, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels([item[0] for item in items], fontsize=6.3)
    ax.invert_yaxis()
    lo = min(logs + [0])
    hi = max(logs + [0])
    ax.set_xlim(lo - 0.42, hi + 0.85)
    tick_names = {-1: "0.1×", 0: "1×", 1: "10×", 2: "100×"}
    ticks = [tick for tick in (-1, 0, 1, 2) if lo - 0.15 <= tick <= hi + 0.15]
    ax.set_xticks(ticks)
    ax.set_xticklabels([tick_names[tick] for tick in ticks], fontsize=8)
    ax.set_xlabel(xlabel, fontsize=8)
    ax.grid(axis="x", color="#f0f0f0", lw=0.6, zorder=0)
    ax.set_axisbelow(True)
    for yi, log_ratio, item in zip(y, logs, items):
        # Sub-1× labels sit just to the right of the baseline so they cannot
        # cover the y tick. Faster bars are labeled just past the bar end.
        if log_ratio < 0:
            x_text = 0.08
        else:
            x_text = log_ratio + 0.08
        ax.text(
            x_text, yi, _fmt_ratio(item[1]),
            va="center", ha="left",
            fontsize=6.2, color="#333333", clip_on=False,
        )
    return {item[2] for item in items}


def _merge_ratios(pairs, value_of):
    grouped = {}
    for pair in pairs:
        value = value_of(pair)
        if not value or value <= 0:
            continue
        bucket = grouped.setdefault(pair["task"], {"family": pair["family"], "values": []})
        bucket["values"].append(value)
    items = []
    for task, bucket in grouped.items():
        values = bucket["values"]
        items.append((task, median(values), min(values), max(values), bucket["family"]))
    return items


def draw_merged_ratio_panel(ax, items, xlabel):
    """One row per task. Bar ends at the median ratio; the segment is min–max across datasets."""
    style_ax(ax)
    items = sorted(items, key=lambda item: item[1], reverse=True)
    y = list(range(len(items)))
    med_logs = [math.log10(item[1]) for item in items]
    ax.barh(
        y, med_logs, height=0.62, zorder=2, linewidth=0,
        color=[OKABE[item[4]] for item in items],
    )
    ax.axvline(0, color="#222222", lw=0.7, zorder=3)
    for yi, item in zip(y, items):
        lo, hi = math.log10(item[2]), math.log10(item[3])
        if hi - lo < 0.02:
            continue
        color = OKABE[item[4]]
        ax.plot([lo, hi], [yi, yi], color=color, lw=1.3, zorder=4, solid_capstyle="butt")
        ax.plot([lo, lo], [yi - 0.16, yi + 0.16], color=color, lw=1.1, zorder=4)
        ax.plot([hi, hi], [yi - 0.16, yi + 0.16], color=color, lw=1.1, zorder=4)
    ax.set_yticks(y)
    ax.set_yticklabels([item[0] for item in items], fontsize=8)
    ax.invert_yaxis()
    ends = med_logs + [0]
    for item in items:
        ends.extend((math.log10(item[2]), math.log10(item[3])))
    lo_axis, hi_axis = min(ends), max(ends)
    ax.set_xlim(lo_axis - 0.55, hi_axis + 1.15)
    tick_names = {-1: "0.1×", 0: "1×", 1: "10×", 2: "100×", 3: "1000×"}
    ticks = [tick for tick in (-1, 0, 1, 2, 3) if lo_axis - 0.15 <= tick <= hi_axis + 0.15]
    ax.set_xticks(ticks)
    ax.set_xticklabels([tick_names[tick] for tick in ticks], fontsize=8)
    ax.set_xlabel(xlabel, fontsize=8)
    ax.grid(axis="x", color="#f0f0f0", lw=0.6, zorder=0)
    ax.set_axisbelow(True)
    for yi, item in zip(y, items):
        lo, med, hi = item[2], item[1], item[3]
        label = _fmt_ratio(med) if hi - lo < 0.02 * hi else f"{_fmt_ratio(lo)}–{_fmt_ratio(hi)}"
        # A bar that ends left of 1× keeps its range label on the right of the
        # baseline. Putting "0.24×–0.28×" on the left collides with the y tick.
        right_edge = math.log10(max(hi, med))
        x_text = 0.08 if right_edge < 0 else right_edge + 0.08
        ax.text(
            x_text, yi, label,
            va="center", ha="left",
            fontsize=6.5, color="#333333", clip_on=False,
        )
    return {item[4] for item in items}


def _parse_readme_duration(text):
    """Parse README duration cells such as '14.9 s', '3.5 min', or '2 h 52 min'."""
    text = text.strip()
    hours = minutes = seconds = 0.0
    match = re.search(r"(\d+(?:\.\d+)?)\s*h", text)
    if match:
        hours = float(match.group(1))
    match = re.search(r"(\d+(?:\.\d+)?)\s*min", text)
    if match:
        minutes = float(match.group(1))
    match = re.search(r"(\d+(?:\.\d+)?)\s*s\b", text)
    if match:
        seconds = float(match.group(1))
    if hours == 0 and minutes == 0 and seconds == 0:
        raise ValueError(f"unparsed duration: {text!r}")
    return hours * 3600.0 + minutes * 60.0 + seconds


def _readme_table_rows(path, header_prefix):
    lines = path.read_text().splitlines()
    start = None
    for index, line in enumerate(lines):
        if line.startswith(header_prefix):
            start = index
            break
    if start is None:
        raise SystemExit(f"missing table header in {path}: {header_prefix}")
    rows = []
    for line in lines[start + 2 :]:
        if not line.startswith("|"):
            break
        cells = [cell.strip() for cell in line.strip("|").split("|")]
        if not cells or not cells[0]:
            continue
        rows.append(cells)
    if not rows:
        raise SystemExit(f"empty README ladder in {path}")
    return rows


def _parse_readme_memory_gb(text):
    """Parse README memory cells such as '0.4 GB' or '23.95 GB'."""
    match = re.search(r"(\d+(?:\.\d+)?)\s*GB", text.strip(), flags=re.IGNORECASE)
    if not match:
        raise ValueError(f"unparsed memory: {text!r}")
    return float(match.group(1))


def load_tenifold_readme_ladders():
    """Historical cell×gene ladders from package READMEs. Times in seconds; memory in GB."""
    root = Path("/root/data/github/Fast-algorithms")
    net_rows = _readme_table_rows(
        root / "scTenifoldNet-Fast" / "README.md",
        "| Cells | Genes | Official (published) | Official memory | Local Fast | Local memory |",
    )
    knk_rows = _readme_table_rows(
        root / "scTenifoldKnk-Fast" / "README.md",
        "| Cells | Genes | Official (published) | Local Fast |",
    )
    net = []
    for cells, genes, official, off_mem, fast, fast_mem in net_rows:
        net.append({
            "cells": int(cells),
            "genes": int(genes),
            "label": f"{cells}×{genes}",
            "official_s": _parse_readme_duration(official),
            "fast_s": _parse_readme_duration(fast),
            "official_gb": _parse_readme_memory_gb(off_mem),
            "fast_gb": _parse_readme_memory_gb(fast_mem),
        })
    knk = []
    for cells, genes, official, fast in knk_rows:
        knk.append({
            "cells": int(cells),
            "genes": int(genes),
            "label": f"{cells}×{genes}",
            "official_s": _parse_readme_duration(official),
            "fast_s": _parse_readme_duration(fast),
        })
    return {"net": net, "knk": knk}


def _ladder_xy(rungs, official_key, fast_key):
    labels = [rung["label"] for rung in rungs]
    official = [rung[official_key] for rung in rungs]
    fast = [rung[fast_key] for rung in rungs]
    return labels, official, fast


def _draw_readme_ladder(ax, rungs, official_key, fast_key, ylabel, title):
    """One README ladder: Official squares and Local Fast circles; no censored rungs here."""
    style_ax(ax)
    labels, official, fast = _ladder_xy(rungs, official_key, fast_key)
    x = list(range(len(labels)))
    ax.plot(
        x, official, color=OKABE["author"], marker="s", ms=4.2, lw=1.15,
        label="Official (published)", zorder=3,
    )
    ax.plot(
        x, fast, color=OKABE["rewritten"], marker="o", ms=4.2, lw=1.15,
        label="Local Fast", zorder=3,
    )
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=55, ha="right", fontsize=6.2, fontproperties=LATIN)
    ax.set_ylabel(ylabel, fontsize=8)
    ax.set_title(title, fontsize=8.5, loc="left")
    ax.set_xlim(-0.35, len(labels) - 0.65)


def draw_tenifold_readme(ladders=None):
    """Figure for scTenifoldNet / scTenifoldKnk README historical ladders only."""
    ladders = ladders or load_tenifold_readme_ladders()
    net, knk = ladders["net"], ladders["knk"]
    fig, axes = plt.subplots(1, 3, figsize=(8.4, 3.7))
    _draw_readme_ladder(
        axes[0], net, "official_s", "fast_s",
        "Time (s)", "scTenifoldNet time",
    )
    _draw_readme_ladder(
        axes[1], knk, "official_s", "fast_s",
        "Time (s)", "scTenifoldKnk time",
    )
    _draw_readme_ladder(
        axes[2], net, "official_gb", "fast_gb",
        "Memory (GB)", "scTenifoldNet memory",
    )
    for ax, letter in zip(axes, "ABC"):
        ax.text(-0.18, 1.08, letter, transform=ax.transAxes, fontsize=11, fontproperties=LATIN)
    handles = [
        Line2D([0], [0], color=OKABE["author"], marker="s", ms=4.5, lw=1.1, label="Official (published)"),
        Line2D([0], [0], color=OKABE["rewritten"], marker="o", ms=4.5, lw=1.1, label="Local Fast"),
    ]
    # Legend above the panels; bottom margin left for rotated cell×gene ticks.
    fig.legend(
        handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=8,
        bbox_to_anchor=(0.5, 0.97),
    )
    fig.subplots_adjust(left=0.07, right=0.995, bottom=0.26, top=0.78, wspace=0.40)
    fig.savefig(FIG / "fig7_tenifold_readme.png", dpi=220, bbox_inches="tight")
    fig.savefig(FIG / "fig7_tenifold_readme.pdf", bbox_inches="tight")
    plt.close(fig)
    return ladders


def _protocol_ratio_rows():
    """Thread-1 kernel rows for CellChat and WGCNA. Not the 16-thread wall-clock runs."""
    path = BENCH / "scale_all_algorithms.json"
    if not path.exists():
        return [], []
    with path.open() as handle:
        doc = json.load(handle)
    speed, memory = [], []
    for key, task in (("cellchat", "CellChat"), ("wgcna", "WGCNA")):
        block = doc.get("algorithms", {}).get(key) or {}
        target = block.get("protocol_n")
        rung = next(
            (
                item for item in block.get("rungs", [])
                if item.get("n") == target and item.get("status") == "paired"
                and item.get("fast_median_s") and item.get("official_median_s")
            ),
            None,
        )
        if rung is None:
            continue
        ratio = rung["official_median_s"] / rung["fast_median_s"]
        family = block.get("family") or key
        speed.append((task, ratio, ratio, ratio, family))
        fast_rss = rung.get("fast_rss_mib_median")
        off_rss = rung.get("official_rss_mib_median")
        if fast_rss and off_rss:
            memory_ratio = off_rss / fast_rss
            memory.append((task, memory_ratio, memory_ratio, memory_ratio, family))
    return speed, memory


def draw_time_memory(pairs):
    # Public-matrix speedup/memory only; scTenifoldKnk/Net stay on fig7.
    shown = [pair for pair in pairs if on_time_figure(pair)]
    speed = _merge_ratios(shown, lambda pair: pair["ratio"])
    memory = _merge_ratios(
        shown,
        lambda pair: (
            pair["official"]["rss_med"] / pair["fast"]["rss_med"]
            if pair["official"]["rss_med"] and pair["fast"]["rss_med"] else None
        ),
    )
    speed = [row for row in speed if "tenifold" not in row[0].lower()]
    memory = [row for row in memory if "tenifold" not in row[0].lower()]
    height = max(3.4, 0.36 * max(len(speed), len(memory)) + 1.3)
    fig, axes = plt.subplots(1, 2, figsize=(7.6, height), gridspec_kw={"wspace": 0.55})
    families = set()
    families |= draw_merged_ratio_panel(axes[0], speed, "Speedup  (author time / rewritten time)")
    families |= draw_merged_ratio_panel(axes[1], memory, "Memory ratio  (author RSS / rewritten RSS)")
    for ax, letter in zip(axes, "AB"):
        ax.text(-0.22, 1.01, letter, transform=ax.transAxes, fontsize=12, fontproperties=LATIN)
    order = ["score", "viper", "pagoda", "brunet", "ligand", "oracle", "tree", "cellchat", "wgcna"]
    handles = [
        Line2D([0], [0], marker="s", color=OKABE[key], linestyle="", markersize=7, label=FAMILY_EN[key])
        for key in order if key in families
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=7.5, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.045, 1, 1))
    fig.savefig(FIG / "fig2_time_memory.png", dpi=220, bbox_inches="tight")
    fig.savefig(FIG / "fig2_time_memory.pdf", bbox_inches="tight")
    plt.close(fig)
    return shown


def _one_unit(units, method, source, ablation):
    if source == "primary":
        hit = [
            unit for unit in units
            if unit["grid"] == "primary" and unit["arm"] == "fast" and unit["threads"] == 1
            and unit["method"] == method and unit["subset"] == "pbmc3k__c800_g2000"
            and unit["gene_sets"] == "hallmark" and unit["ablation"] == "default"
        ]
    elif source == "ablation_default":
        hit = [
            unit for unit in units
            if unit["grid"] == "ablation" and unit["method"] == method and unit["ablation"] == "default"
        ]
    elif source == "ablation_recenter":
        hit = [
            unit for unit in units
            if unit["grid"] == "ablation" and unit["method"] == method and unit["ablation"] == "recenter_each_block"
        ]
    else:
        hit = [
            unit for unit in units
            if unit["grid"] == "ablation" and unit["method"] == method and unit["ablation"] == ablation
        ]
    if len(hit) != 1:
        raise SystemExit(f"ablation match {method} {ablation}: {len(hit)}")
    return hit[0]


def _arm_stats(runs):
    times = [float(run["seconds"]) for run in runs]
    return median(times), min(times), max(times), times


def draw_ablation(units):
    """One panel per algorithm. Saturated bars keep the operator; pale bars turn it off."""
    specs = [
        ("singscore", "PBMC 800×2000", [
            ("On", "primary", "singscore", None),
            ("D off", "ablation", "singscore", "rank_each_set"),
            ("Per-set loop", "ablation", "singscore", "python_loop"),
            ("Cell blocks", "ablation", "singscore", "cell_chunk"),
        ]),
        ("PAGODA2", "PBMC 800×2000", [
            ("On", "primary", "pagoda_pc1", None),
            ("No shared mean", "ablation", "pagoda_pc1", "own_means"),
            ("No width group", "ablation", "pagoda_pc1", "no_group"),
            ("Full SVD", "ablation", "pagoda_pc1", "full_svd"),
        ]),
        ("Shared moments", "three scores", [
            ("On", "ablation_default", "workflow", "default"),
            ("Separate", "ablation", "workflow", "independent"),
        ]),
        ("NNDSVD", "k = 4, 8, 12", [
            ("On", "ablation_default", "nmf_multik", "default"),
            ("Separate k", "ablation", "nmf_multik", "separate"),
        ]),
        ("Stumps", "80×30, 20 trees", [
            ("On", "ablation", "arboreto_center", "default"),
            ("Re-center", "ablation_recenter", "arboreto_center", "recenter_each_block"),
        ]),
    ]
    panels = []
    records = []
    for title, note, conditions in specs:
        rows = []
        for label, source, method, ablation in conditions:
            unit = _one_unit(units, method, source, ablation if source != "ablation_recenter" else None)
            on = label == "On"
            rows.append((label, unit["t_med"], unit["t_min"], unit["t_max"], on))
            records.append({
                "算法": title,
                "条件": label,
                "三次秒": ";".join(f"{value:.6g}" for value in unit["times"]),
                "中位秒": unit["t_med"],
                "最小秒": unit["t_min"],
                "最大秒": unit["t_max"],
                "范围": note,
            })
        panels.append((title, note, rows))

    tenifold = json.loads(
        Path("/root/data/github/Fast-algorithms/CellWorkflow/benchmarks/round2/results/tenifold.json").read_text()
    )
    knk = tenifold["cases"]["knk_scores"]["runs"]
    keep_med, keep_lo, keep_hi, keep_times = _arm_stats(knk["baseline"])
    drop_med, drop_lo, drop_hi, drop_times = _arm_stats(knk["current"])
    panels.append((
        "scTenifoldKnk", "128 genes, 3 KOs, internal",
        [
            ("Keep KO matrices", keep_med, keep_lo, keep_hi, False),
            ("Scores only", drop_med, drop_lo, drop_hi, True),
        ],
    ))
    for label, med, lo, hi, times in (
        ("Keep KO matrices", keep_med, keep_lo, keep_hi, keep_times),
        ("Scores only", drop_med, drop_lo, drop_hi, drop_times),
    ):
        records.append({
            "算法": "scTenifoldKnk", "条件": label,
            "三次秒": ";".join(f"{value:.6g}" for value in times),
            "中位秒": med, "最小秒": lo, "最大秒": hi,
            "范围": "128 genes, 3 knockouts; rewritten vs rewritten",
        })
    panels.append((
        "scTenifoldNet", "2000 genes, single run",
        [
            ("Secular", 13.489374, 13.489374, 13.489374, True),
            ("Direct SVD", 7914.264135, 7914.264135, 7914.264135, False),
        ],
    ))
    records.append({
        "算法": "scTenifoldNet", "条件": "Secular",
        "三次秒": "13.489374", "中位秒": 13.489374, "最小秒": 13.489374, "最大秒": 13.489374,
        "范围": "2000 genes, one run, before the distance floor; raw Z failed 1e-8",
    })
    records.append({
        "算法": "scTenifoldNet", "条件": "Direct SVD",
        "三次秒": "7914.264135", "中位秒": 7914.264135, "最小秒": 7914.264135, "最大秒": 7914.264135,
        "范围": "same slice, secular operator replaced by direct SVD",
    })

    panel_color = {
        "singscore": OKABE["score"],
        "PAGODA2": OKABE["pagoda"],
        "Shared moments": OKABE["score"],
        "NNDSVD": OKABE["brunet"],
        "Stumps": OKABE["tree"],
        "scTenifoldKnk": OKABE["net"],
        "scTenifoldNet": OKABE["net"],
    }
    fig, axes = plt.subplots(2, 4, figsize=(7.8, 4.6))
    for ax, (title, note, rows) in zip(axes.ravel(), panels):
        style_ax(ax)
        y = list(range(len(rows)))
        hue = panel_color[title]
        ax.barh(
            y, [row[1] for row in rows],
            color=[hue if row[4] else tint(hue) for row in rows],
            xerr=_maybe_xerr(
                [row[1] for row in rows], [row[2] for row in rows], [row[3] for row in rows],
            ),
            error_kw={"ecolor": hue, "capsize": 1.2, "elinewidth": 0.6},
            height=0.62,
        )
        ax.set_yticks(y)
        ax.set_yticklabels([row[0] for row in rows], fontsize=6.5)
        ax.set_xlim(0, None)
        ax.invert_yaxis()
        ax.set_title(f"{title}\n{note}", fontsize=7.5, loc="left")
        xmax = max(row[1] for row in rows)
        for index, row in enumerate(rows):
            if row[1] < 0.12 * xmax:
                # A bar that is a sliver on a long axis (secular 13.5 s beside
                # 7914 s) must not print its value on the y tick.
                x_label = row[1] + 0.045 * xmax
                if row[1] < 0.02 * xmax:
                    x_label = 0.14 * xmax
                ax.text(x_label, index, f"{row[1]:.3g}", va="center", ha="left", fontsize=6, color="#222222")
    for ax in axes[1, :3]:
        ax.set_xlabel("Kernel time (s)", fontsize=7)
    for ax in axes.ravel()[len(panels):]:
        ax.axis("off")
    fig.tight_layout()
    save(fig, "fig4_ablation")
    return records


def draw_error(pairs, ladder):
    element = []
    for pair in pairs:
        if pair["threads"] != 1 or not in_paper(pair):
            continue
        if pair["method"] in {
            "nichenet_single_false",
            "arboreto_genie3",
            "arboreto_grnboost2",
        }:
            continue
        err = pair["fast"]["max_abs"]
        if err is None:
            err = pair["official"]["max_abs"]
        if err is None:
            continue
        element.append((pair, err))
    for rung in ladder["rungs"]:
        element.append((
            {
                "task": "CSOmap affinity",
                "subset_zh": f"{rung['n_cells']}×{rung['n_genes']}",
                "family": "affinity",
                "method": "csomap",
            },
            rung["max_abs_all"],
        ))
    order = [
        "singscore", "singscore KEGG", "AUCell", "GSVA z-score", "GSVA PLAGE", "GSVA ssGSEA",
        "VAM", "AddModuleScore", "VIPER", "PAGODA2 Gram", "PAGODA2 irlba", "Brunet",
        "NicheNet single=TRUE", "CellOracle", "CSOmap affinity",
    ]
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 4.6), gridspec_kw={"width_ratios": [1.45, 1]})
    ax, ax_r = axes
    style_ax(ax)
    style_ax(ax_r)
    positions = {name: index for index, name in enumerate(order)}
    grouped = {name: [] for name in order}
    for pair, err in element:
        name = pair["task"]
        if name in grouped:
            grouped[name].append((pair, err))
    for name, items in grouped.items():
        n = len(items)
        if n == 0:
            continue
        if n == 1:
            offsets = [0.0]
        else:
            span = min(0.62, 0.14 * (n - 1))
            offsets = [-span / 2 + span * i / (n - 1) for i in range(n)]
        for (pair, err), dx in zip(items, offsets):
            x = positions[name] + dx
            if err == 0:
                ax.scatter(
                    x, 1e-16, marker="o", facecolors="none",
                    edgecolors=OKABE.get(pair["family"], "#222222"), s=22, zorder=3, linewidths=1.0,
                )
            else:
                ax.scatter(x, err, marker="o", color=OKABE.get(pair["family"], "#222222"), s=22, zorder=3)
    # CellOracle coefficient mean is a second statistic on the same call
    oracle = next(pair for pair in pairs if pair["method"] == "celloracle_full_net")
    ax.scatter(
        positions["CellOracle"] + 0.18,
        oracle["fast"]["max_abs_coef"],
        marker="D", color=OKABE["oracle"], s=28, zorder=3,
    )
    ax.axhline(1e-6, color="#666666", lw=0.7, ls="--")
    ax.axhline(2e-4, color="#D55E00", lw=0.7, ls=":")
    ax.text(len(order) - 1.05, 1.35e-6, "1e-6", color="#666666", fontsize=7, ha="right")
    ax.text(len(order) - 1.05, 2.6e-4, "2e-4", color="#D55E00", fontsize=7, ha="right")
    ax.text(0.01, 0.055, "open circle = 0", transform=ax.transAxes, fontsize=7, ha="left", va="bottom")
    ax.annotate(
        "coef. mean",
        xy=(positions["CellOracle"] + 0.18, oracle["fast"]["max_abs_coef"]),
        xytext=(8, -12), textcoords="offset points", fontsize=7, color=OKABE["oracle"],
    )
    ax.set_yscale("log")
    ax.set_ylim(3e-17, 5e-4)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, fontsize=6.5, rotation=55, ha="right")
    ax.set_ylabel("Maximum absolute error", fontsize=9)
    rank = [
        ("GENIE3, all entries", 0.985, OKABE["tree"]),
        ("GENIE3, per target", 0.974, OKABE["tree"]),
        ("GRNBoost2, all entries", 0.618, "#C47A9A"),
        ("GRNBoost2, per target", 0.708, "#C47A9A"),
        ("NicheNet, multi-ligand", 0.646, OKABE["ligand"]),
    ]
    ax_r.barh(range(len(rank)), [value for _, value, _ in rank], color=[color for _, _, color in rank], height=0.62)
    ax_r.set_yticks(range(len(rank)))
    ax_r.set_yticklabels([name for name, _, _ in rank], fontsize=8)
    ax_r.set_xlim(0, 1)
    ax_r.set_xlabel("Spearman correlation", fontsize=9)
    ax_r.invert_yaxis()
    ax.text(-0.16, 1.04, "A", transform=ax.transAxes, fontsize=11, fontproperties=LATIN)
    ax_r.text(-0.18, 1.04, "B", transform=ax_r.transAxes, fontsize=11, fontproperties=LATIN)
    fig.tight_layout()
    save(fig, "fig5_error")


def draw_scale(pairs, ladder):
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 3.5))
    ax_c, ax_g, ax_n = axes
    for ax in axes:
        style_ax(ax)
    labels = [f"{rung['n_cells']}×{rung['n_genes']}" for rung in ladder["rungs"]]
    x = range(len(labels))
    fast = [rung["fast_median_s"] for rung in ladder["rungs"]]
    official = [rung["official_median_s"] for rung in ladder["rungs"]]
    fast_err = [
        [med - min(rung["fast_kernel_s"]), max(rung["fast_kernel_s"]) - med]
        for rung, med in zip(ladder["rungs"], fast)
    ]
    off_err = [
        [med - min(rung["official_kernel_s"]), max(rung["official_kernel_s"]) - med]
        for rung, med in zip(ladder["rungs"], official)
    ]
    ax_c.errorbar(x, official, yerr=list(zip(*off_err)), fmt="s-", color=OKABE["author"], ms=3.5, lw=1.2, capsize=2, label="Author")
    ax_c.errorbar(x, fast, yerr=list(zip(*fast_err)), fmt="o-", color=OKABE["rewritten"], ms=3.5, lw=1.2, capsize=2, label="Rewritten")
    ax_c.set_yscale("log")
    ax_c.set_xticks(list(x))
    ax_c.set_xticklabels(labels, rotation=55, ha="right", fontsize=6, fontproperties=LATIN)
    ax_c.set_ylabel("Kernel time (s)", fontsize=8)
    ax_c.legend(fontsize=6, frameon=False)

    nested_order = [
        "pbmc3k__c800_g2000",
        "pbmc3k__c800_g10000",
        "pbmc3k__c2700_g2000",
        "pbmc3k__c2700_g10000",
    ]
    nested = []
    for subset in nested_order:
        hit = [
            pair for pair in pairs
            if pair["subset"] == subset and pair["method"] == "gsva_zscore" and pair["threads"] == 1
        ]
        if len(hit) != 1:
            raise SystemExit(f"nested {subset}: {len(hit)}")
        nested.append(hit[0])
    xn = range(len(nested))
    ax_g.errorbar(
        xn,
        [pair["official"]["t_med"] for pair in nested],
        yerr=[
            [pair["official"]["t_med"] - pair["official"]["t_min"] for pair in nested],
            [pair["official"]["t_max"] - pair["official"]["t_med"] for pair in nested],
        ],
        fmt="s-", color=OKABE["author"], ms=4, lw=1.2, capsize=2, label="Author",
    )
    ax_g.errorbar(
        xn,
        [pair["fast"]["t_med"] for pair in nested],
        yerr=[
            [pair["fast"]["t_med"] - pair["fast"]["t_min"] for pair in nested],
            [pair["fast"]["t_max"] - pair["fast"]["t_med"] for pair in nested],
        ],
        fmt="o-", color=OKABE["rewritten"], ms=4, lw=1.2, capsize=2, label="Rewritten",
    )
    ax_g.set_yscale("log")
    ax_g.set_xticks(list(xn))
    ax_g.set_xticklabels(
        ["800×2000", "800×10000", "2700×2000", "2700×10000"],
        rotation=55, ha="right", fontsize=6.5, fontproperties=LATIN,
    )
    ax_g.set_ylabel("Kernel time (s)", fontsize=8)
    ax_g.legend(fontsize=6, frameon=False, loc="center left")

    # separated single-run Net comparison; not on the same axis as the medians
    ax_n.scatter([0, 1], [7364.742, 13.489374], c=[OKABE["author"], OKABE["rewritten"]], s=42, zorder=3)
    for xpos, value, label in ((0, 7364.742, "7365"), (1, 13.489, "13.5")):
        ax_n.text(xpos, value * 1.35, label, ha="center", va="bottom", fontsize=7)
    ax_n.set_yscale("log")
    ax_n.set_ylim(8, 2.2e4)
    ax_n.set_xlim(-0.6, 1.6)
    ax_n.set_xticks([0, 1])
    ax_n.set_xticklabels(["Author 1.4", "Current"], fontsize=8)
    ax_n.set_ylabel("Single-run time (s)", fontsize=8)
    for ax, letter in zip(axes, "ABC"):
        ax.text(-0.18, 1.06, letter, transform=ax.transAxes, fontsize=11, fontproperties=LATIN)
    fig.tight_layout()
    save(fig, "fig6_scale")
    return nested


def inject_summary_units(units):
    """Fast kernel times for Brunet, GENIE3, GRNBoost2 and multi-ligand forests
    live in summary files. The matching row.json files are earlier blocked probes.
    """
    specs = []
    with (BENCH / "nmf_iterative_summary.json").open() as handle:
        item = json.load(handle)
        specs.append(("nmf_iterative_brunet", "pbmc3k__c800_g2000", "default", item))
    with (BENCH / "nichenet_single_false_summary.json").open() as handle:
        item = json.load(handle)
        specs.append(("nichenet_single_false", "pbmc3k__c800_g2000", "prior", item))
    with (BENCH / "arboreto_genie3_grnboost2_summary.json").open() as handle:
        item = json.load(handle)
        specs.append(("arboreto_genie3", "pbmc3k__c80_g40", "default", item["methods"]["genie3"]))
        specs.append(("arboreto_grnboost2", "pbmc3k__c80_g40", "default", item["methods"]["grnboost2"]))
    for method, subset, gene_sets, item in specs:
        for arm, time_key, rss_key in (
            ("fast", "fast_kernel_s", "fast_rss_kb"),
            ("official", "official_kernel_s", "official_rss_kb"),
        ):
            times = [float(value) for value in item[time_key]]
            rss = [mib(value) for value in item[rss_key]]
            units.append({
                "grid": "extra",
                "subset": subset,
                "subset_zh": short_subset(subset),
                "method": method,
                "task": short_task(method, gene_sets),
                "gene_sets": gene_sets,
                "threads": 1,
                "arm": arm,
                "ablation": "default",
                "n": len(times),
                "times": times,
                "t_med": median(times),
                "t_min": min(times),
                "t_max": max(times),
                "rss_med": median(rss),
                "max_abs": item.get("max_abs_WH") if method.startswith("nmf") else None,
                "max_abs_coef": None,
                "family": family_of(method),
                "source": "summary",
            })
    return units


def draw_occupancy():
    rows = [
        ("singscore", (0, 1, 0, 1)),
        ("GSVA z-score", (0, 1, 0, 0)),
        ("GSVA PLAGE", (1, 1, 0, 0)),
        ("GSVA ssGSEA", (0, 1, 1, 1)),
        ("AUCell", (0, 1, 1, 0)),
        ("VAM", (0, 1, 1, 0)),
        ("AddModuleScore", (1, 1, 1, 1)),
        ("VIPER", (0, 1, 1, 1)),
        ("PAGODA2", (1, 1, 0, 1)),
        ("NNDSVD", (1, 0, 0, 1)),
        ("Brunet", (1, 1, 1, 1)),
        ("NicheNet single=TRUE", (1, 1, 1, 0)),
        ("NicheNet single=FALSE", (1, 1, 1, 1)),
        ("CellOracle", (1, 0, 1, 1)),
        ("CSOmap", (0, 0, 1, 1)),
        ("GENIE3", (1, 1, 1, 0)),
        ("GRNBoost2", (1, 1, 1, 1)),
        ("scTenifoldNet", (1, 1, 1, 1)),
        ("scTenifoldKnk", (0, 0, 1, 1)),
        ("stumps, depth 1", (1, 0, 0, 1)),
        ("CellChat", (1, 1, 1, 0)),
        ("WGCNA", (1, 0, 1, 0)),
    ]
    headers = ["Tensorization", "Aggregates", "Blocking", "Reuse"]
    letters = ["A", "B", "C", "D"]
    n = len(rows)
    fig, ax = plt.subplots(figsize=(7.2, 8.4))
    ax.set_xlim(-0.55, 4.35)
    ax.set_ylim(n - 0.5, -1.7)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    for j, (name, letter) in enumerate(zip(headers, letters)):
        ax.text(j + 0.5, -1.25, name, ha="center", va="center", fontsize=8, color=OPERATOR_COLOR[j])
        ax.text(j + 0.5, -0.55, letter, ha="center", va="center", fontsize=9, color=OPERATOR_COLOR[j])
    for i, (name, flags) in enumerate(rows):
        ax.text(-0.12, i, name, ha="right", va="center", fontsize=8)
        for j, used in enumerate(flags):
            ax.add_patch(Rectangle(
                (j + 0.08, i - 0.32), 0.84, 0.64,
                facecolor=OPERATOR_COLOR[j] if used else "white",
                edgecolor=OPERATOR_COLOR[j], linewidth=0.6,
            ))
    fig.tight_layout()
    save(fig, "fig3_operator_occupancy")


def draw_removed(plot=True):
    """Earlier synthetic wall-clock runs. Not the public-matrix kernel protocol."""
    speed = [
        ("CellChat, 1,000 cells x 200 LR", 3.981 / 0.351450, "cellchat"),
        ("CellChat, 5,000 cells x 500 LR", 130.043 / 6.631924, "cellchat"),
        ("CellChat, 20,000 cells x 3,233 LR", 1579.741 / 59.206289, "cellchat"),
        ("WGCNA, n = 2,000", 0.556 / 0.087834, "wgcna"),
    ]
    memory = [
        ("CellChat, 1,000 cells x 200 LR", 677261312 / 159838208, "cellchat"),
        ("CellChat, 5,000 cells x 500 LR", 1004228608 / 1408000000, "cellchat"),
        ("CellChat, 20,000 cells x 3,233 LR", 12224856064 / 35262177280, "cellchat"),
    ]
    if plot:
        fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.15), gridspec_kw={"wspace": 0.72})
        draw_ratio_panel(axes[0], speed, "Speedup  (author wall / rewritten wall)")
        draw_ratio_panel(axes[1], memory, "Memory ratio  (author RSS / rewritten RSS)")
        for ax, letter in zip(axes, "AB"):
            ax.text(-0.28, 1.04, letter, transform=ax.transAxes, fontsize=12, fontproperties=LATIN)
        handles = [
            Line2D([0], [0], marker="s", color=OKABE["cellchat"], linestyle="", markersize=7, label="CellChat"),
            Line2D([0], [0], marker="s", color=OKABE["wgcna"], linestyle="", markersize=7, label="WGCNA"),
        ]
        fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=8, bbox_to_anchor=(0.5, -0.08))
        fig.subplots_adjust(left=0.28, right=0.98, bottom=0.28, top=0.92, wspace=0.85)
        fig.savefig(FIG / "fig7_removed_kernels.png", dpi=220, bbox_inches="tight")
        fig.savefig(FIG / "fig7_removed_kernels.pdf", bbox_inches="tight")
        plt.close(fig)
    return [
        {"算法": "CellChat", "规模": "1000 cells x 200 LR, boot=20", "协议": "合成，单次，线程 16", "作者秒": 3.981, "改写秒": 0.351450, "时间比": 3.981 / 0.351450, "作者字节": 677261312, "改写字节": 159838208},
        {"算法": "CellChat", "规模": "5000 cells x 500 LR, boot=100", "协议": "合成，单次，线程 16", "作者秒": 130.043, "改写秒": 6.631924, "时间比": 130.043 / 6.631924, "作者字节": 1004228608, "改写字节": 1408000000},
        {"算法": "CellChat", "规模": "20000 cells x 3233 LR", "协议": "合成，种子 21/22/23 的中位数，产品臂含线程", "作者秒": 1579.741, "改写秒": 59.206289, "时间比": 1579.741 / 59.206289, "作者字节": 12224856064, "改写字节": 35262177280},
        {"算法": "WGCNA", "规模": "n=2000 unsigned TOM", "协议": "合成，种子 21/22/23 的中位数，线程 16", "作者秒": 0.556, "改写秒": 0.087834, "时间比": 0.556 / 0.087834, "作者字节": None, "改写字节": None},
    ]


SCALE_LABELS = {
    "singscore": "singscore",
    "gsva_zscore": "GSVA z-score",
    "gsva_plage": "GSVA PLAGE",
    "gsva_ssgsea": "GSVA ssGSEA",
    "aucell": "AUCell",
    "vam": "VAM",
    "viper": "VIPER",
    "addmodulescore": "AddModuleScore",
    "pagoda_gram": "PAGODA2 Gram",
    "pagoda_irlba": "PAGODA2 irlba",
    "nndsvd": "NNDSVD",
    "brunet": "Brunet",
    "nichenet_true": "NicheNet single=TRUE",
    "nichenet_false": "NicheNet single=FALSE",
    "wgcna": "WGCNA",
    "cellchat": "CellChat",
    "genie3": "GENIE3",
    "grnboost2": "GRNBoost2",
    "celloracle": "CellOracle",
    "sctenifold_net": "scTenifoldNet",
    "sctenifold_knk": "scTenifoldKnk",
    "csomap": "CSOmap",
}


def _scale_points(rungs, arm):
    status_key = f"{arm}_status"
    median_key = f"{arm}_median_s"
    times_key = f"{arm}_times"
    xs, ys, censored = [], [], []
    for rung in rungs:
        n = rung.get("n")
        if n is None:
            continue
        status = rung.get(status_key)
        med = rung.get(median_key)
        times = rung.get(times_key) or []
        if status == "ok" and med:
            xs.append(n)
            ys.append(med)
        elif status in {"censored_timeout", "oom", "fail"}:
            observed = med if med else (times[0] if times else None)
            censored.append((n, observed, status))
        elif status == "not_run":
            continue
    return xs, ys, censored


def draw_scale_all():
    path = BENCH / "scale_all_algorithms.json"
    with path.open() as handle:
        doc = json.load(handle)
    blocks = [(name, block) for name, block in doc.get("algorithms", {}).items() if block.get("rungs")]
    if not blocks:
        raise SystemExit("scale ladder has no rungs")
    ncol = 4
    nrow = math.ceil(len(blocks) / ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(7.8, 2.35 * nrow), squeeze=False)
    flat = list(axes.ravel())
    for ax, (name, block) in zip(flat, blocks):
        style_ax(ax)
        rungs = sorted(block["rungs"], key=lambda item: (item["n"], item.get("n_genes") or 0))
        axis = block.get("axis") or rungs[0].get("axis") or "n"
        fixed = block.get("n_genes_fixed")
        if axis == "cells" and fixed:
            axis_label = f"Cells ({fixed} genes)"
        elif axis == "genes":
            axis_label = "Genes"
        else:
            axis_label = "Cells"
        pending = []
        for arm, color, marker in (
            ("official", OKABE["author"], "s"),
            ("fast", OKABE["rewritten"], "o"),
        ):
            xs, ys, censored = _scale_points(rungs, arm)
            if xs:
                ax.plot(xs, ys, color=color, lw=1.0, marker=marker, ms=3.2, zorder=3)
            known = [(item[0], item[1]) for item in censored if item[1]]
            unknown = [item[0] for item in censored if not item[1]]
            if known:
                ax.scatter(
                    [item[0] for item in known], [item[1] for item in known],
                    marker="x", c=color, s=18, linewidths=0.9, zorder=4,
                )
            if unknown:
                pending.append((color, unknown))
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_title(SCALE_LABELS.get(name, name), fontsize=7, loc="left")
        ax.set_xlabel(axis_label, fontsize=6.5)
        if pending:
            ymin, ymax = ax.get_ylim()
            top = ymax * 1.35
            ax.set_ylim(ymin, top)
            for color, unknown in pending:
                ax.scatter(unknown, [top] * len(unknown), marker="x", c=color, s=16, linewidths=0.8, zorder=4, clip_on=False)
    for ax in flat[len(blocks):]:
        ax.axis("off")
    for ax in axes[:, 0]:
        if ax.axison:
            ax.set_ylabel("Kernel time (s)", fontsize=7)
    handles = [
        Line2D([0], [0], color=OKABE["author"], marker="s", ms=4, lw=1.0, label="Author"),
        Line2D([0], [0], color=OKABE["rewritten"], marker="o", ms=4, lw=1.0, label="Rewritten"),
        Line2D([0], [0], color="#444444", marker="x", lw=0, ms=5, label="Censored"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=8, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    save(fig, "fig6_scale")
    return doc


def scale_table_rows(doc):
    rows = []
    for name, block in doc.get("algorithms", {}).items():
        for rung in block.get("rungs", []):
            fast_times = rung.get("fast_times") or []
            off_times = rung.get("official_times") or []
            ratio = None
            if (
                rung.get("status") == "paired"
                and rung.get("fast_median_s")
                and rung.get("official_median_s")
                and rung.get("official_status") == "ok"
                and rung.get("fast_status") == "ok"
            ):
                ratio = rung["official_median_s"] / rung["fast_median_s"]
            rows.append({
                "算法": SCALE_LABELS.get(name, name),
                "轴": rung.get("axis") or block.get("axis"),
                "规模": rung.get("n"),
                "固定基因数": block.get("n_genes_fixed") if (rung.get("axis") or block.get("axis")) == "cells" else None,
                "状态": rung.get("status"),
                "改写状态": rung.get("fast_status"),
                "作者状态": rung.get("official_status"),
                "改写三次或单次秒": ";".join(str(value) for value in fast_times),
                "改写中位秒": rung.get("fast_median_s"),
                "作者三次或单次秒": ";".join(str(value) for value in off_times),
                "作者中位秒": rung.get("official_median_s"),
                "中位数之比": ratio,
                "改写峰值MiB": rung.get("fast_rss_mib_median"),
                "作者峰值MiB": rung.get("official_rss_mib_median"),
                "最大绝对误差": rung.get("max_abs"),
                "仅改写": bool(rung.get("fast_only")),
                "来源": rung.get("source") or "this_run",
                "设计": block.get("design") or "",
            })
    return rows


def main():
    rows = load_rows()
    units = inject_summary_units(aggregate(rows))
    pairs = pair_units(units)
    with LADDER.open() as handle:
        ladder = json.load(handle)

    wb = Workbook()
    wb.active.title = "说明"
    notes = [
        "本表由 paper-benchmark 的 row.json 与 csomap_ladder_summary.json 汇总，不跨任务平均加速比。",
        "核时间从导入完成且矩阵在内存之后开始，在写出之前结束。峰值内存为 rss_kb/1024，单位 MiB，包含解释器。",
        "每个单元三个新进程，先改写实现后作者实现。中位数是三次的中位数；最小和最大是这三次的范围，不是置信区间。",
        "中位数之比 = 作者中位核时间 / 改写实现中位核时间，只在同一单元内计算。",
        "图2只画材料与方法中列出的矩阵、线程上限为 1、并且两侧都有作者函数的完整调用。嵌套 GSVA 和 CSOmap 阶梯放在图6。局部 CellOracle、五 motif cisTarget，以及未写入正文的其他子集不进入图。",
        "图5空心圆表示最大绝对误差为 0，画在对数坐标下限，不表示 1e-16。CellOracle 菱形是系数均值，圆点是全部统计量。",
        "图6是各优化算法的规模阶梯，纵轴为核时间的对数。删失档用叉号标出，不连成有时间的线段，也不填写比值。计划改为只测改写实现之后的档没有新的作者时间。",
        "图7是 scTenifoldNet 与 scTenifoldKnk 各自 README 中的 Historical runtime / Runtime (historical) 细胞×基因阶梯，不是图2的公开矩阵三次中位数，也不并入图2。",
        "「规模阶梯」工作表是 scale_all_algorithms.json。中位数之比只在两侧状态都为 ok 的成对档计算。",
        "先前移除工作表是 CellChat 与 WGCNA 的 16 线程墙钟，不是线程上限为 1 的核时间，不画成图，也不并入图2。未发表的小鼠矩阵、局部 CellOracle、五 motif cisTarget 与 VISION 不入图。",
        "scTenifoldKnk 工作表是改写实现内部比较，不是相对 R 包的作者对照。",
        "PAGODA2 Gram 与 irlba 的差来自两种奇异值程序，双方同用 irlba 的一行单独列出。",
    ]
    for line in notes:
        wb.active.append([line])
    wb.active.column_dimensions["A"].width = 120

    time_headers = list(pair_record(pairs[0], "").keys())
    time_rows = []
    for pair in pairs:
        if not in_paper(pair):
            figure = "未纳入正文"
        elif pair["method"] in SKIP_METHODS:
            figure = "不入图"
        elif pair["threads"] != 1:
            figure = "线程扫描"
        elif pair["subset"] in {"pbmc3k__c800_g10000", "pbmc3k__c2700_g2000", "pbmc3k__c2700_g10000"}:
            figure = "嵌套GSVA，未单独成图"
        elif on_time_figure(pair):
            figure = "图2A"
        else:
            figure = "补充"
        time_rows.append(pair_record(pair, figure))
    write_sheet(wb, "时间与内存", time_headers, [row for row in time_rows if row["图"] != "未纳入正文"])
    write_sheet(wb, "未纳入正文", time_headers, [row for row in time_rows if row["图"] == "未纳入正文"])

    scale_rows = []
    for rung in ladder["rungs"]:
        scale_rows.append({
            "细胞": rung["n_cells"],
            "基因": rung["n_genes"],
            "改写三次秒": ";".join(str(value) for value in rung["fast_kernel_s"]),
            "改写中位秒": rung["fast_median_s"],
            "作者三次秒": ";".join(str(value) for value in rung["official_kernel_s"]),
            "作者中位秒": rung["official_median_s"],
            "中位数之比": rung["official_median_s"] / rung["fast_median_s"],
            "改写峰值MiB": median(rung["fast_rss_kb"]) / 1024,
            "作者峰值MiB": median(rung["official_rss_kb"]) / 1024,
            "亲和力最大绝对误差": rung["max_abs_all"],
        })
    write_sheet(wb, "CSOmap规模", list(scale_rows[0].keys()), scale_rows)

    ablation_rows = draw_ablation(units)
    write_sheet(wb, "算子消融", list(ablation_rows[0].keys()), ablation_rows)

    net_rows = [
        {
            "对象": "scTenifoldNet",
            "范围": "40 基因，其中 12 个全零",
            "协议": "两侧距离低于 1e-12 时先取该下限，再做 Box–Cox",
            "作者": "作者距离",
            "改写": "取下限后的 Z",
            "差": 1e-13,
            "备注": "现行接受检验；atol 1e-8",
        },
        {
            "对象": "scTenifoldNet",
            "范围": "2000 基因完整流程，单次",
            "协议": "距离下限加入之前",
            "作者": 7364.742,
            "改写": 13.489374,
            "差": "原始 Z 未达到 1e-8",
            "备注": "作者峰值 2.490 GB，现行 1.356 GB；不是三次中位数，未按现行定义重测",
        },
        {
            "对象": "scTenifoldKnk",
            "范围": "128 基因，3 个敲除，只返回分数相对保留网络",
            "协议": "改写实现内部，三次单线程进程，共享 ARPACK 初值",
            "作者": 0.010925458744168282,
            "改写": 0.010892583057284355,
            "差": 0,
            "备注": "峰值 102.36 MiB 到 105.86 MiB；不是相对 R 包",
        },
        {
            "对象": "scTenifoldKnk",
            "范围": "800 细胞、128 基因，默认三次敲除",
            "协议": "改写实现内部",
            "作者": 0.08826950006186962,
            "改写": 0.08867529174312949,
            "差": 0,
            "备注": "逐位相同的是记录输出；不是 2000 基因流程",
        },
    ]
    write_sheet(wb, "scTenifold", list(net_rows[0].keys()), net_rows)
    removed_rows = draw_removed(plot=False)
    write_sheet(wb, "先前移除", list(removed_rows[0].keys()), removed_rows)
    scale_doc = json.loads((BENCH / "scale_all_algorithms.json").read_text())
    ladder_rows = scale_table_rows(scale_doc)
    if ladder_rows:
        write_sheet(wb, "规模阶梯", list(ladder_rows[0].keys()), ladder_rows)
    wb.save(OUT_XLSX)

    draw_occupancy()
    shown = draw_time_memory(pairs)
    tenifold_ladders = draw_tenifold_readme()
    draw_error(pairs, ladder)
    draw_scale_all()
    print("pairs", len(pairs), "fig2", len(shown))
    print(
        "fig7 tenifold rungs",
        len(tenifold_ladders["net"]),
        "net /",
        len(tenifold_ladders["knk"]),
        "knk",
    )
    print("xlsx", OUT_XLSX)


def _write_rows(path, sheets):
    wb = Workbook()
    default = wb.active
    for title, rows in sheets:
        write_sheet(wb, title, list(rows[0].keys()), rows)
    wb.remove(default)
    path.parent.mkdir(parents=True, exist_ok=True)
    wb.save(path)


def _ablation_plot_rows(units):
    specs = [
        ("singscore", "PBMC 800×2000", [
            ("On", "primary", "singscore", None),
            ("D off", "ablation", "singscore", "rank_each_set"),
            ("Per-set loop", "ablation", "singscore", "python_loop"),
            ("Cell blocks", "ablation", "singscore", "cell_chunk"),
        ]),
        ("PAGODA2", "PBMC 800×2000", [
            ("On", "primary", "pagoda_pc1", None),
            ("No shared mean", "ablation", "pagoda_pc1", "own_means"),
            ("No width group", "ablation", "pagoda_pc1", "no_group"),
            ("Full SVD", "ablation", "pagoda_pc1", "full_svd"),
        ]),
        ("Shared moments", "three scores", [
            ("On", "ablation_default", "workflow", "default"),
            ("Separate", "ablation", "workflow", "independent"),
        ]),
        ("NNDSVD", "k = 4, 8, 12", [
            ("On", "ablation_default", "nmf_multik", "default"),
            ("Separate k", "ablation", "nmf_multik", "separate"),
        ]),
        ("Stumps", "80×30, 20 trees", [
            ("On", "ablation", "arboreto_center", "default"),
            ("Re-center", "ablation_recenter", "arboreto_center", "recenter_each_block"),
        ]),
    ]
    records = []
    for title, note, conditions in specs:
        for label, source, method, ablation in conditions:
            unit = _one_unit(units, method, source, ablation if source != "ablation_recenter" else None)
            records.append({
                "面板": title,
                "范围": note,
                "条件": label,
                "算子开启": label == "On",
                "三次秒": ";".join(f"{value:.6g}" for value in unit["times"]),
                "中位秒": unit["t_med"],
                "最小秒": unit["t_min"],
                "最大秒": unit["t_max"],
            })
    tenifold = json.loads(
        Path("/root/data/github/Fast-algorithms/CellWorkflow/benchmarks/round2/results/tenifold.json").read_text()
    )
    knk = tenifold["cases"]["knk_scores"]["runs"]
    keep_med, keep_lo, keep_hi, keep_times = _arm_stats(knk["baseline"])
    drop_med, drop_lo, drop_hi, drop_times = _arm_stats(knk["current"])
    for label, med, lo, hi, times, on in (
        ("Keep KO matrices", keep_med, keep_lo, keep_hi, keep_times, False),
        ("Scores only", drop_med, drop_lo, drop_hi, drop_times, True),
    ):
        records.append({
            "面板": "scTenifoldKnk",
            "范围": "128 genes, 3 knockouts; rewritten vs rewritten",
            "条件": label,
            "算子开启": on,
            "三次秒": ";".join(f"{value:.6g}" for value in times),
            "中位秒": med,
            "最小秒": lo,
            "最大秒": hi,
        })
    for label, seconds, on in (("Secular", 13.489374, True), ("Direct SVD", 7914.264135, False)):
        records.append({
            "面板": "scTenifoldNet",
            "范围": "2000 genes, one run, before the distance floor",
            "条件": label,
            "算子开启": on,
            "三次秒": str(seconds),
            "中位秒": seconds,
            "最小秒": seconds,
            "最大秒": seconds,
        })
    return records


def _fig5_rows(pairs, ladder):
    element = []
    for pair in pairs:
        if pair["threads"] != 1 or not in_paper(pair):
            continue
        if pair["method"] in {"nichenet_single_false", "arboreto_genie3", "arboreto_grnboost2"}:
            continue
        err = pair["fast"]["max_abs"]
        if err is None:
            err = pair["official"]["max_abs"]
        if err is None:
            continue
        element.append({
            "面板": "A",
            "任务": pair["task"],
            "子集": pair["subset_zh"],
            "最大绝对误差": err,
            "图上标记": "空心圆" if err == 0 else "实心圆",
            "系数均值最大绝对误差": pair["fast"].get("max_abs_coef"),
        })
    for rung in ladder["rungs"]:
        err = rung["max_abs_all"]
        element.append({
            "面板": "A",
            "任务": "CSOmap affinity",
            "子集": f"{rung['n_cells']}×{rung['n_genes']}",
            "最大绝对误差": err,
            "图上标记": "空心圆" if err == 0 else "实心圆",
            "系数均值最大绝对误差": None,
        })
    rank = [
        {"面板": "B", "条目": "GENIE3, all entries", "Spearman": 0.985},
        {"面板": "B", "条目": "GENIE3, per target", "Spearman": 0.974},
        {"面板": "B", "条目": "GRNBoost2, all entries", "Spearman": 0.618},
        {"面板": "B", "条目": "GRNBoost2, per target", "Spearman": 0.708},
        {"面板": "B", "条目": "NicheNet, multi-ligand", "Spearman": 0.646},
    ]
    return element, rank


def _fig6_axis_name(block, rung):
    axis = rung.get("axis") or block.get("axis")
    fixed = block.get("n_genes_fixed")
    if axis == "cells" and fixed:
        return f"Cells ({fixed} genes)"
    if axis == "genes":
        return "Genes"
    return "Cells"


def export_figure_data():
    """Write one workbook per figure. Does not redraw the PNGs."""
    data = OUT_XLSX.parent
    rows = load_rows()
    units = inject_summary_units(aggregate(rows))
    pairs = pair_units(units)
    with LADDER.open() as handle:
        ladder = json.load(handle)
    shown = [pair for pair in pairs if on_time_figure(pair)]

    _write_rows(data / "fig1_schematic.xlsx", [(
        "说明",
        [{"说明": "图1是四个算子的示意图，没有测量数据，因此没有绘图用的数值表。"}],
    )])

    speed = _merge_ratios(shown, lambda pair: pair["ratio"])
    memory = _merge_ratios(
        shown,
        lambda pair: (
            pair["official"]["rss_med"] / pair["fast"]["rss_med"]
            if pair["official"]["rss_med"] and pair["fast"]["rss_med"] else None
        ),
    )
    plotted = []
    for panel, items in (("A", speed), ("B", memory)):
        for task, med, lo, hi, family in sorted(items, key=lambda item: item[1], reverse=True):
            plotted.append({
                "面板": panel,
                "任务": task,
                "族": family,
                "中位数": med,
                "最小": lo,
                "最大": hi,
            })
    units_rows = [pair_record(pair, "图2") for pair in shown]
    _write_rows(data / "fig2_time_memory.xlsx", [("绘图", plotted), ("单元", units_rows)])

    occupancy = [
        ("singscore", (0, 1, 0, 1)),
        ("GSVA z-score", (0, 1, 0, 0)),
        ("GSVA PLAGE", (1, 1, 0, 0)),
        ("GSVA ssGSEA", (0, 1, 1, 1)),
        ("AUCell", (0, 1, 1, 0)),
        ("VAM", (0, 1, 1, 0)),
        ("AddModuleScore", (1, 1, 1, 1)),
        ("VIPER", (0, 1, 1, 1)),
        ("PAGODA2", (1, 1, 0, 1)),
        ("NNDSVD", (1, 0, 0, 1)),
        ("Brunet", (1, 1, 1, 1)),
        ("NicheNet single=TRUE", (1, 1, 1, 0)),
        ("NicheNet single=FALSE", (1, 1, 1, 1)),
        ("CellOracle", (1, 0, 1, 1)),
        ("CSOmap", (0, 0, 1, 1)),
        ("GENIE3", (1, 1, 1, 0)),
        ("GRNBoost2", (1, 1, 1, 1)),
        ("scTenifoldNet", (1, 1, 1, 1)),
        ("scTenifoldKnk", (0, 0, 1, 1)),
        ("stumps, depth 1", (1, 0, 0, 1)),
        ("CellChat", (1, 1, 1, 0)),
        ("WGCNA", (1, 0, 1, 0)),
    ]
    occ_rows = []
    for name, flags in occupancy:
        occ_rows.append({
            "计算核": name,
            "A 张量化": flags[0],
            "B 汇总量": flags[1],
            "C 流式与分块": flags[2],
            "D 结构复用": flags[3],
        })
    _write_rows(data / "fig3_operator_occupancy.xlsx", [("占用", occ_rows)])
    _write_rows(data / "fig4_ablation.xlsx", [("核时间", _ablation_plot_rows(units))])
    element, rank = _fig5_rows(pairs, ladder)
    _write_rows(data / "fig5_error.xlsx", [("逐元素误差", element), ("Spearman", rank)])

    scale_doc = json.loads((BENCH / "scale_all_algorithms.json").read_text())
    scale_rows = []
    for name, block in scale_doc.get("algorithms", {}).items():
        for rung in block.get("rungs", []):
            row = {
                "算法": SCALE_LABELS.get(name, name),
                "横轴名": _fig6_axis_name(block, rung),
                "规模": rung.get("n"),
                "改写状态": rung.get("fast_status"),
                "作者状态": rung.get("official_status"),
                "改写中位秒": rung.get("fast_median_s"),
                "作者中位秒": rung.get("official_median_s"),
                "改写次数秒": ";".join(str(value) for value in (rung.get("fast_times") or [])),
                "作者次数秒": ";".join(str(value) for value in (rung.get("official_times") or [])),
            }
            marks = []
            for arm, label in (("fast", "改写"), ("official", "作者")):
                status = rung.get(f"{arm}_status")
                med = rung.get(f"{arm}_median_s")
                if status == "ok" and med:
                    marks.append(f"{label}点")
                elif status in {"censored_timeout", "oom", "fail"}:
                    marks.append(f"{label}叉")
            row["图上标记"] = ";".join(marks)
            scale_rows.append(row)
    _write_rows(data / "fig6_scale.xlsx", [("阶梯", scale_rows)])

    ladders = load_tenifold_readme_ladders()
    fig7 = []
    for rung in ladders["net"]:
        fig7.append({
            "面板": "A scTenifoldNet time",
            "细胞×基因": rung["label"],
            "Official_s": rung["official_s"],
            "LocalFast_s": rung["fast_s"],
            "Official_GB": rung["official_gb"],
            "LocalFast_GB": rung["fast_gb"],
        })
    for rung in ladders["knk"]:
        fig7.append({
            "面板": "B scTenifoldKnk time",
            "细胞×基因": rung["label"],
            "Official_s": rung["official_s"],
            "LocalFast_s": rung["fast_s"],
            "Official_GB": None,
            "LocalFast_GB": None,
        })
    for rung in ladders["net"]:
        fig7.append({
            "面板": "C scTenifoldNet memory",
            "细胞×基因": rung["label"],
            "Official_s": rung["official_s"],
            "LocalFast_s": rung["fast_s"],
            "Official_GB": rung["official_gb"],
            "LocalFast_GB": rung["fast_gb"],
        })
    _write_rows(data / "fig7_tenifold_readme.xlsx", [("README阶梯", fig7)])
    print("wrote", data)


if __name__ == "__main__":
    main()
