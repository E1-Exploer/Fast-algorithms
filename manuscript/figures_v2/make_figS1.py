"""Generate Supplementary Fig. S1 from benchmarks/sclazy_extended_results.json."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
EXT_PATH = ROOT / "benchmarks" / "sclazy_extended_results.json"
MAIN_PATH = ROOT / "benchmarks" / "sclazy_full_results.json"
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


def main() -> None:
    ext = json.loads(EXT_PATH.read_text(encoding="utf-8"))
    main_d = json.loads(MAIN_PATH.read_text(encoding="utf-8"))

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.5, 4.4))

    # Panel A: Cross-dataset consistency (pbmc3k vs paul15)
    methods = [
        ("AddModuleScore", "AddModuleScore\n(vs Scanpy)"),
        ("singscore", "singscore"),
        ("JASMINE", "JASMINE"),
        ("AUCell", "AUCell"),
        ("VISION_GearyC", "VISION"),
        ("Hotspot", "Hotspot"),
        ("Morans_I", "Moran's I"),
        ("GSVA_PLAGE", "PLAGE"),
        ("GSVA_zscore", "z-score"),
    ]
    pbmc_vals = [main_d["single_method"][k]["speedup_vs_python_base"] for k, _ in methods]
    paul_vals = [ext["paul15_second_dataset"]["single_method"][k]["speedup"] for k, _ in methods]

    y = np.arange(len(methods))
    h = 0.36
    ax1.barh(y - h / 2, pbmc_vals, h, label="pbmc3k (human PBMC)", color="#1B9E77")
    ax1.barh(y + h / 2, paul_vals, h, label="paul15 (mouse marrow)", color="#7570B3")
    ax1.axvline(1.0, color="#666666", linestyle="--", linewidth=1.0)
    ax1.set_xscale("log")
    ax1.set_xlim(0.8, 65.0)
    ax1.set_yticks(y)
    ax1.set_yticklabels([m[1] for m in methods], fontsize=8.5)
    ax1.set_xlabel("Speed-up vs. same-language baseline (log)")
    ax1.set_title("A. Cross-dataset consistency (2 public tissues)")
    ax1.legend(frameon=False, fontsize=8, loc="upper right")

    # Panel B: Gene-set count scaling (10 -> 500 sets)
    gs = ext["geneset_count_ladder"]
    ks = [r["n_sets"] for r in gs]
    ax2.plot(ks, [r["ams_vs_scanpy_speedup"] for r in gs], "o-", color="#7570B3", linewidth=2.2, label="AddModuleScore vs Scanpy")
    ax2.plot(ks, [r["aucell_speedup"] for r in gs], "^-", color="#1B9E77", linewidth=2.2, label="AUCell vs naive-py")
    ax2.plot(ks, [r["jasmine_speedup"] for r in gs], "s-", color="#D95F02", linewidth=2.2, label="JASMINE vs naive-py")
    ax2.set_xscale("log")
    ax2.set_xlim(8, 950)
    ax2.set_ylim(0, 56)
    ax2.set_xticks(ks)
    ax2.set_xticklabels([str(k) for k in ks])
    ax2.set_xlabel("Number of gene sets (pbmc3k, 1 thread)")
    ax2.set_ylabel("Speed-up over baseline (fold)")
    ax2.set_title("B. Scaling with gene-set library size")
    ax2.legend(frameon=False, fontsize=8, loc="upper left")
    ax2.text(540, gs[-1]["aucell_speedup"], f"{gs[-1]['aucell_speedup']:.1f}×", va="center", ha="left", fontsize=8.5, fontweight="bold", color="#1B9E77")
    ax2.text(540, gs[-1]["ams_vs_scanpy_speedup"] + 1.5, f"{gs[-1]['ams_vs_scanpy_speedup']:.1f}×", va="center", ha="left", fontsize=8.5, fontweight="bold", color="#7570B3")
    ax2.text(540, gs[-1]["jasmine_speedup"] - 1.5, f"{gs[-1]['jasmine_speedup']:.1f}×", va="center", ha="left", fontsize=8.5, fontweight="bold", color="#D95F02")

    # Panel C: Multi-thread scaling (1 / 2 / 4 / 8 threads on REAL PBMC-10k after chunk parallelization)
    rw_path = ROOT / "benchmarks" / "sclazy_real_world_results.json"
    if rw_path.exists():
        rw = json.loads(rw_path.read_text(encoding="utf-8"))
        mt = rw["parallel_streaming_threads"]
        x_lbl = "Thread limit (real PBMC-10k × 5,154 genes)"
    else:
        mt = ext["multithread_scaling_10k"]
        x_lbl = "Thread limit (10,000 cells × 2,000 genes)"
    ths = [r["threads"] for r in mt]
    ax3.plot(ths, [r["stream_speedup_vs_1t"] for r in mt], "s-", color="#1B9E77", linewidth=2.3, label="Parallel StreamRankFamily")
    ax3.plot(ths, [r["aucell_speedup_vs_1t"] for r in mt], "o--", color="#7570B3", linewidth=2.0, label="Standalone AUCell")
    ax3.axhline(1.0, color="#999999", linestyle=":", linewidth=1.0)
    ax3.set_xticks(ths)
    ax3.set_xlabel(x_lbl)
    ax3.set_ylabel("Speed-up relative to 1 thread (fold)")
    ax3.set_title("C. Multi-thread scaling on real PBMC-10k")
    ax3.set_ylim(0.9, 1.95)
    ax3.legend(frameon=False, fontsize=8, loc="upper left")
    for r in mt:
        ax3.text(r["threads"], r["stream_speedup_vs_1t"] + 0.04, f"{r['stream_speedup_vs_1t']:.2f}×", ha="center", fontsize=8, fontweight="bold", color="#1B9E77")

    fig.tight_layout()
    for ext_f in ("png", "pdf"):
        fig.savefig(OUT_DIR / f"figS1_extended_benchmarks.{ext_f}", bbox_inches="tight")
    plt.close(fig)
    print(f"Generated Fig. S1 in {OUT_DIR}")


if __name__ == "__main__":
    main()
