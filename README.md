# scLazy · Exact-Equivalent Acceleration & Shared-Intermediate Engine for Single-Cell Analysis

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24834628.svg)](https://doi.org/10.5281/zenodo.24834628)
[![PyPI](https://img.shields.io/pypi/v/sclazy.svg)](https://pypi.org/project/sclazy/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**License** — `scLazy` is released under the [MIT License](LICENSE). Third-party public datasets (`10x Genomics pbmc3k`, `paul15`) and upstream reference methods remain governed by their original terms.

**scLazy** is a pure-CPU Python package with native `AnnData` (including `backed='r'` out-of-core `.h5ad`) integration that accelerates 14 core single-cell scoring, manifold/spatial autocorrelation, and gene regulatory network (GRN) algorithms while preserving every published statistical estimator exactly (maximum absolute error $0$ to $1.96 \times 10^{-13}$ against official R `GSVA 2.4.4` and reference formulas; VAM fixed-permutation distance error $2.36 \times 10^{-11}$, Gamma CDF error $5.88 \times 10^{-15}$; downstream clustering ARI $= 1.0000$):

1. **Compute once, share across methods (`sclazy.Session`)**: Lazily computes and reuses three compatible intermediate representations—gene moments (`AddModuleScore`, `GSVA z-score/PLAGE`, complete Gamma-calibrated `VAM`), expression rankings (`AUCell`, `GSVA ssGSEA`, `singscore`, `VIPER/aREA`, `JASMINE`), and sparse cell/spatial-neighborhood graphs & GRN priors (`VISION`, `Hotspot`, `Moran's I`, `scTenifoldNet`, `scTenifoldKnk`; with `cisTarget` included as an optional companion module)—while keeping each method's exact tie-breaking, control-sampling, and normalization rules unchanged.
2. **Blocked streaming, sparse moments & out-of-core `.h5ad` execution (`Session.run_rank_family`)**: Combines intermediate reuse with cell-blocked streaming so temporary rank arrays stay $O(G \times \text{chunk})$ rather than $O(G \times N)$. On `PBMC-68k` (68,551 cells), 4-method shared sorting (`AUCell + ssGSEA + JASMINE + VIPER/aREA`) cuts sort calls by **75%** (`2.68×` single-threaded / `4.26×` 4-thread, exact `0.0` error); on a real `108,717 × 21,648` `.h5ad` atlas, `backed='r'` streaming with `memmap_dir` runs in **1.71 GiB** peak OS RSS (`53–66 MiB` ΔRSS for backed moment scorers) versus `52.6 GiB` full dense materialization.
3. **Order-of-magnitude single-method acceleration on CPU**: Achieves **3.8×–10.8×** over official R packages (`Seurat`, `GSVA`, `AUCell`; **5.71×–7.89×** over sparse R `AUCell`/`UCell`), **2.08×–2.86×** over warmed `decoupler` (`110.0×` on `CollecTRI` `VIPER`), **1.23×–1.65×** over `pyVIPER` with **27.4×** lower memory, up to **42.4×** over `scanpy.tl.score_genes`, and **224.9× (1-core) to 468.5× (8-core)** over same-machine official R `scTenifoldKnk` (verified across 14 Windows, macOS `arm64`/`x86_64`, and Linux configurations, plus `10x Visium` human lymph-node spatial transcriptomics).

---

## Quick Navigation

| Workflow | Entry Point | Compute Requirement |
|---|---|---|
| **Exact-equivalence unit tests (3 s)** | `pytest tests/ -v` | CPU only |
| **Analyze your own `.h5ad` / `AnnData`** | `sess = sclazy.Session(adata)` → `sess.run_rank_family(...)` | CPU only (8–32 GB RAM) |
| **Reproduce core benchmarks (Figs. 2–4)** | `python benchmarks/reproduce_full.py` | CPU only (Python + optional R) |
| **Reproduce extended benchmarks (Fig. S1)** | `python benchmarks/reproduce_extended.py` | CPU only |
| **Rebuild all figures & submission `.docx`** | `python manuscript/figures_v2/make_v2_figures.py` | CPU only |

---

## Download & Installation

Requires **Python $\ge 3.10$** (`numpy >= 1.23`, `scipy >= 1.10`).

### Option 1: Install from PyPI (recommended)

```bash
# Core package
python -m pip install sclazy

# With AnnData + Numba acceleration (recommended)
python -m pip install "sclazy[anndata,fast]"
```

### Option 2: Clone and install locally (recommended for reproducing benchmarks)

```bash
git clone https://github.com/E1-Exploer/Fast-algorithms.git
cd Fast-algorithms

# Install with AnnData, Numba, and benchmark/plotting dependencies
python -m pip install -e ".[anndata,fast,dev]"
```

Verify your installation in 3 seconds:

```bash
python -m pytest tests/ -v
```

---

## Supported Algorithms (3 Shared-Intermediate Families)

| Family | Shared Intermediate | Algorithms |
|---|---|---|
| **A. Gene Moments** | Per-gene means, sample variances, lazy z-scaled matrix | `AddModuleScore`, `GSVA z-score`, `GSVA PLAGE`, `VAM` (complete Gamma-calibrated) |
| **B. Expression Rankings** | Single stable sort with exact per-method tie conventions | `AUCell`, `GSVA ssGSEA`, `singscore`, `VIPER/aREA`, `JASMINE` ($O(1)$ zero-shift) |
| **C. Cell Graph & GRN** | `SharedCellGraph` ($W$, degrees, $S_0, S_1, S_2$) & `pcnet`/CP tensor | `VISION Geary's C`, `Hotspot`, `Moran's I`, `scTenifoldNet`, `scTenifoldKnk`, `cisTarget` |

---

## Quick Start & Best Practices

```python
import scanpy as sc
import sclazy

# 1. Load any AnnData object (log-normalized nonnegative expression)
adata = sc.datasets.pbmc3k_processed()
gene_sets = [adata.var_names[:30].tolist(), adata.var_names[30:70].tolist()]

# 2. Bind a lazy shared-intermediate Session
sess = sclazy.Session(adata)

# 3. Family A: compute moments once, release standardized matrix immediately after PLAGE
fam_a = sess.run_moment_family(gene_sets)

# 4. Family B: blocked streaming across AUCell + ssGSEA + JASMINE (fast AND low peak RAM)
fam_b = sess.run_rank_family(gene_sets, seed=21, sample_chunk=256)

# 5. Family C: attach a KNN graph once for VISION, Hotspot, and Moran's I
# sess.set_graph(indices=knn_idx, distances=knn_dists)
# vis = sess.vision_consistency(fam_a["gsva_zscore"])
# hs  = sess.hotspot()
# mi  = sess.morans_i()

print(sess.stats)  # Transparent compute & reuse counters
```

> **Caching vs. Streaming Tip**:
> - Use interactive methods (`sess.aucell()`, `sess.ssgsea()`, `sess.jasmine()`) when exploring smaller matrices (< 5,000 cells) across repeated interactive queries.
> - Use **`sess.run_rank_family()`** and **`sess.run_moment_family()`** on larger datasets ($\ge 5,000$ cells) to avoid keeping full rank or standardized matrices resident in RAM (cutting peak memory by up to **94.3%**).

---

## Reproducing Benchmarks & Manuscript Figures

All benchmarks use 100% public single-cell datasets (`10x Genomics pbmc3k` and `paul15`), automatically downloaded via `scanpy.datasets`:

```bash
# 1. Core benchmarks (official R + naive-py + Scanpy + 1k-20k streaming + scTenifold)
python benchmarks/reproduce_full.py

# 2. Extended benchmarks (paul15 second dataset, 10-500 gene sets, 1-8 threads, downstream ARI/Jaccard)
python benchmarks/reproduce_extended.py

# 3. Regenerate all publication figures (PNG + PDF)
python manuscript/figures_v2/make_v2_figures.py
python manuscript/figures_v2/make_figS1.py

# 4. Rebuild submission-ready Word document
python manuscript/submission/build_docx.py
```

---

## Repository Structure

```text
Fast-algorithms/
├── pyproject.toml                  # Unified pip-installable sclazy v1.0 package
├── LICENSE                         # MIT License
├── CITATION.cff                    # Machine-readable citation metadata
├── src/sclazy/                     # Unified Session, JASMINE, SharedCellGraph, full VAM
├── tests/                          # Exact-equivalence & Session unit tests
├── benchmarks/                     # One-command public benchmark scripts & JSON results
├── manuscript/
│   ├── sclazy_software_manuscript.md
│   ├── figures_v2/                 # Main & supplementary figures (PNG + PDF)
│   ├── data/                       # Cross-machine & scTenifold reference workbooks
│   └── submission/                 # Submission-ready .docx & Cover Letter
└── *-Fast/ & CellWorkflow/         # Underlying exact-equivalent kernel packages
```

---

## Citation

If you use `scLazy` in your research, please cite this software and the corresponding upstream method papers (Seurat, GSVA, AUCell, singscore, VAM, VIPER, JASMINE, VISION, Hotspot, scTenifoldNet/Knk, cisTarget):

```bibtex
@software{zeng2026sclazy,
  author       = {Zeng, Yuen and Liu, Ruiyan and Xie, Hongjie and Feng, Zhangchi and Luo, Yangyifei and Hou, Yongli and Chen, Lihua},
  title        = {{scLazy}: an exact-equivalent Python package for accelerating and sharing intermediate computations across single-cell scoring, graph, and network analyses},
  year         = {2026},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.24834628},
  url          = {https://doi.org/10.5281/zenodo.24834628}
}
```

Plain-text citation:

> Zeng Y, Liu R, Xie H, Feng Z, Luo Y, Hou Y, Chen L. scLazy: an exact-equivalent Python package for accelerating and sharing intermediate computations across single-cell scoring, graph, and network analyses (v1.0.0). Zenodo, 2026. https://doi.org/10.5281/zenodo.24834628 (PyPI: `pip install sclazy`; GitHub: https://github.com/E1-Exploer/Fast-algorithms).

You can also use GitHub's **"Cite this repository"** button powered by [CITATION.cff](CITATION.cff).
