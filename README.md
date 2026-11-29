# scLazy

**An exact-equivalent, pure-CPU Python package for accelerating and sharing intermediate computations across single-cell scoring, graph autocorrelation, and gene regulatory network analyses.**

`scLazy` eliminates redundant preparation and unread intermediate array materialization across 13 established single-cell algorithms while keeping every published statistical estimator mathematically unchanged (maximum absolute error $0$ to $1.53 \times 10^{-13}$; downstream clustering ARI $= 1.0000$).

---

## Key Features

- **Unified `AnnData` `Session` interface**: Lazily computes and shares compatible intermediates across three method families while preserving each method's exact tie-breaking, control-sampling, and normalization conventions.
- **Blocked streaming (`Session.run_rank_family`)**: Combines intermediate reuse with cell-blocked streaming to achieve **2.57×** cross-method speed-up and **94.3% peak memory reduction** (`1,068 MiB → 61 MiB` at 20,000 cells).
- **Pure CPU & cross-platform**: Runs with `NumPy` and `SciPy` (optional `Numba`), verified across 14 Windows, macOS (`arm64`/`x86_64`), and Linux hardware configurations.
- **100% public, one-command reproducible benchmarks**: All figures and tables in the manuscript are reproduced from public `10x Genomics pbmc3k` and `paul15` datasets.

---

## Supported Algorithms (3 Shared-Intermediate Families)

| Family | Shared Intermediate | Algorithms |
|---|---|---|
| **A. Gene Moments** | Per-gene means, sample variances, lazy z-scaled matrix | `AddModuleScore`, `GSVA z-score`, `GSVA PLAGE`, `VAM` (complete Gamma-calibrated) |
| **B. Expression Rankings** | Single stable sort with exact per-method tie conventions | `AUCell`, `GSVA ssGSEA`, `singscore`, `VIPER/aREA`, `JASMINE` ($O(1)$ zero-shift) |
| **C. Cell Graph & GRN** | `SharedCellGraph` ($W$, degrees, $S_0, S_1, S_2$) & `pcnet`/CP tensor | `VISION Geary's C`, `Hotspot`, `Moran's I`, `scTenifoldNet`, `scTenifoldKnk`, `cisTarget` |

---

## Installation

```bash
git clone https://github.com/E1-Exploer/Fast-algorithms.git
cd Fast-algorithms
pip install -e ".[anndata,fast]"
```

Requirements: Python $\ge 3.10$, `numpy >= 1.23`, `scipy >= 1.10`. Optional: `anndata`, `numba`, `scanpy`, `pytest`.

---

## Quick Start

```python
import scanpy as sc
import sclazy

# Load any AnnData object (log-normalized expression)
adata = sc.datasets.pbmc3k_processed()
gene_sets = [adata.var_names[:30].tolist(), adata.var_names[30:70].tolist()]

# Create a lazy shared-intermediate session
sess = sclazy.Session(adata)

# Family A: gene moments computed once and shared across all 4 methods
fam_a = sess.run_moment_family(gene_sets)

# Family B: blocked streaming across AUCell + ssGSEA + JASMINE (fast + low RAM)
fam_b = sess.run_rank_family(gene_sets, seed=21, sample_chunk=256)

# Family C: attach a KNN graph once for VISION, Hotspot, and Moran's I
# sess.set_graph(indices=knn_idx, distances=knn_dists)
# vis = sess.vision_consistency(fam_a["gsva_zscore"])
# hs  = sess.hotspot()
# mi  = sess.morans_i()

print(sess.stats)  # Transparent reuse counters
```

---

## Reproducing Tests, Benchmarks, and Manuscript Figures

```bash
# 1. Exact-equivalence unit tests
pytest tests/ -v

# 2. Core public benchmarks (official R + naive-py + Scanpy + 1k-20k streaming + scTenifold)
python benchmarks/reproduce_full.py

# 3. Extended public benchmarks (paul15, 10-500 gene sets, 1-8 threads, downstream ARI/Jaccard)
python benchmarks/reproduce_extended.py

# 4. Regenerate all publication figures (PNG + PDF)
python manuscript/figures_v2/make_v2_figures.py
python manuscript/figures_v2/make_figS1.py
```

---

## Repository Structure

```text
Fast-algorithms/
├── pyproject.toml                  # Unified pip-installable sclazy v1.0 package
├── LICENSE                         # MIT License
├── src/sclazy/                     # Unified Session, JASMINE, SharedCellGraph, full VAM
├── tests/                          # Exact-equivalence & Session unit tests
├── benchmarks/                     # One-command public benchmark scripts & JSON results
├── manuscript/
│   ├── sclazy_software_manuscript.md
│   ├── figures_v2/                 # Main & supplementary figures (PNG + PDF)
│   ├── data/                       # Cross-machine & scTenifold reference workbooks
│   └── submission/                 # Submission-ready .docx & Cover Letter
├── *-Fast/ & CellWorkflow/         # Underlying standalone exact-equivalent kernel packages
└── docs/archive/                   # Historical development & optimization logs
```

---

## License

Released under the [MIT License](LICENSE).
