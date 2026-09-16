# NicheNet-Fast

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

Exact-equivalent CPU/GPU speedups for [nichenetr](https://github.com/saeyslab/nichenetr) ligand activity and batched personalized PageRank. Same biology scores — fewer sorting marathons.

## How we go faster

### Trick

| Upstream path | Here |
|---|---|
| Per-ligand ROCR + trapz + cor.test + wilcoxGST | Column-batched Wilcoxon AUROC, Pearson GEMM, trapezoidal AUPR |
| Single-cell: re-sort every cell | **One** stable sort → reuse ranks + ROCR tie endpoints |
| PPR | Batched power iteration (CPU/GPU) |

**0.2.1**: Wilcoxon / AUPR ligand chunks on `os.cpu_count()` workers; single-cell gather scales with host cores.

### Numbers

| Job | Original / v1 | Fast | Speedup |
|---|---:|---:|---:|
| Ligand activity 1226×200 vs nichenetr | 89.8 s | CPU 5.04 s / GPU 2.84 s | **18× / 32×** |
| Single-cell 4000×200×200 CPU v1→v2 | 14.87 s | 2.68 s | **5.55×** |
| PPR 15k×400 seeds | — | GPU 0.075 s | ~**48×** vs CPU |

Geneset vs nichenetr: AUROC/AUPR/Pearson `<2×10⁻¹⁵`. Tied AUPR `<2.8×10⁻¹⁷`.

## Vs the original

| | Original nichenetr | This repo |
|---|---|---|
| Ligand-activity estimators | AUROC / AUPR / Pearson | **Same** (exact tie-collapse by default) |
| `single=FALSE` multi-ligand RF | Yes | **Not implemented** — use nichenetr |
| Extra iRegulon-style columns | Yes | Common activity columns only |
| API | R nichenetr | R package `nichenetfast` + Python backend |
| `aupr_ties=FALSE` | — | **Explicit approx**: stable tie-break instead of ROCR collapse; can be faster on GPU |
| Single-cell AUPR (old 0.1) | — | Exact by default since 0.2.0; old approx only if you turn ties off |
| PPR | igraph prpack etc. | Batched power iteration; relative error ~`2×10⁻¹¹` (measured) |

---

## Install

R ≥ 4.0, reticulate, and Python ≥ 3.10 (numpy, scipy; optional torch for GPU).

**Windows tip:** put a real `python.exe` on `PATH`, or set `NICHENETFAST_PYTHON` / `RETICULATE_PYTHON` to a full path (avoid the Windows Store stub).

```r
devtools::install_local(".")
# or: devtools::install_github("E1-Exploer/NicheNet-Fast")
```

Python deps: `inst/python/requirements.txt` (`pip install numpy scipy`, optional `torch`).

```r
library(nichenetfast)
ligand_activities <- predict_ligand_activities(..., backend = "auto")
```

Cite Browaeys et al., Nat Methods (2020). Deep dive: `OPTIMIZATION_REPORT.md`.
