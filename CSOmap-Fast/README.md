# CSOmap-Fast

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

Exact-equivalent speedups for [CSOmapR](https://github.com/lijxug/CSOmapR) 3D t-SNE / affinity kernels. The R package name is still **`CSOmapR`** — we just made the hot path less sleepy.

## How we go faster

### Trick

- Symmetric `df=1` kernel: each unordered pair once, one N×N buffer (down from three)
- Exact OpenMP t-SNE; optional CUDA FP64 (`-fmad=false`, no fast-math)
- **1.4.0**: dual-stream **fused** pair kernel — no N×N scratch; bit-identical to the buffered path

### Numbers

| Backend | 8k / 50 iter | 8k / 800 iter | vs original 1-thread |
|---|---:|---:|---:|
| Original CSOmapR 1 thread | 147.8 s | ~39 min | 1× |
| Fast CPU 16 threads | 4.05 s | 59 s | ~**36×** |
| Fast GPU | 0.94 s | 14.3 s | ~**157×** (50 iter) |

v1→v2 (6k×50): **1.40×**; peak RSS **-42.9%**; scratch **-95.5%**. buffered↔fused error **0**.

## Vs the original

| | Original CSOmapR | This repo |
|---|---|---|
| Affinity / exact t-SNE / significance | Ren et al. | **Same estimator** |
| Package name | `CSOmapR` | Still `CSOmapR` (swap the implementation) |
| Parallelism | Mostly single-thread hotspots | OpenMP; optional CUDA |
| Kernel buffers | Multiple N×N blocks | One symmetric + fused (no scratch) |
| Dense affinity | Required | **Still required** — not a sparse CSOmap approx |
| Huge cohorts (~10⁵ cells) | Memory wall | **Same wall** — N×N won't fit (not a FLOPS issue) |
| GPU vs CPU coords | — | Same seed → Procrustes SSR ~1e-4 (reported); not bit-identical |
| Platforms | — | CPU+OpenMP on Linux / macOS / Windows ([Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows); optional CUDA auto-detected mainly on Linux `Makevars` |

---

## Install

R ≥ 4.0, Rcpp, RcppEigen, plus a C++ toolchain (Linux: g++; macOS: Xcode CLT; Windows: Rtools).

```r
devtools::install_local(".")
# or: devtools::install_github("E1-Exploer/CSOmap-Fast")
```

Default portable build is **CPU + OpenMP** (`src/Makevars.win` on Windows). Optional CUDA FP64: Linux `src/Makevars` probes `nvcc`; Windows does not link CUDA by default. Force CPU with `CSOMAP_DISABLE_CUDA=1`.

```r
library(CSOmapR)
coords_res <- runExactTSNE_R(X = affinityMat, no_dims = 3, max_iter = 800,
                             rand_seed = 0, backend = "auto")
```

Also: `CSOMAP_FUSED_KERNEL=1` (default).

Cite Ren et al., Cell Research (2020). Deep dive: `OPTIMIZATION_REPORT.md`.

## Affinity memory reuse on the fixed 800-cell slice

`getAffinityMat` now finishes its freshly created product in place: row
denoising, pairwise symmetrization, the epsilon floor and normalization share
one owned matrix. The caller's expression and LR table are not modified.
The public `denoise_affinity_rows` still returns a separate matrix. The new
owned helper is internal and must not be used on caller-owned arrays.

This avoids several temporary cells × cells R arrays while retaining the
dense output and the original row-threshold tie rule. It does not remove the
quadratic affinity storage requirement. R's own `sum` is retained so changing
the normalization accumulation does not introduce a new numerical difference.

See [the second-round validation](../第二轮优化验证.md) for the unchanged
800 cells, real LR pairs, allocation measurements and exact output comparison.
The input for this numerical comparison is CPM, since gene-length-adjusted
TPM and physical tissue coordinates are unavailable; this is not a validation
of spatial reconstruction or a claim of a faster converged embedding.
