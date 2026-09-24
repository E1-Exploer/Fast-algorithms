# CSOmap-Fast

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

Exact-equivalent speedups for [CSOmapR](https://github.com/lijxug/CSOmapR) 3D t-SNE / affinity kernels. The R package name is still **`CSOmapR`** — we just made the hot path less sleepy.

## How we go faster

### Trick

- Symmetric `df=1` kernel: each unordered pair once, one N×N buffer (down from three)
- Exact OpenMP t-SNE; optional CUDA FP64 (`-fmad=false`, no fast-math)
- **1.4.0**: dual-stream **fused** pair kernel — no N×N scratch; bit-identical to the buffered path

### Numbers (historical)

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


## This machine (paper-benchmark scale ladder)

**Machine:** `AMD EPYC 7543 32-Core Processor`, 16 logical CPUs, `MemTotal` 96806260 kB (from `/proc/cpuinfo` and `/proc/meminfo`).

**Protocol:** three fresh processes; Fast then official within each repeat; `OPENBLAS` / `OMP` / `MKL` / algorithm threads = 1; kernel time after import and after data are in memory, before writes. Report median and the three times; peak RSS when recorded (`/usr/bin/time -v`, includes the interpreter).

**Parameters:** CSOmapR.demo TPM+LR; tile cells with 1e-6 jitter when n>1000; `getAffinityMat(denoise=20)` + `runExactTSNE_R(max_iter=50, seed=0)`; Official = lijxug/CSOmapR 1.0; Fast = installed CSOmapR. Numeric = affinity max abs.

| Rung | Fast median (s) | Official median (s) | Fast three (s) | Official three (s) | Fast RSS (kB) | Official RSS (kB) | max abs |
|---|---:|---:|---|---|---|---|---:|
| c300_g1000 | 0.021 | 0.322 | 0.021, 0.021, 0.023 | 0.323, 0.320, 0.322 | 86484, 86368, 86272 | 87212, 87116, 87192 | 0.0 |
| c1000_g1000 | 0.238 | 1.887 | 0.229, 0.242, 0.238 | 1.893, 1.834, 1.887 | 139000, 138988, 139248 | 172456, 172420, 172476 | 0.0 |
| c1000_g5000 | 0.298 | 1.900 | 0.317, 0.298, 0.277 | 1.851, 1.939, 1.900 | 175912, 175736, 175740 | 187920, 188008, 188148 | 0.0 |
| c2500_g5000 | 2.143 | 12.856 | 2.190, 2.143, 2.035 | 15.863, 12.249, 12.856 | 390676, 390512, 390572 | 505456, 505596, 505468 | 0.0 |
| c5000_g5000 | 8.696 | 57.408 | 9.221, 8.687, 8.696 | 61.684, 57.344, 57.408 | 1093600, 1093748, 1093600 | 1890488, 1890660, 1890688 | 0.0 |
| c5000_g7500 | 9.055 | 51.505 | 9.421, 9.055, 8.810 | 46.306, 55.231, 51.505 | 1207552, 1207716, 1207532 | 1808932, 1808720, 1808928 | 0.0 |
| c7500_g5000 | 23.541 | 114.029 | 22.081, 23.541, 23.789 | 114.029, 113.512, 115.884 | 2625808, 2625800, 2626004 | 3318204, 3318396, 3318420 | 0.0 |
| c7500_g7500 | 23.848 | 120.247 | 22.222, 23.848, 24.244 | 120.247, 114.042, 128.327 | 2796448, 2796344, 2796560 | 3881068, 3880844, 3880948 | 0.0 |

Status: `done` (all 8 rungs). Source: `MISSING_RUNS.md` / `csomap_ladder_summary.json`.

The 8k-cell / multi-thread / GPU table under **Numbers (historical)** is a different experiment.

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
