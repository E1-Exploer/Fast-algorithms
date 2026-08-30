# CSOmap-Fast

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

[CSOmapR](https://github.com/lijxug/CSOmapR) 精确 3D t-SNE / 亲和核的等价加速。R 包名仍为 **`CSOmapR`**。

## 加速方法与效果

### 方法

- 对称 `df=1` 核：无序对只算一次，一块 N×N 缓冲（相对三块缓冲降内存）
- OpenMP 精确 t-SNE；可选 CUDA FP64（`-fmad=false`，无 fast-math）
- **1.4.0**：双流式 **fused** pair kernel，取消 N×N scratch；与 buffered 路径逐位相同

### 效果

| 后端 | 8k / 50 iter | 8k / 800 iter | vs 原单线程 |
|---|---:|---:|---:|
| 原 CSOmapR 1 线程 | 147.8 s | ~39 min | 1× |
| Fast CPU 16 线程 | 4.05 s | 59 s | ~**36×** |
| Fast GPU | 0.94 s | 14.3 s | ~**157×**（50 iter） |

v1→v2（6k×50）：**1.40×**；峰值 RSS **-42.9%**；scratch **-95.5%**。buffered↔fused 误差 **0**。

## 与原方法的差异

| 项目 | 原 CSOmapR | 本仓库 |
|---|---|---|
| 亲和 / 精确 t-SNE / 显著性定义 | Ren et al. | **相同估计量** |
| 包名 | `CSOmapR` | 仍为 `CSOmapR`（实现替换/加速） |
| 并行 | 基本单线程热点 | OpenMP；可选 CUDA |
| 核缓冲 | 多块 N×N | 对称一块 + fused 无 scratch |
| 稠密 affinity | 需要 | **仍需要**；不是稀疏近似 CSOmap |
| 超大规模（~10⁵ 细胞） | 内存墙 | **同样**装不下完整 N×N（非算力问题） |
| GPU vs CPU 坐标 | — | 同 seed 下 Procrustes SSR ~1e-4 量级（已报告）；非逐比特 |
| 平台 | — | CPU+OpenMP：Linux / macOS / Windows（Windows 需 [Rtools](https://cran.r-project.org/bin/windows/Rtools/)）；可选 CUDA 主要在 Linux `Makevars` 自动探测 |

---

## Install

需要 R ≥ 4.0、Rcpp、RcppEigen，以及 C++ 工具链（Linux: g++；macOS: Xcode CLT；Windows: Rtools）。

```r
# 在本目录，或把路径换成本文件夹
devtools::install_local(".")
# 或：devtools::install_github("E1-Exploer/CSOmap-Fast")
```

默认便携构建是 **CPU + OpenMP**（Windows 使用 `src/Makevars.win`）。可选 CUDA FP64 在 Linux 上由 `src/Makevars` 探测 `nvcc`；Windows 默认不链 CUDA。环境变量：`CSOMAP_DISABLE_CUDA=1` 可强制 CPU。

```r
library(CSOmapR)
coords_res <- runExactTSNE_R(X = affinityMat, no_dims = 3, max_iter = 800,
                             rand_seed = 0, backend = "auto")
```

另：`CSOMAP_FUSED_KERNEL=1`（默认）。

Cite Ren et al., Cell Research (2020). 细节见 `OPTIMIZATION_REPORT.md`。
