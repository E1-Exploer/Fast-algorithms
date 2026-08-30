# NicheNet-Fast

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

[nichenetr](https://github.com/saeyslab/nichenetr) 配体活性与批量个性化 PageRank 的精确等价 CPU/GPU 加速。

## 加速方法与效果

### 方法

| 原路径 | 本仓库 |
|---|---|
| 逐配体 ROCR + trapz + cor.test + wilcoxGST | 列批量 Wilcoxon AUROC、Pearson GEMM、梯形 AUPR |
| 单细胞逐细胞重复 | **一次**稳定排序复用 ranks 与 ROCR tie endpoints |
| PPR | 批量幂迭代（CPU/GPU） |

### 效果

| 任务 | 原 / v1 | Fast | 加速 |
|---|---:|---:|---:|
| 配体活性 1226×200 vs nichenetr | 89.8 s | CPU 5.04 s / GPU 2.84 s | **18× / 32×** |
| 单细胞 4000×200×200 CPU v1→v2 | 14.87 s | 2.68 s | **5.55×** |
| PPR 15k×400 seeds | — | GPU 0.075 s | vs CPU 约 **48×** |

基因集 vs nichenetr：AUROC/AUPR/Pearson `<2×10⁻¹⁵`。ties AUPR `<2.8×10⁻¹⁷`。

## 与原方法的差异

| 项目 | 原 nichenetr | 本仓库 |
|---|---|---|
| 配体活性估计量 | AUROC / AUPR / Pearson | **相同**（默认精确 tie-collapse） |
| `single=FALSE` 多配体随机森林 | 有 | **未实现**，请用 nichenetr |
| iRegulon 等其它输出列 | 有 | 只保留常用活性列 |
| API | R nichenetr | R 包 `nichenetfast` + Python 后端 |
| `aupr_ties=FALSE` | — | **显式近似**：稳定破并列而非 ROCR collapse；GPU 可更快 |
| 单细胞 AUPR（旧 0.1） | — | 0.2.0 起默认精确；旧近似仅显式关闭 ties |
| PPR | igraph prpack 等 | 批量幂迭代；相对误差约 `2×10⁻¹¹` 量级（已测） |

---

## Install

需要 R ≥ 4.0、reticulate，以及 Python ≥ 3.10（numpy、scipy；GPU 可选 torch）。

**Windows**：把 `python.exe` 放进 `PATH`，或设置 `NICHENETFAST_PYTHON` / `RETICULATE_PYTHON` 为完整路径（避免 Windows Store 占位 `python.exe`）。

```r
devtools::install_local(".")
# 或：devtools::install_github("E1-Exploer/NicheNet-Fast")
```

Python 依赖：`inst/python/requirements.txt`（`pip install numpy scipy`，可选 `torch`）。

```r
library(nichenetfast)
ligand_activities <- predict_ligand_activities(..., backend = "auto")
```

Cite Browaeys et al., Nat Methods (2020). 细节见 `OPTIMIZATION_REPORT.md`。
