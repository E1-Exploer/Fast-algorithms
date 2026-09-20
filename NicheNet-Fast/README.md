# NicheNet-Fast

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

[nichenetr](https://github.com/saeyslab/nichenetr) 配体活性与批量个性化 PageRank 的精确等价 CPU/GPU 加速。

## 加速方法与效果

### 方法

| 原路径 | 本仓库 |
|---|---|
| 逐配体 ROCR + trapz + cor.test + wilcoxGST | 列批量 Wilcoxon AUROC、Pearson GEMM、梯形 AUPR |
| 宽配体矩阵串行 rank / AUPR | **`os.cpu_count()` 配体分块**（0.2.1；从不写死 8 核） |
| 单细胞逐细胞重复 | **一次**稳定排序复用 ranks 与 ROCR tie endpoints |
| PPR | 批量幂迭代（CPU/GPU） |

### 效果

| 任务 | 原 / 对照 | Fast | 加速 |
|---|---:|---:|---:|
| 配体活性 v2 切片 1226×200×8000 vs frozen 0.2.0 | 1.713 s | CPU 0.622 s | **2.76×** |
| 配体活性同一切片 vs nichenetr 2.2.1.1 | 70.978 s | CPU 0.622 s | **114×** |
| 配体活性 1226×200 vs nichenetr（历史 0.2.0） | 89.8 s | CPU 5.04 s / GPU 2.84 s | **18× / 32×** |
| 单细胞 4000×200×200 CPU v1→v2 | 14.87 s | 2.68 s | **5.55×** |
| 单细胞 4000×200×200 CPU 0.2.0→0.2.1 | 3.175 s | 2.879 s | **1.10×** |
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

```r
devtools::install_github("E1-Exploer/NicheNet-Fast")  # 或本地路径
```

```r
library(nichenetfast)
ligand_activities <- predict_ligand_activities(..., backend = "auto")
```

Cite Browaeys et al., Nat Methods (2020). 细节见 `OPTIMIZATION_REPORT.md`。
