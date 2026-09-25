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

### 效果（历史）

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
| `single=FALSE` 多配体随机森林 | 有 | **已实现**（numba 分类森林；LCG≠R RNG） |
| iRegulon 等其它输出列 | 有 | 只保留常用活性列 |
| API | R nichenetr | R 包 `nichenetfast` + Python 后端 |
| `aupr_ties=FALSE` | — | **显式近似**：稳定破并列而非 ROCR collapse；GPU 可更快 |
| 单细胞 AUPR（旧 0.1） | — | 0.2.0 起默认精确；旧近似仅显式关闭 ties |
| PPR | igraph prpack 等 | 批量幂迭代；相对误差约 `2×10⁻¹¹` 量级（已测） |

---


## 本机 paper-benchmark 实测

**机器：** `AMD EPYC 7543 32-Core Processor`，16 个逻辑 CPU，`MemTotal` 96806260 kB（读自 `/proc/cpuinfo` 与 `/proc/meminfo`）。

**协议：** 三个新进程；每个重复内先 Fast 再官方；`OPENBLAS` / `OMP` / `MKL` / 算法线程 = 1；核时间在 import 完成、数据已在内存之后、写盘之前。报告中位数与三次取值；有记录时给出进程峰值 RSS（`/usr/bin/time -v`，含解释器）。

### `single=TRUE`（Fast 已实现）

**参数：** 冻结 PBMC；公开配体–靶标矩阵；Hallmark ∩ 冻结基因；官方为 sourced `saeyslab/nichenetr` `predict_ligand_activities(single=TRUE)`（master），非已安装库包。

| 臂 | 三次核时间（s） | 中位（s） | 峰值 RSS |
|---|---|---:|---|
| Fast | 0.496529, 0.570193, 0.549666 | 0.549666 | 未写入该次 runs |
| 官方 | 47.862, 41.431, 45.584 | 45.584 | 未写入该次 runs |

**数值：** max abs `2.1094237467877974e-15`，**pass**。

### `single=FALSE`（多配体 RF）

**参数：** 公开配体–靶标矩阵；Hallmark ∩ 冻结 PBMC ∩ LTM（1868 基因，1225 配体）；`ntrees=1000`，`mtry` 指数 2，`known=FALSE`。Fast：`multi_ligand_importances`（算子 A 候选配体同节点、B 类别计数 Gini、C 节点下标区间、D 复用 bootstrap/OOB 缓冲；MDA 仅置换本树用到的配体）。树 RNG 为 LCG，非 R `randomForest`。

| 臂 | 三次核时间（s） | 中位（s） | 峰值 RSS（kB） |
|---|---|---:|---|
| Fast | 59.300, 56.808, 61.295 | **59.300** | 247092, 246852, 246676 |
| 官方 | 76.24, 75.619, 73.475 | **75.619** | 1657168, 1657076, 1657252 |

**加速：** **1.27×**（中位）。**数值：** Spearman(MeanDecreaseGini) `0.646`；top-20 重叠 16/20；顶配体 Gini 尺度 Fast/官方 `1.21×`。主加速统计量为 Gini；仍计算 MDA。不宣称 1e-6 / bit-identity。

上文「效果」表为**历史**数字，与本机 paper-benchmark 分开。

## Install

```r
devtools::install_github("E1-Exploer/NicheNet-Fast")  # 或本地路径
```

```r
library(nichenetfast)
ligand_activities <- predict_ligand_activities(..., backend = "auto")
```

Cite Browaeys et al., Nat Methods (2020). 细节见 `OPTIMIZATION_REPORT.md`。

## 固定先验的重复评分

CPU 的 `LigandActivityPlan` 可将同一基因背景、相同配体顺序的排序、并列阈值
和相关计算准备一次，用于多个响应集合或细胞批次：

```python
from nichenetfast import LigandActivityPlan

plan = LigandActivityPlan(ligand_target_matrix)  # genes × ligands
one_response = plan.score_genes(response)        # genes, bool / 0–1
cell_responses = plan.score_cells(responses)      # cells × genes, 0–1
```

原 `score_cells`、`score_ligand_matrix` CPU 入口也使用这个准备步骤。默认 AUPR
保留并列阈值和梯形积分；按配体及最多 64 个细胞处理，避免生成
cells × genes × ligands 临时数组。`cell_chunk` 可以进一步缩小细胞块。
数组预算只约束主要累计数组，相关计算和积分仍需要其他二维临时数组，
不是对整个进程内存的硬性上限。准备对象保存 O(genes × ligands) 的数据，
换背景或配体切片必须重新准备。

本轮只验证原有 seed-21 的 800 细胞和公开真实先验；测试方法与实测数字见
[第二轮验证](../第二轮优化验证.md)。历史大规模数字不属于本轮验证，
CPU 单线程的结果也不外推到 GPU 或多核。R 包原有入口会调用新 CPU 后端，
显式跨调用复用准备对象的示例目前为 Python API。
