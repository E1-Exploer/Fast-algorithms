# AUCell-Fast

`AUCellPlan(gene_indices, n_genes, weights=None, ...)` prepares actual-length
members, weights and overlap denominators once; `plan.score(ranks, ...)` can
then consume successive cell blocks. Duplicate members remain repeated
contributions. Both NumPy and optional Numba avoid longest-signature padding.
`aucell` and `aucell_from_ranks` retain their existing arguments and defaults.

AUCell / ctxcore 回收 AUC 的精确等价加速（[pySCENIC](https://github.com/aertslab/pySCENIC)）。

## 加速方法与效果

### 方法

```text
AUC = Σ_g w_g · max(cutoff − rank, 0) / ((cutoff+1) · Σ w)
```

| 版本 | 改法 |
|---|---|
| 0.1.0 | 闭式公式 + padded gather，去掉细胞循环 |
| 0.2.0 | Numba 融合核，**不物化** `(C×R×K)` gather；NumPy 分块回退 |
| 0.2.1 | `os.cpu_count()` Numba 线程 + NumPy 细胞分块线程池（不写死 8 核） |

### 效果（`pytest` 10 passed）

单位权 vs 0.2.0：**误差 0**。核 800×1000×150×25 与 0.2.0 同量级（2–4 ms）。

| 规模 | v1 核 | v2 核 | ctxcore | v1→v2 | ctx→v2 |
|---|---:|---:|---:|---:|---:|
| 800×1000×150×25 | 0.0246 s | 0.00232 s | 0.175 s | **10.6×** | **75×** |
| 2000×2000×300×40 | 0.192 s | 0.0119 s | 2.11 s | **16.2×** | **178×** |

峰值 RSS：702→229 MB。端到端（含排名）约 **1.36–1.58×**。单位权 vs ctxcore：**误差 0**。

## 与原方法的差异

| 项目 | 原 AUCell / ctxcore / pySCENIC | 本仓库 |
|---|---|---|
| 估计量（回收 AUC） | `weighted_auc1d` | **相同代数** |
| CLI / loom | pySCENIC `aucell` CLI | **无**；仅库函数 |
| 排名 | pandas `sample` 列洗牌 + 排序 | 内置 `rank_expression` RNG **可不一致**；对齐请传入同一 rank 矩阵 |
| Regulon 过滤 | `<80%` 基因缺失则警告并置零 | **相同规则** |
| 依赖 | ctxcore / numba 可选 | 默认推荐 Numba；无 Numba 时 NumPy 回退 |
| 加权浮点 | C/Numba 累加顺序 | 可能 ≤1 ulp；单位权路径与 ctxcore 金标为 0 |

---


## 本机 paper-benchmark 实测

**机器：** `AMD EPYC 7543 32-Core Processor`，16 个逻辑 CPU，`MemTotal` 96806260 kB（读自 `/proc/cpuinfo` 与 `/proc/meminfo`）。

**协议：** 三个新进程；每个重复内先 Fast 再官方；`OPENBLAS` / `OMP` / `MKL` / 算法线程 = 1；核时间在 import 完成、数据已在内存之后、写盘之前。报告中位数与三次取值；有记录时给出进程峰值 RSS（`/usr/bin/time -v`，含解释器）。

**参数：** 冻结子集；Hallmark 7.5；AUC 在**共享**的 R `AUCell_buildRankings`（seed 21）排名矩阵上计时；对比 `AUCell_calcAUC`。排名并列策略在作者侧，不计入本核。

| 子集 | Fast 三次核时间（s） | Fast 中位 | 官方三次（s） | 官方中位 | Fast 峰值 RSS 中位 | max abs | 结果 |
|---|---|---:|---|---:|---:|---:|---|
| pbmc3k `c800_g2000` | 0.014122, 0.013652, 0.014266 | 0.014122 | 2.730, 3.196, 3.504 | 3.196 | 130.0 MB | 0.0 | pass |
| luad `c800_g2000` | 0.017029, 0.017209, 0.016658 | 0.017029 | 3.240, 2.750, 2.861 | 2.861 | 129.6 MB | 0.0 | pass |

来源：`benchmarks/paper_benchmark/RESULTS.md` 与 `/root/data/outputs/paper-benchmark/runs/`。

## Installation

```bash
pip install /path/to/aucellfast
pip install numba
```

## Usage

```python
from aucellfast import aucell, aucell_from_ranks
ranks, auc = aucell(expression, gene_index_lists, auc_threshold=0.05, seed=1)
```

Cite Aibar et al. (SCENIC). 细节见 `OPTIMIZATION_REPORT.md`。
