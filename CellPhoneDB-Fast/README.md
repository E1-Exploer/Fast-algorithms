# CellPhoneDB-Fast

Official CellPhoneDB statistical communication scores
([Efremova et al. 2020](https://doi.org/10.1038/s41596-020-0292-x);
[Vento-Tormo et al. 2018](https://doi.org/10.1038/s41586-018-0698-6)).
Kernel only: not the database, CLI, or microenvironments.

## Runtime

Paper-scale ladder, same cells×genes as scTenifoldKnk-Fast through **7500×7500**. Not a ceiling / 16G cgroup / host 1.3× walk. Seed 21, synthetic, 10 clusters, ≤100 LR, 100 permutations, threshold 0.1. One discarded 300×1000 Fast warmup, then one timed process per rung. Linux, `OPENBLAS/OMP/MKL_NUM_THREADS=8`. Contrasts are nested cluster-mean + pair loops of the same Φ (CellphoneDB PyPI was not installed). JSON: `benchmarks/paper_scale_ladder.json`. Steps: `实验计划.md`.

| Cells | Genes | Nested official algebra | Local Fast |
|------:|------:|------------------------:|-----------:|
| 300 | 1000 | 0.502 s | 0.036 s |
| 1000 | 1000 | 0.603 s | 0.095 s |
| 1000 | 5000 | 2.473 s | 0.223 s |
| 2500 | 5000 | 8.182 s | 0.360 s |
| 5000 | 5000 | 16.68 s | 1.111 s |
| 5000 | 7500 | 18.79 s | 1.260 s |
| 7500 | 5000 | 25.30 s | 1.342 s |
| 7500 | 7500 | 34.38 s | 2.275 s |

The table above is **synthetic**. The GSE131907 task on another machine must
use that host’s RDS / seed-21 slices (800 cells, nested 2000 and 10000 genes),
CellChatDB LR pairs stored in the slice JSON, Louvain labels from the 2000-gene
partition, `n_perms=100`, `threshold=0.1`, permutation seed 1, BLAS threads 1.
Config and commands: [`实验计划.md`](实验计划.md) and
[`../benchmarks/gse131907/five_kernels/`](../benchmarks/gse131907/five_kernels/).

## 加速方法与效果

### 方法

```text
score = (x>0)(y>0)(x+y)/2     # x,y = cluster means (complex = min)
p     = #{perm score > real} / n_perms     # strict >
p     = 1 if real==0 or percent mask==0
```

| 算子 | 用法 |
|---|---|
| A | 簇均值一次 `X @ onehot`；配体–受体对外积 |
| B | 只累加整数 `perm > real`，不存置换立方 |
| C | 置换循环内覆盖均值缓冲 |
| D | 一次标签置换供全部 LR 对共用 |

### 效果

见 `tests/test_statistical.py`：对 naive 三重循环，均值 / 百分率 / p 值误差为 0。

本机（seed 21）：800 细胞 × 10 簇 × 30 LR × 80 次置换，Fast **0.0095 s**，naive 置换循环 **0.083 s**（**8.7×**），p 值最大绝对误差 **0**。

## 与原方法的差异

| 项目 | 官方 CellPhoneDB | 本仓库 |
|---|---|---|
| 均值 / 复合物 min / 严格 `>` p 值 | `mean_analysis` + `shuffled_greater_than_real` | **相同代数** |
| 数据库 / 复合物表 / CLI | 完整包 | **无**；调用方传入基因行号 |
| 线程 | `multiprocessing.Pool` | 单进程；均值走 BLAS |
| RNG | `np.random.seed` + `shuffle` | `RandomState(seed)` 同等模型 |

## Installation

```bash
pip install /path/to/CellPhoneDB-Fast
```

## Usage

```python
from cellphonedbfast import statistical_analysis

# expression: genes × cells
out = statistical_analysis(
    expression, labels,
    ligand_members=[[0], [1, 2]],   # 1,2 = complex subunits
    receptor_members=[[3], [4]],
    n_perms=1000, threshold=0.1, seed=21,
)
out.means.shape    # (n_lr, n_clusters, n_clusters)
out.pvalues
out.percents
```
