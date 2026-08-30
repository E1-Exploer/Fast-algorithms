# AUCell-Fast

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

### 效果（`pytest` 9 passed）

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

## Installation

Python ≥ 3.10. From this folder (PowerShell on Windows, bash on Linux/macOS):

```bash
python -m pip install -e ".[test]"
python -m pip install numba
python -m pytest
```

Without Numba the NumPy fallback is used. `pip install .` also works.

## Usage

```python
from aucellfast import aucell, aucell_from_ranks
ranks, auc = aucell(expression, gene_index_lists, auc_threshold=0.05, seed=1)
```

Cite Aibar et al. (SCENIC). 细节见 `OPTIMIZATION_REPORT.md`。
