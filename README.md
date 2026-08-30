# CellChat-Fast

CellChat 2.2 `computeCommunProb` 核心算术的精确等价加速。

## 加速方法与效果

### 方法

- 批量 Hill、复合物几何平均、辅因子、种群外积、`P.spatial`
- 精确 1-NN 区域距离（与 Annoy k=1 **估计量相同**，实现不同）
- **0.3.0**：bootstrap 分块整数计数，取消完整 4D 概率立方体

### 效果（`pytest` 11 passed）

| 指标 | 数字 |
|---|---|
| 80 LR expr+Hill vs CellChat R | **27×** |
| 100×500×20 热核 v0.2→0.3 | **1.82×** |
| 核 / 全管线峰值 RSS | **-85.7% / -85.0%** |
| Prob/Pval vs frozen 0.2.0 | 误差 **0** |

## 与原方法的差异

| 项目 | 原 CellChat | 本仓库 |
|---|---|---|
| 估计量 P1–P4 / Hill / p 值 | `computeCommunProb` | **相同**（已测金标） |
| 对象模型 | S4 CellChat 对象 + DB | **非** S4；函数式 API |
| 配体/受体数据库遍历 | 内置 | 调用方传入基因下标/名称列表 |
| Bootstrap RNG | `sample.int` | NumPy permutation；**非**逐比特；共享 boot 张量可对齐 p 值 |
| 空间 1-NN | Annoy（可近似） | **精确** pairwise min；大噪声点云上可与 Annoy **不同** |
| 接触依赖 L–R | 对象内改写 `P.spatial` | 调用方传入 `spatial * adj_contact` |
| 全流程（识别、可视化等） | 完整 | **仅**通信概率相关核 |

---

## Installation

Python ≥ 3.10. From this folder (PowerShell on Windows, bash on Linux/macOS):

```bash
python -m pip install -e ".[test]"
python -m pytest
```

Optional R golden tests: install R + CellChat, put `Rscript` on `PATH`, or set `RSCRIPT`.

## Usage

```python
from cellchatfast import commun_prob, commun_prob_simple, spatial_kernel
out = commun_prob_simple(expression, labels, ligand_genes, receptor_genes, gene_names, n_boot=100, seed=1)
```

Cite Jin / Liu / Yuan et al. (CellChat). 细节见 `OPTIMIZATION_REPORT.md`。
