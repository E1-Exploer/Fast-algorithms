# Arboreto-Fast

**Shared-plan depth-1 ExtraTrees 风格树桩**重要性的批量估计器（探索性 GRN 排序）。

## 加速方法与效果

### 方法

对固定的 `StumpPlan`（共享根候选列与阈值），一次扫 `X` 对全部靶计算 MSE 下降并累加重要性；禁止自 TF 输出。

### 效果（`pytest` 8 passed）

| 对比 | 结果 |
|---|---|
| 默认输出 vs 0.1.0 | **逐位相同** |
| 固定 plan 批量 vs 同 plan 标量循环 | 误差 `3.7×10⁻¹⁵`，**99.1×**（200×25×60×80） |
| 历史 ~280× | **仅**相对「不同 RNG」的 sklearn 逐靶 `max_depth=1` 循环的**性能**比较，**不是等价声明** |

## 与原方法的差异

| 项目 | arboreto / GENIE3 / GRNBoost2 / sklearn ET | 本仓库 |
|---|---|---|
| 模型 | 每靶完整森林 / GBM | **仅 depth-1、共享候选 plan 的树桩** |
| 是否精确加速原算法 | — | **否**；不得引用为 GENIE3/GRNBoost2/完整 ET 的精确加速 |
| RNG | 每靶独立流 | **共享** plan；与 sklearn 默认**不同** |
| 自环 | arboreto `clean()` 拟合前删自预测 | 在共享 plan 内抑制自候选/输出 |
| Dask / CLI | arboreto 有 | **无** |
| API 请求 `genie3`/`grnboost2` | — | **显式 `NotImplementedError`**，避免静默改语义 |
| 唯一合法后端名 | — | `backend="stumps"` |

---

## Installation

Python ≥ 3.10. From this folder (PowerShell on Windows, bash on Linux/macOS):

```bash
python -m pip install -e ".[test]"
python -m pytest
```

`pip install .` also works. Optional comparison extras: `scikit-learn`.

## Usage

```python
from arboretofast import infer_grn, make_stump_plan, batched_stump_importance
links = infer_grn(expression, gene_names, tf_names, backend="stumps", n_estimators=100, seed=666)
```

Cite Huynh-Thu (GENIE3) / Moerman (arboreto) 作科学背景，并写明本实现是 shared-plan depth-1 stumps。  
细节见 `OPTIMIZATION_REPORT.md`。
