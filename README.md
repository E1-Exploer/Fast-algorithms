# CellOracle-Fast

CellOracle `bagging_ridge` 的精确等价 CPU/GPU 加速。

## 加速方法与效果

### 方法

1. 精确复现 sklearn bagging 抽样并缓存；
2. GPU 批量 Gram + Cholesky ridge；
3. v2：向量化均值 / 单样本 t 检验充分统计量（不改系数核）。

### 效果（16×1000×50×200；`pytest` 11 passed）

| 指标 | 数字 |
|---|---|
| 热 GPU+统计 v1→v2 | **12.5×**（0.447→0.0357 s） |
| 统计核单独 | **117×** |
| 冷首轮 | **1.70×** |
| 系数 vs sklearn | `2.83×10⁻⁷` |

## 与原方法的差异

| 项目 | 原 CellOracle | 本仓库 |
|---|---|---|
| 加速范围 | `get_bagging_ridge_coefs` 等 | **仅 bagging_ridge** |
| 贝叶斯 ridge | 有 | **未实现** |
| 下游模拟 / 扰动 | 有 | **未实现** |
| 抽样语义 | sklearn `BaggingRegressor(random_state=123)` | **相同索引生成器**（可测） |
| 统计量 | 逐列 `ttest_1samp` | **同一公式**的向量化实现 |
| 环境 | 常 pin 旧 NumPy/pandas/AnnData | Fast **不**覆盖这些 pin；需 CellOracle 可 import 的环境 |
| GPU α=0 | — | 奇异时走最小二乘，**不保证**与 sklearn 逐比特一致；默认 α=1 为验证 Cholesky 路径 |
| 对象 API | `Net` 方法 | `fit_genes_fast(net, …)` 适配器，突变同一属性供下游使用 |

---

## Installation

Python ≥ 3.10. From this folder (PowerShell on Windows, bash on Linux/macOS):

```bash
python -m pip install -e ".[test]"
python -m pytest
```

Optional GPU: install a CUDA-capable `torch` from the official PyTorch wheels (Windows and Linux). CPU path does not require CUDA.

## Usage

```python
from celloraclefast import fit_genes_fast
report = fit_genes_fast(net, bagging_number=200, alpha=1, backend="auto")
net.updateLinkList()
```

Cite Kamimoto et al., Nature (2023). 细节见 `OPTIMIZATION_REPORT.md`。
