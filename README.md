# scTenifoldNet-Fast

[scTenifoldNet](https://github.com/cailab-tamu/scTenifoldNet) 1.4 的精确等价加速：`pcNet`、`priorNetwork`、稀疏 CP-ALS、流形对齐、`dRegulation`。

## 加速方法与效果

### 方法

| 模块 | 原缺陷 | 改法 |
|---|---|---|
| pcNet | 每基因完整 economy SVD | 一次 Gram + **secular 秩一**更新 |
| CP-ALS | 稠密 g×g×n_net | CSR/CSC MTTKRP；只重建平均网络 |
| prior | — | 与 1.4 相同分位数后软恢复 |
| 流形 | 物化 2n×2n（因 +1 稠密化） | 结构化 matvec；**0.3.0** 缓存 degree，`auto` 在 n≥64 走 structured |

### 效果

| 场景 | 数字 |
|---|---|
| 400×200 secular vs 完整 SVD | **121×**（0.156 vs 18.94 s） |
| prior vs 1.4 | `6.4×10⁻¹³` |
| 非对称流形 n=400 vs 稠密 eig | **6.25×** |
| auto 流形 n=200 v1→v2 | **3.93×** |
| `pytest` | 14 passed |

## 与原方法的差异

| 项目 | 原 scTenifoldNet 1.4 | 本仓库 |
|---|---|---|
| PCR / prior / dRegulation 估计量 | Rcpp / RSpectra | **相同**（已报误差） |
| API | R 包 | Python；非完整 R 脚本封装 |
| 默认 pcNet 后端 | Rcpp 完整 SVD | **secular**（细胞≪基因时）；可选 direct/loo/gpu |
| 共享全局 PCA 跨基因 | — | **故意不做**（会改估计量） |
| CP 初值 | `set.seed(1); rnorm` | 独立 NumPy 初值 → **不同随机起点**；传入 R 因子可逐迭代对齐 |
| 非对称流形坐标 | `Re(eigs$vectors)`，相位依赖求解器 | 特征值对齐；坐标可能随相位变；**对称**网络符号对齐后 `<10⁻⁸` |
| Newton secular 二次尝试 | — | **已否决回退**；当前为稳定 Brent/向量化路径 |
| 全流程绘图等 | 有 | 核函数级交付 |

---

## Installation

Python ≥ 3.10. From this folder (PowerShell on Windows, bash on Linux/macOS):

```bash
python -m pip install -e ".[test]"
python -m pytest
```

Optional GPU: CUDA-capable `torch`. Optional R golden tests: `Rscript` on `PATH` or `RSCRIPT`, plus scTenifoldNet.

## Usage

```python
from sctenifoldfast import pcnet, tensor_decomposition_fast, manifold_alignment, d_regulation
network, backend = pcnet(X, n_comp=3, q=0.95, prior_network=edges, backend="auto")
```

Cite scTenifoldNet 原文。细节见 `OPTIMIZATION_REPORT.md`。
