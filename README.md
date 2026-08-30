# WGCNA-Fast

[WGCNA](https://cran.r-project.org/package=WGCNA) `TOMsimilarity`（邻接 → 拓扑重叠）的精确等价加速。

## 加速方法与效果

### 方法

- 与 1.74 相同闭式：`diag←1`、连通度、`AAᵀ`、五种 `TOMType` × `TOMDenom`
- 一次 GEMM + 广播归一化，去掉 C 逐对循环
- **0.2.0**：Gram **原位**写成 TOM；私有 adjacency 复用为分母，少建多份 N×N

### 效果（`pytest` 19 passed）

| n | WGCNA 1.74 | Fast | 加速 | 误差 |
|---|---:|---:|---:|---|
| 400 | 0.270 s | 0.002 s | ~**135×**（含 R 包装） | `5.6×10⁻¹⁶` |
| 800 热 | 0.283 s | 0.019 s | **14.7×** | `<10⁻¹²` |
| 4000 v1→v2 | 0.434→0.355 s | — | **1.22×**；RSS **-53%** | vs v1 **0** |

## 与原方法的差异

| 项目 | 原 WGCNA | 本仓库 |
|---|---|---|
| `TOMsimilarity` 估计量 | `tomSimilarityFromAdj` | **相同**（六种 type×两种 denom 已测） |
| `adjacency` / bicor / 软阈值 | 有 | **未实现** |
| blockwiseModules 全流程 | 有 | **未实现**；只替换 TOM 核 |
| API | R | Python `tom_similarity` |
| 输入 | 方阵邻接 | 同；**不就地修改**调用方矩阵 |
| 稀疏近似 TOM | — | **无**；仍是稠密 O(n²) 存储 |
| `suppressTOMForZeroAdjacencies` | C 分支 | 跟随 signed/Nowick 分支语义（见报告） |

---

## Installation

Python ≥ 3.10. From this folder (PowerShell on Windows, bash on Linux/macOS):

```bash
python -m pip install -e ".[test]"
python -m pytest
```

Optional R golden tests: install R + WGCNA, put `Rscript` on `PATH`, or set `RSCRIPT` to `Rscript.exe` / `Rscript`.

## Usage

```python
from wgcnafast import tom_similarity
tom = tom_similarity(adjacency, tom_type="unsigned", tom_denom="min")
```

Cite Langfelder & Horvath (2008). 细节见 `OPTIMIZATION_REPORT.md`。
