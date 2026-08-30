# GSVA-Fast

PLAGE / z-score / ssGSEA 的精确等价加速，对齐 [GSVA](https://doi.org/10.1186/1471-2105-14-7) 2.4。

## 加速方法与效果

### 方法

| 路径 | 原实现缺陷 | 本仓库改法 |
|---|---|---|
| **PLAGE** | 每基因集完整 `svd`，只用 `v[,1]` | 子集 Gram 上取主特征对再映回 |
| **ssGSEA** | 闭式 walk + `lapply`/`vapply`，样本上排两次序 | **一次**稳定排序 → padded gather |
| **z-score** | `lapply` + `colSums` | 同一 gather / 行和 |
| Kernel GSVA | 已在 C 库 | **不重写** |

### 效果（GSVA 2.4.4；热中位数；`pytest` 9 passed）

| 方法 | 规模 | Fast | R | vs R | v1→v2 |
|---|---|---:|---:|---:|---:|
| ssGSEA | 800×200×80×25 | 0.0212 s | 0.423 s | **20.0×** | **2.06×** |
| ssGSEA | 1500×400×120×40 | 0.1017 s | 1.010 s | **9.93×** | **1.59×** |
| PLAGE | 800×200×80×25 | 0.008 s | 0.037 s | **4.9×** | — |
| z-score | 800×200×80×25 | 0.002 s | 0.015 s | **8.8×** | — |

### 正确性

vs R：`< 10⁻¹²`（PLAGE 需符号对齐）。ssGSEA v1→v2：**位级相同**。

## 与原方法的差异

| 项目 | 原 GSVA | 本仓库 |
|---|---|---|
| 估计量（PLAGE / z / ssGSEA） | Hänzelmann / Tomfohr / Barbie | **相同**（默认路径） |
| API | `gsva()` + SummarizedExperiment / `gsvaParam` | 纯 NumPy 函数，**非** S4 即插 |
| Kernel GSVA | C 实现 | **未实现**，请继续用 GSVA |
| PLAGE 符号 | SVD 符号任意 | 同样任意；比较前按行使 ⟨Fast,R⟩≥0 |
| 基因集输入 | 字符基因名 / GeneSetCollection | **0-based 整数下标**列表（调用方映射） |
| 并行 | BiocParallel 等 | 本包以向量化为主，不包装 Bioc 并行 |

---

## Installation

Python ≥ 3.10. From this folder (PowerShell on Windows, bash on Linux/macOS):

```bash
python -m pip install -e ".[test]"
python -m pytest
```

Optional R golden tests: install R + Bioconductor GSVA, put `Rscript` on `PATH`, or set `RSCRIPT`.

## Usage

```python
from gsvafast import plage, zscore, ssgsea
P = plage(X, gene_sets)   # X: genes × samples
S = ssgsea(X, gene_sets, alpha=0.25)
```

Cite Hänzelmann / Tomfohr / Barbie. 细节见 `OPTIMIZATION_REPORT.md`。
