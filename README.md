# NMF-Fast

R [NMF](https://cran.r-project.org/package=NMF) 0.28 **NNDSVD** 种子的精确等价加速。

## 加速方法与效果

### 方法

| 后端 | 含义 |
|---|---|
| **exact（默认）** | Gram 部分特征分解 + Rayleigh–Ritz；病态回退 LAPACK |
| **full** | 完整 LAPACK，最接近 R |
| **approx** | 随机 Halko；**仅显式** `backend="approx"` |

### 效果（`pytest` 13 passed）

| 规模 | full | exact | R | full→exact | R→exact |
|---|---:|---:|---:|---:|---:|
| 2000×800×20 | 0.403 s | 0.0670 s | 0.475 s | **6.02×** | **7.09×** |

RSS：138.4→83.7 MiB。exact vs R：`<9.7×10⁻¹³`。

## 与原方法的差异

| 项目 | 原 R NMF | 本仓库 |
|---|---|---|
| 范围 | 完整 `nmf()` S4（多种算法/种子） | **仅 NNDSVD 初始化** |
| Lee / Brunet 更新 | C `.Call` | **不替换**；请继续用 NMF |
| `svd(A,k,k)` | 完整 LAPACK | exact 为数学等价子空间路径；要对齐 R 用 `backend="full"` 或共享 U,S,V |
| 随机 densify | R `runif` | NumPy RNG，**分布同、序列不同** |
| `backend="approx"` | — | **不同估计量**（随机范围查找），不得当作 exact |
| API | S4 / formula | `nndsvd(A, k)` NumPy/CSR |

---

## Installation

Python ≥ 3.10. From this folder (PowerShell on Windows, bash on Linux/macOS):

```bash
python -m pip install -e ".[test]"
python -m pytest
```

Optional R golden tests: install R + NMF, put `Rscript` on `PATH`, or set `RSCRIPT`.

## Usage

```python
from nmffast import nndsvd
W, H = nndsvd(A, k)                   # exact
W, H = nndsvd(A, k, backend="full")   # 对齐 R
W, H = nndsvd(A, k, backend="approx") # 随机，显式
```

Cite Boutsidis & Gallopoulos；Gaujoux & Seoighe. 细节见 `OPTIMIZATION_REPORT.md`。
