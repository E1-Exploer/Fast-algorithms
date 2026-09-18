# WGCNA-Fast

Exact-equivalent turbo for [WGCNA](https://cran.r-project.org/package=WGCNA) `TOMsimilarity` (adjacency → topological overlap). One GEMM to rule them all.

## How we go faster

### Trick

- Same closed form as 1.74: `diag←1`, connectivity, `AAᵀ`, five `TOMType` × `TOMDenom`
- One GEMM + broadcast normalize — no C pairwise loops
- **0.2.0**: write TOM **in-place** over the Gram; reuse the private adjacency as the denominator (fewer N×N temps)
- **0.2.1**: chunked broadcasts on `os.cpu_count()` workers for `min(k_i,k_j)-A_ij` (no extra full N×N)
- **0.2.2**: all normalization paths use bounded row blocks with a shared
  workspace, including type-2 and suppression cases. The original matrix
  product and elementwise arithmetic order are retained.

### 0.2.2：本轮 GSE131907 实测

同一批 800 细胞、固定 seed=21；官方 WGCNA 1.74。单次核耗时与整个进程的
峰值 RSS 如下，完整矩阵均通过 `max_abs < 1e-12` 检查，新旧 Fast 输出完全一致。

| 基因数 | 方法 | 官方 R（秒） | 0.2.1（秒） | 0.2.2（秒） | 峰值 RSS：0.2.1 → 0.2.2（GB） |
|---:|---|---:|---:|---:|---:|
| 2000 | tom | 0.266000 | 0.153343 | 0.150354 | 0.1685 → 0.1575 |
| 10000 | tom | 19.193000 | 18.732730 | 18.512872 | 2.3949 → 2.1649 |

本次主要降低内存：10000 基因档比 0.2.1 少 9.6% RSS；约 1.2% 的耗时差别
不足以证明稳定提速。10 组对照和消融全部完成。只覆盖 unsigned/min TOM。
详见 [本轮报告](OPTIMIZATION_REPORT.md) 和 [复现脚本](../benchmarks/gse131907/README.md)。

### Historical numbers (before 0.2.2; `pytest` 19 passed)

| n | WGCNA 1.74 | Fast | Speedup | Error |
|---|---:|---:|---:|---|
| 400 | 0.270 s | 0.002 s | ~**135×** (incl. R wrap) | `5.6×10⁻¹⁶` |
| 800 warm | 0.283 s | 0.019 s | **14.7×** | `<10⁻¹²` |
| 4000 v1→v2 | 0.434→0.355 s | — | **1.22×**; RSS **-53%** | vs v1 **0** |

## Vs the original

| | Original WGCNA | This repo |
|---|---|---|
| `TOMsimilarity` estimator | `tomSimilarityFromAdj` | **Same** (six type × two denom tested) |
| `adjacency` / bicor / soft-threshold | Yes | **Not here** |
| Full `blockwiseModules` pipeline | Yes | **Not here** — TOM kernel only |
| API | R | Python `tom_similarity` |
| Input | Square adjacency | Same; **does not** mutate your matrix in place |
| Sparse TOM approx | — | **No** — still dense O(n²) storage |
| `suppressTOMForZeroAdjacencies` | C branch | Follows signed/Nowick branch semantics (see report) |

---

## Installation

Python ≥ 3.10. From this folder:

```bash
python -m pip install -e ".[test]"
python -m pytest
```

Optional R goldens: R + WGCNA, `Rscript` on `PATH` or `RSCRIPT`.

## Usage

```python
from wgcnafast import tom_similarity
tom = tom_similarity(adjacency, tom_type="unsigned", tom_denom="min")
```

`working_memory_mb=64.0` (MiB) limits normalization scratch shared across all
workers. It excludes the input, private adjacency, Gram/output, BLAS workspace
and connectivity calculation. A single row is the minimum block; this is not
a hard cap on process RSS. `n_jobs` or `WGCNAFAST_TOM_JOBS` controls the worker
limit. A sufficiently large workspace disables row tiling for an ablation.

The historical table is separate from the current GSE131907 measurements.
The current suite reuses one saved adjacency for official R, the frozen
baseline, this version and ablations, and compares full matrices. Do not
compare raw expression against a TOM function or treat skipped R tests as
passed official comparisons.

Cite Langfelder & Horvath (2008). Deep dive: `OPTIMIZATION_REPORT.md`.
