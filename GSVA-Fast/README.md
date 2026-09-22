# GSVA-Fast

`SSGSEAPlan(gene_sets, n_genes)` prepares set membership once for repeated
rank blocks. `plan.score(average_ranks, descending_positions, ...)` transforms
each participating gene once per block, reusing it across overlapping sets.
Set members still follow GSVA's unique, ascending-gene convention; rank tie
handling and complete-result range normalization are unchanged.

Exact-equivalent PLAGE / z-score / ssGSEA, matched to [GSVA](https://doi.org/10.1186/1471-2105-14-7) 2.4 — without the `lapply` tax.

## How we go faster

### Trick

| Path | Upstream pain | Our move |
|---|---|---|
| **PLAGE** | Full `svd` per gene set, keep only `v[,1]` | Leading eigenpair on the subset Gram, then map back |
| **ssGSEA** | Closed-form walk + double ranking via `lapply`/`vapply` | One stable sort per sample; bounded sample blocks and real-sized gene-set gathers |
| **z-score** | `lapply` + `colSums` | Gather and sum each gene set at its actual size |
| Kernel GSVA | Already in C | **We don't rewrite it** |

**0.2.2**: ssGSEA processes bounded sample blocks and normalizes the final
scores globally. All three methods gather gene sets at their real lengths,
without padding every set to the largest one. PLAGE retains its existing
per-set `eigh` worker policy (parallel only when there are ≥200 sets).

### 0.2.2：本轮 GSE131907 实测

同一批 800 细胞、固定 seed=21；官方 R **GSVA 2.0.7**，Hallmark 7.5 在两档
分别保留 49/50 个基因集。以下为单次核耗时和整个进程峰值 RSS。

| 基因数 | 方法 | 官方 R（秒） | 0.2.1（秒） | 0.2.2（秒） | 峰值 RSS：0.2.1 → 0.2.2（GB） |
|---:|---|---:|---:|---:|---:|
| 2000 | plage | 0.333000 | 0.054968 | 0.018789 | 0.1562 → 0.0745 |
| 2000 | zscore | 0.275000 | 0.018084 | 0.009995 | 0.1469 → 0.0734 |
| 2000 | ssgsea | 0.644000 | 0.104617 | 0.075434 | 0.2502 → 0.0879 |
| 10000 | plage | 1.218000 | 0.100852 | 0.086190 | 0.3059 → 0.2444 |
| 10000 | zscore | 0.680000 | 0.043021 | 0.023683 | 0.2874 → 0.2291 |
| 10000 | ssgsea | 1.160000 | 0.369261 | 0.242199 | 0.5997 → 0.1804 |

22 组对照和消融全部通过 `max_abs < 1e-12` 检查；PLAGE 对齐符号后比较。
10000 基因档 ssGSEA 比 0.2.1 快 1.52 倍、RSS 少 69.9%。PLAGE 的集合数低于
200，默认线程池未启用，不能从本轮消融声称线程池加速。ssGSEA 默认两档均
分块；小档关闭分块后 RSS 略低，不能声称其有稳定的分块内存收益。
详见 [本轮报告](OPTIMIZATION_REPORT.md) 和 [复现脚本](../benchmarks/gse131907/README.md)。

### Historical 0.2.0 numbers (GSVA 2.4.4; warm median; `pytest` 9 passed)

| Method | Scale | Fast | R | vs R | v1→v2 |
|---|---|---:|---:|---:|---:|
| ssGSEA | 800×200×80×25 | 0.0212 s | 0.423 s | **20.0×** | **2.06×** |
| ssGSEA | 1500×400×120×40 | 0.1017 s | 1.010 s | **9.93×** | **1.59×** |
| PLAGE | 800×200×80×25 | 0.008 s | 0.037 s | **4.9×** | — |
| z-score | 800×200×80×25 | 0.002 s | 0.015 s | **8.8×** | — |

### Correctness

vs R: `< 10⁻¹²` (align PLAGE signs first). ssGSEA v1→v2: **bit-identical**.

## Vs the original

| | Original GSVA | This repo |
|---|---|---|
| Estimators (PLAGE / z / ssGSEA) | Hänzelmann / Tomfohr / Barbie | **Same** on the default path |
| API | `gsva()` + SummarizedExperiment / `gsvaParam` | Plain NumPy functions — **not** an S4 drop-in |
| Kernel GSVA | C implementation | **Not shipped** — keep using GSVA |
| PLAGE signs | SVD sign ambiguity | Same ambiguity; force ⟨Fast,R⟩≥0 per row before comparing |
| Gene-set input | Symbol names / GeneSetCollection | **0-based integer index** lists (you map names) |
| Parallelism | BiocParallel etc. | Vectorization first; no Bioc parallel wrapper |

---

## Installation

Python ≥ 3.10. From this folder:

```bash
python -m pip install -e ".[test]"
python -m pytest
```

Optional R goldens: R + Bioconductor GSVA, `Rscript` on `PATH` or `RSCRIPT`.

## Usage

```python
from gsvafast import plage, zscore, ssgsea
P = plage(X, gene_sets)   # X: genes × samples
S = ssgsea(X, gene_sets, alpha=0.25, working_memory_mb=64)
```

The workspace setting covers temporary ssGSEA arrays, excluding input and
final output; it is not a total process-memory limit, and at least one
sample is processed. `sample_chunk=X.shape[1]` disables sample tiling for
controlled comparisons. Changing the block size leaves the ranking and
global score normalization unchanged.

Cite Hänzelmann / Tomfohr / Barbie. Deep dive: `OPTIMIZATION_REPORT.md`.
