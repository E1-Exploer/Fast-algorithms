# AddModuleScore-Fast

`prepare_module_score(expression, features, ...)` returns a `ModuleScorePlan`.
It builds each bin's candidate pool once and preserves the previous sequence
of per-feature NumPy random draws. The plan exposes `controls` for inspection
and scores cell blocks through `plan.score(expression_block)` without drawing
again. A SciPy sparse membership matrix evaluates feature/control sums in one
batch; original member multiplicities and sampled-control deduplication are
preserved. Floating-point summation order can change by a few last bits.

Seurat ``AddModuleScore`` / Tirosh 2016 gene-module scores. Kernel
only: not Seurat S4 or ggplot2.

## Runtime (historical)

Paper-scale ladder, same cells×genes as scTenifoldKnk-Fast through **7500×7500**. Not a ceiling / 16G cgroup / host 1.3× walk. Seed 21, synthetic, 10 sets × 20 genes, `nbin=24`, `ctrl≤100`. One discarded 300×1000 Fast warmup, then one timed process per rung. Linux, `OPENBLAS/OMP/MKL_NUM_THREADS=8`. Contrasts are per-cell mean loops of the same Φ (Seurat R was not installed). JSON: `benchmarks/paper_scale_ladder.json`. Steps: `实验计划.md`.

On 7500×5000 and 7500×7500 Fast is **not** faster than the per-cell loop (1.536 s vs 1.322 s; 2.186 s vs 2.114 s). Those rungs are reported, not dropped.

| Cells | Genes | Per-cell official algebra | Local Fast |
|------:|------:|--------------------------:|-----------:|
| 300 | 1000 | 0.038 s | 0.008 s |
| 1000 | 1000 | 0.118 s | 0.025 s |
| 1000 | 5000 | 0.244 s | 0.130 s |
| 2500 | 5000 | 0.808 s | 0.340 s |
| 5000 | 5000 | 0.884 s | 0.752 s |
| 5000 | 7500 | 1.946 s | 1.438 s |
| 7500 | 5000 | 1.322 s | 1.536 s |
| 7500 | 7500 | 2.114 s | 2.186 s |

The table above is **synthetic**. On another machine score Hallmark 7.5 sets
(≥2 genes in the slice) on the same GSE131907 `expression` (cells × genes),
`nbin=24`, `ctrl=100`, `seed=1`, BLAS threads 1. Config:
[`实验计划.md`](实验计划.md) and
[`../benchmarks/gse131907/five_kernels/`](../benchmarks/gse131907/five_kernels/).

## 加速方法与效果

### 方法

```text
score = mean(features) − mean(unique same-bin controls)
```

Bins: gene means, `rnorm/1e30` jitter, `cut_number` (R type-7 quantiles,
`right=FALSE`). Controls: `ctrl` draws per feature from that gene's bin
(the gene itself is in the pool), then `unique`.

| 算子 | 用法 |
|---|---|
| A | 细胞方向 `mean` |
| B | 对照下标的集合（不是抽到的多重集） |
| C | 不复制表达矩阵 |
| D | 分箱对所有基因集只算一次 |

NumPy RNG ≠ R `sample()`. Bit-identity with Seurat needs shared control
indices or an R path.


## This machine (paper-benchmark)

**Machine:** `AMD EPYC 7543 32-Core Processor`, 16 logical CPUs, `MemTotal` 96806260 kB (from `/proc/cpuinfo` and `/proc/meminfo`).

**Protocol:** three fresh processes; Fast then official within each repeat; `OPENBLAS` / `OMP` / `MKL` / algorithm threads = 1; kernel time after import and after data are in memory, before writes. Report median and the three times; peak RSS when recorded (`/usr/bin/time -v`, includes the interpreter).

**Parameters:** frozen `pbmc3k__c800_g2000`; Hallmark 7.5; `nbin=24`, `ctrl=50`; **shared** control indices from Seurat/ggplot2 `cut_number` + R `sample(seed=1)`; official Seurat Φ on those controls.

| Arm | Three kernel times (s) | Median (s) | Peak RSS median |
|---|---|---:|---:|
| Fast | 0.034886, 0.032668, 0.025189 | 0.032668 | 70.0 MB |
| Official | 0.757, 0.834, 0.496 | 0.757 | (official RSS in suite process table) |

**Numeric:** max abs `2.020605904817785e-14`, **pass**.

The synthetic ladder above is **historical** and is not this machine's paper-benchmark table.

## Installation

```bash
pip install /path/to/AddModuleScore-Fast
```

## Usage

```python
from addmodulescorefast import add_module_score

# expression: cells × genes
scores = add_module_score(expression, features=[[0, 1, 2], [10, 11]], nbin=24, ctrl=100, seed=1)
```
