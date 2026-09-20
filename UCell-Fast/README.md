# UCell-Fast

UCell Mann–Whitney signature scores
([Andreatta & Carmona 2021](https://doi.org/10.1016/j.csbj.2021.06.043)).
Kernel only: not Seurat / SingleCellExperiment wrappers or kNN smoothing.

## Runtime

Paper-scale ladder, same cells×genes as scTenifoldKnk-Fast through **7500×7500**. Not a ceiling / 16G cgroup / host 1.3× walk. Seed 21, synthetic, 20 signatures × 25 genes, `maxRank=min(1500,n_genes)`. One discarded 300×1000 Fast warmup, then one timed process per rung. Linux, `OPENBLAS/OMP/MKL_NUM_THREADS=8`. Contrasts are per-cell `u_stat` loops of the same Φ (UCell R was not installed). JSON: `benchmarks/paper_scale_ladder.json`. Steps: `实验计划.md`.

| Cells | Genes | Per-cell official algebra | Local Fast |
|------:|------:|--------------------------:|-----------:|
| 300 | 1000 | 0.106 s | 0.025 s |
| 1000 | 1000 | 0.262 s | 0.139 s |
| 1000 | 5000 | 0.791 s | 0.541 s |
| 2500 | 5000 | 1.643 s | 1.209 s |
| 5000 | 5000 | 3.342 s | 2.403 s |
| 5000 | 7500 | 5.306 s | 4.101 s |
| 7500 | 5000 | 6.011 s | 3.975 s |
| 7500 | 7500 | 7.621 s | 6.168 s |

The table above is **synthetic**. On another machine score Hallmark signatures
on the GSE131907 slice, `maxRank=min(1500,n_genes)`, BLAS threads 1. Config:
[`实验计划.md`](实验计划.md) and
[`../benchmarks/gse131907/five_kernels/`](../benchmarks/gse131907/five_kernels/).

## 加速方法与效果

```text
rank  = frankv(-expr, ties="average")     # 1 = highest
clip  = min(rank, maxRank)                # missing → maxRank (impute)
score = 1 − (sum(clip) − n(n+1)/2) / (n·maxRank − n(n+1)/2)
```

| 算子 | 用法 |
|---|---|
| A | `rankdata` 沿基因轴一次 |
| B | 秩和充分于 U |
| C | 细胞可分块 |
| D | 同一秩矩阵供所有签名复用 |

## Usage

```python
from ucellfast import ucell_scores

# expression: genes × cells
scores = ucell_scores(expression, signatures=[[0, 1, 2], [5, 6]], max_rank=1500)
# two-sided: (pos_idx, neg_idx)
scores = ucell_scores(expression, signatures=[([0, 1], [8, 9])])
```
