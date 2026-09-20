# ULM-Fast

decoupler **univariate linear model**
([Badia-i-Mompel et al. 2022](https://doi.org/10.1093/bioadv/vbac016)).
One method, not the ensemble (`wsum` / `mlm` / VIPER).

## Runtime

Paper-scale ladder, same cells×genes as scTenifoldKnk-Fast through **7500×7500** (observations × genes, 40 sources). Not a ceiling / 16G cgroup / host 1.3× walk. Seed 21, synthetic. One discarded 300×1000 Fast warmup, then one timed process per rung. Linux, `OPENBLAS/OMP/MKL_NUM_THREADS=8`. Contrasts are decoupler 2.2.0 `_func_ulm`. JSON: `benchmarks/paper_scale_ladder.json`. Steps: `实验计划.md`.

| Cells | Genes | decoupler 2.2.0 | Local Fast |
|------:|------:|----------------:|-----------:|
| 300 | 1000 | 9.703 s | 0.018 s |
| 1000 | 1000 | 8.626 s | 0.053 s |
| 1000 | 5000 | 8.349 s | 0.195 s |
| 2500 | 5000 | 8.636 s | 0.477 s |
| 5000 | 5000 | 9.566 s | 0.933 s |
| 5000 | 7500 | 10.21 s | 1.399 s |
| 7500 | 5000 | 10.20 s | 1.027 s |
| 7500 | 7500 | 11.12 s | 2.042 s |

The table above is **synthetic**. On another machine run ULM of cells × genes
against Hallmark 0/1 weights on the GSE131907 slice. Prefer decoupler 2.2.0.
Config: [`实验计划.md`](实验计划.md) and
[`../benchmarks/gse131907/five_kernels/`](../benchmarks/gse131907/five_kernels/).

## 加速方法与效果

```text
r = cor(adj, mat.T)
t = r * sqrt(df / ((1−r+ε)(1+r+ε)))    # ε = 2.2e-16, df = n_genes−2
p = 2 * t.sf(|t|, df)
```

| 算子 | 用法 |
|---|---|
| A | 协方差 GEMM |
| B | 相关 / t 充分于逐源 `linregress` |
| D | 权重矩阵 `adj` 对所有 observation 共用 |

## Usage

```python
from ulmfast import ulm

# mat: observations × genes; adj: genes × sources
out = ulm(mat, adj)
out.tvalue, out.pvalue
```
