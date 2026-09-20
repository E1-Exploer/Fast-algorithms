# CisTarget-Fast

pySCENIC / ctxcore **cisTarget** recovery AUC and NES. Not GENIE3.
Cell-wise AUCell is `aucellfast` (same recovery identity).

## Runtime

Paper-scale ladder, same cells×genes as scTenifoldKnk-Fast through **7500×7500** (`n_features` = cells, `total_genes` = genes, ≤40 hits, `auc_threshold=0.05`). Not a ceiling / 16G cgroup / host 1.3× walk. Seed 21, synthetic. One discarded 300×1000 Fast warmup, then one timed process per rung. Linux, `OPENBLAS/OMP/MKL_NUM_THREADS=8`. Contrasts are ctxcore 0.2.0 `recovery.aucs`. JSON: `benchmarks/paper_scale_ladder.json`. Steps: `实验计划.md`.

Official times stay near 5 s across rungs (import + pandas + per-feature `weighted_auc1d`). Fast is the closed-form clip sum.

| Cells | Genes | ctxcore 0.2.0 | Local Fast |
|------:|------:|--------------:|-----------:|
| 300 | 1000 | 5.424 s | 0.35 ms |
| 1000 | 1000 | 5.027 s | 1.92 ms |
| 1000 | 5000 | 5.299 s | 1.70 ms |
| 2500 | 5000 | 5.018 s | 4.60 ms |
| 5000 | 5000 | 4.992 s | 4.99 ms |
| 5000 | 7500 | 5.177 s | 4.45 ms |
| 7500 | 5000 | 5.038 s | 6.96 ms |
| 7500 | 7500 | 4.926 s | 5.68 ms |

The table above is **synthetic**. On another machine rank genes per cell on
the GSE131907 slice and recover Hallmark members (`auc_threshold=0.05`).
Prefer ctxcore 0.2.0 as the official arm. Config: [`实验计划.md`](实验计划.md)
and [`../benchmarks/gse131907/five_kernels/`](../benchmarks/gse131907/five_kernels/).

## 加速方法与效果

```text
cutoff = round(auc_threshold * N) - 1
AUC    = Σ w · max(cutoff − rank, 0) / ((cutoff+1) Σ w)
NES    = (AUC − mean) / sd          # ddof=0 over features
```

| 算子 | 用法 |
|---|---|
| A | 特征 × 签名基因的 clip–加权求和 |
| B | 闭式 AUC，不物化 recovery 曲线 |
| C | 特征分块（矩阵积足够小时一次算完） |

## Usage

```python
from cistargetfast import cistarget_auc_nes

# rankings: features × genes-in-signature, 0-based
out = cistarget_auc_nes(rankings, weights, total_genes=20000, auc_threshold=0.05)
out.auc, out.nes
```
