# GSVA-Fast optimization report

## 0.2.2：GSE131907 真实数据验证（2026-09-18）

本轮减少基因集取数时的补齐数组，并将 ssGSEA 的样本计算分块，最终仍按全部
分数的共同范围归一化。10000 基因档 ssGSEA 从 0.369261 秒降到 0.242199 秒
（1.52 倍），峰值 RSS 从 0.5997 GB 降至 0.1804 GB（降低 69.9%）。

| 基因数 | 方法 | 官方 R（秒） | 0.2.1（秒） | 0.2.2（秒） | 峰值 RSS：0.2.1 → 0.2.2（GB） |
|---:|---|---:|---:|---:|---:|
| 2000 | plage | 0.333000 | 0.054968 | 0.018789 | 0.1562 → 0.0745 |
| 2000 | zscore | 0.275000 | 0.018084 | 0.009995 | 0.1469 → 0.0734 |
| 2000 | ssgsea | 0.644000 | 0.104617 | 0.075434 | 0.2502 → 0.0879 |
| 10000 | plage | 1.218000 | 0.100852 | 0.086190 | 0.3059 → 0.2444 |
| 10000 | zscore | 0.680000 | 0.043021 | 0.023683 | 0.2874 → 0.2291 |
| 10000 | ssgsea | 1.160000 | 0.369261 | 0.242199 | 0.5997 → 0.1804 |

复用 GSE131907 固定 seed=21 的同一批 800 细胞及 2000/10000 基因表达切片，
不重新抽样。常量行过滤只做一次，本轮两档均未移除基因。Hallmark **7.5** 与
切片取交集，保留至少两个基因的集合，分别留下 **49 / 50 个基因集**。官方
R 使用 **GSVA 2.0.7**；这是本轮实际安装与测量的版本，区别于下方历史 GSVA
2.4.4 记录。所有组读取相同保存的表达值和基因集索引。

两档分别测量 PLAGE、z-score、ssGSEA 的官方、冻结 Fast 0.2.1、新版 0.2.2；
另测 PLAGE 关闭线程池、ssGSEA 关闭样本分块，共 **22 组**，全部执行与精度
检查通过。PLAGE 先按每个基因集对齐符号，再比较完整分数矩阵。新版对官方
R 的最大误差：PLAGE `1.251776e-14`、z-score `6.927792e-14`、ssGSEA `0`，
均通过既有 `max_abs < 1e-12` 标准。新版对冻结基线：z-score 和 ssGSEA
逐元素完全一致；PLAGE max-abs 为 `5.551115e-17`。各档 RMSE 及全部消融
原始记录保存在本轮结果目录的 `runs.jsonl` 和 `SUMMARY.md`。

PLAGE 原有线程池仅在至少 200 个基因集时启用。本轮只有 49/50 个集合，
默认就走串行路径，关闭线程池没有改变实际计算路径，因此本轮不能证明
PLAGE 的线程池收益。关闭后的两档耗时为默认的 1.004 / 0.993 倍，反映单次
计时差异。

按本轮冻结源码的 64 MiB 预算规则和最大集合大小 122/191，ssGSEA 默认每块
处理 **494 / 102 个细胞**，两档都实际分块；关闭分块后均一次处理 800 个细胞。
2000 基因档关闭分块耗时 0.079987 秒（默认 0.075434 秒），RSS 0.0872 GB，
略低于默认 0.0879 GB，不能据此声称小档有稳定的分块内存收益。10000 基因档
关闭分块耗时 0.302632 秒、RSS 0.3044 GB，高于默认的 0.242199 秒、0.1804 GB。

每组仅测量一次，独立进程顺序执行，墙钟只包含方法核，排除包加载、输入读取、
预处理和输出保存；RSS 包含整个进程及运行时。GB 按 `10^9` 字节换算。
Mac 的 `hw.memsize=17179869184` 字节，预算为 `15032385536` 字节。
BLAS 在各测量子进程内固定为一个线程。基础提交为
`04cd95c3f44c845cfd9872c2a48ffe3fa74aae49`；新版使用其上的修改源码，正式测量
前已保存源码快照。本轮没有新增提交。这些结果仅适用于上述方法和输入，
不代表 kernel GSVA 的加速，也不能直接外推到其他数据或机器。

复现步骤和全部对照/消融入口见 [共享验证脚本](../benchmarks/gse131907/README.md)。
下面各节为历史结果，不与本轮秒数合并。

## Iteration 0.2.1: PLAGE eigh pool (ssGSEA ranking unchanged)

### Change

PLAGE per-set `eigh` pools only if `n_sets ≥ 200`
(`gsva_threadpool_workers`; `GSVAFAST_NUM_THREADS`). Never a hardcoded 8.
ssGSEA tie correction stays serial (empty-tie samples are cheaper than a
join). No kernel GSVA.

### Validation

- 10 tests passed.
- ssGSEA 800×200×80×25 vs frozen 0.2.0: 0.0209→0.0208 s (**1.01×**),
  max abs **0**.
- Official GSVA 2.4.4 ssGSEA 200×40×12×15: 0.0830 vs Fast 0.0057 s
  (**14.5×**), max abs **5.68×10⁻¹⁴**.

## 0.2.0 iteration-v2: fused exact ssGSEA ranking

The 0.1.0 ssGSEA path first called SciPy `rankdata` independently for every
sample and then performed a second stable sort of those ranks to obtain walk
positions. Both passes are `O(s g log g)` and move the full genes × samples
matrix.

Version 0.2.0 performs one stable ascending column sort. Its permutation gives
1-based ranks directly and, reversed by value group, gives stable descending
positions. Only tied runs are corrected: each run receives its average rank,
then integer truncation reproduces GSVA's `mode(R) <- "integer"`; original gene
order is retained within descending ties. This is an exact data-layout rewrite:
the ssGSEA estimator and asymptotic complexity remain `O(s g log g)`, but the
leading sort count falls from two to one.

Validation adds tied-expression and official-GSVA regression coverage.
All **9 tests pass**. Tied random integer expression and continuous
inputs both match GSVA 2.4.4 within `1e-12`; v1 and v2 are bit-identical on the
fixed benchmark (`max abs = 0`).

Warm results below use seed 7, `OMP_NUM_THREADS=8`,
`OPENBLAS_NUM_THREADS=1`, one warm-up, and three timed repetitions (median).
The official R process is warmed and likewise measured three times.

| genes × samples × sets × set size | v1 | v2 | v1→v2 | GSVA 2.4.4 | official→v2 |
|---|---:|---:|---:|---:|---:|
| 800 × 200 × 80 × 25 | 0.0437 s | 0.0212 s | 2.06× | 0.423 s | 20.0× |
| 1500 × 400 × 120 × 40 | 0.1619 s | 0.1017 s | 1.59× | 1.010 s | 9.93× |

Cold process wall time at 1500 × 400 × 120 × 40 was 0.68 s median for v1
and 0.66 s median for v2. Peak RSS was 165.6 MiB for v1 and 180.2 MiB for
v2: the fused path is faster but uses about 14.7 MiB (8.9%) more peak memory
for simultaneous rank and permutation arrays. No memory improvement is claimed.

Rejected iteration-v2 attempts are reported, not published as wins:

- Batched PLAGE `eigh` grouped by set size was 0.81×, 0.82×, and 0.99× the
  v1 speed on three audited workloads, so the scalar LAPACK dispatch was kept.
- A safeguarded vectorized Newton replacement for scTenifoldNet secular
  bisection was slower at 400 × 200 and lost valid sign brackets on clustered
  spectra. It was fully reverted; no scTenifoldNet v2 is published.

## Context

After NMF-Fast 0.1.0. Local Bioconductor GSVA **2.4.4**. MAGIC /
inferCNV are not installed. slingshot / palantir were skipped.

## Reference defects

1. **PLAGE** (`rightsingularsvdvectorgset`): `svd(Z[set, ])` then
   `s$v[, 1]`. Full economy SVD per gene set; only the leading right
   vector is used.
2. **ssGSEA**: the Barbie walk `.fastRndWalk` is already closed form,
   but GSVA `lapply`s samples and `vapply`s gene sets with `match` /
   `order`.
3. **z-score**: `lapply` + `colSums(Z[set, ]) / sqrt(k)` after the
   same row-scale.

Kernel GSVA is compiled C (`gsva_score_genesets_R`) and is not the
target.

## Algorithm change

- PLAGE: batched gather, Gram `Z_s Z_s^T` (`g × g`), one `eigh` for
  the leading pair, `v = Z_s^T u`. Same vector as SVD, no unused
  singular vectors.
- ssGSEA: one `colRanks`-compatible rank matrix, one stable argsort,
  padded gather of weights and ranks, closed-form in/out walk.
- z-score: the same padded gather / row sum.

## Validation

GSVA 2.4.4 on this machine. `pytest`: 7 passed.

| Pair | Max abs |
|---|---:|
| z-score vs `GSVA:::zscore` | `< 10⁻¹²` |
| PLAGE vs `GSVA:::plage` (sign-aligned) | `< 10⁻¹²` |
| ssGSEA raw vs `normalization=FALSE` | `< 10⁻¹²` |
| ssGSEA range-normalized vs R | `< 10⁻¹²` |

## Performance

`OMP_NUM_THREADS=8`, `OPENBLAS_NUM_THREADS=1`, warmed R.

| Method | Size (genes × samples × sets × set size) | Fast | R GSVA | Speedup |
|---|---|---:|---:|---:|
| ssGSEA | 800 × 200 × 80 × 25 | 0.044 s | 0.446 s | **10.3×** |
| ssGSEA | 1500 × 400 × 120 × 40 | 0.132 s | 1.114 s | **8.4×** |
| PLAGE | 800 × 200 × 80 × 25 | 0.008 s | 0.037 s | **4.9×** |
| PLAGE | 1500 × 400 × 120 × 40 | 0.035 s | 0.162 s | **4.6×** |
| z-score | 800 × 200 × 80 × 25 | 0.002 s | 0.015 s | **8.8×** |
| z-score | 1500 × 400 × 120 × 40 | 0.018 s | 0.046 s | **2.6×** |

## Limitations

Not an S4 / `gsvaParam` wrapper. Kernel GSVA is omitted. PLAGE sign
must be aligned before comparing matrices.
