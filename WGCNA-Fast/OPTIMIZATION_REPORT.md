# WGCNA-Fast optimization report

## 0.2.2：GSE131907 真实数据验证（2026-09-18）

本轮主要收益是减少内存。10000 基因档的进程峰值 RSS 从 2.3949 GB 降至
2.1649 GB，降低 9.6%；耗时从 18.732730 秒变为 18.512872 秒，仅有约 1.2%
差别，单次实验不能证明稳定的速度提升。2000 基因档 RSS 降低 6.5%。

| 基因数 | 方法 | 官方 R（秒） | 0.2.1（秒） | 0.2.2（秒） | 峰值 RSS：0.2.1 → 0.2.2（GB） |
|---:|---|---:|---:|---:|---:|
| 2000 | tom | 0.266000 | 0.153343 | 0.150354 | 0.1685 → 0.1575 |
| 10000 | tom | 19.193000 | 18.732730 | 18.512872 | 2.3949 → 2.1649 |

复用 GSE131907 固定 seed=21 的 800 细胞切片，按表达量选出的 2000/10000
基因各构造一次 `abs(Pearson correlation)^6` 无符号邻接矩阵；常量基因产生
的无效相关设为零，主对角线设为一。官方 WGCNA **1.74**、冻结 Fast **0.2.1**、
新版 **0.2.2** 及消融读取同一保存的邻接矩阵。本轮仅验证 unsigned TOM / min
分母，不代表整个 WGCNA 或其他 TOM 参数的性能。

新版使用有界行块处理归一化，所有线程共享临时内存预算；保留原矩阵乘法和
逐元素运算顺序。完整 TOM 输出与冻结 0.2.1 **逐元素完全一致**。相对官方 R，
两档 max-abs 分别为 `2.220446e-16` / `1.387779e-16`，RMSE 分别为
`4.707256e-19` / `1.371185e-19`，均通过既有 `max_abs < 1e-12` 标准。

两档各运行 official、baseline、fast_all、关闭归一化线程池和关闭归一化分块，
共 **10 组**，全部执行与精度检查通过。10000 基因档关闭线程池耗时
18.955245 秒、RSS 2.1913 GB；关闭归一化分块耗时 18.995963 秒、RSS
2.4332 GB。对应耗时为默认的 1.024 / 1.026 倍，不能据单次微小差异宣称稳定
并行提速；关闭分块后的更高 RSS 支持本次优化以减少临时内存为主。

每组仅测量一次，使用独立进程并顺序执行。墙钟只包括 TOM 核，排除输入读取、
邻接矩阵准备和输出保存；RSS 包含整个进程及运行时，GB 按 `10^9` 字节换算。
Mac 的 `hw.memsize=17179869184` 字节，预算为 `15032385536` 字节。
BLAS 在各测量子进程内固定为一个线程。基础提交为
`04cd95c3f44c845cfd9872c2a48ffe3fa74aae49`；新版使用其上的修改源码，正式测量
前已保存源码快照。本轮没有新增提交。

复现步骤和全部对照/消融入口见 [共享验证脚本](../benchmarks/gse131907/README.md)。
下面各节为历史结果，不与本轮秒数合并。

## Iteration 0.2.1: chunked denominator fill

### Change

Replace the remaining Python row walk that filled `min(k_i,k_j)-A`
with chunked broadcasts on `os.cpu_count()` workers
(`tom_threadpool_workers`; `WGCNAFAST_TOM_JOBS`). Extra memory is
`chunk×n`, not another full `n×n`. Never a hardcoded 8.

### Validation

- 20 tests passed.
- n=4000 unsigned/min vs frozen 0.2.0: 0.2922→0.2408 s (**1.21×**),
  max abs **0**.
- Official WGCNA 1.74 n=400: 0.2520 s vs Fast 0.0035 s (**72.8×**),
  max abs **5.55×10⁻¹⁶**.

## Iteration v2: in-place exact normalization (0.2.0)

### Amdahl/memory audit

The cubic GEMM is already optimal BLAS, so eliminating arithmetic cannot
reliably deliver another large speed factor. The 0.1.0 normalization,
however, simultaneously materialized the copied adjacency, Gram matrix,
denominator base, denominator, numerator, zero-filled output, and final TOM.
At n=4000 this produced a measured 941,980 KiB process peak.

### Exact kernel rewrite

Version 0.2.0 treats the Gram matrix as the final output and applies
subtract/absolute/divide/scale operations in place. For non-`* 2` TOM, once
the numerator is formed the private adjacency copy is no longer needed, so
each row is overwritten by the exact `min(k_i,k_j)-A_ij` or mean-denominator
formula and used for division. The caller's adjacency is never mutated.

`* 2` and suppression paths retain only the extra arrays their semantics
require. The isolated-node diagonal denominator is set to one solely for
the intermediate division and then overwritten by WGCNA's required TOM
diagonal of one; every off-diagonal denominator is at least one after
`diag(A)=1`.

### Validation

- 19 tests pass.
- Six TOM types × two denominators match frozen 0.1.0 bitwise.
- Suppression flags, signed values, NaNs, zeros, and isolated nodes are
  covered; maximum absolute error is `0`.
- Caller input, including NaNs, remains unchanged.
- Existing WGCNA 1.74 goldens remain `<1e-12`.

### Fair benchmark

Fixed seed 21, float64, 8 OpenBLAS threads:

| n=4000 unsigned/min | 0.1.0 | 0.2.0 | Result |
|---|---:|---:|---:|
| Warm median, 5 runs | 0.434233 s | 0.355093 s | 1.22× |
| Cold-process median | 1.07 s | 0.95 s | 1.13× |
| Peak RSS | 941,980 KiB | 442,368 KiB | 53.0% lower |
| Max absolute error | — | 0 | bitwise identical |

At n=6000, warm medians were 1.0132 s and 0.8906 s (1.14×). Publication
therefore relies on the substantial and reproducible 53.0% memory reduction,
not on claiming a 1.3× runtime gain.

Raw results and the frozen-v1 benchmark are under `benchmarks/`.

## Context

Phase 2 pick after scTenifoldNet-Fast 0.2.0. Historical ranking
([CellOracle与scTenifold](6c80b8fd-4cc1-4bb1-86ab-93454cc56bd4)) listed
WGCNA / hdWGCNA TOM as a high-citation `A Aᵀ` kernel still on CPU.

Reference: WGCNA 1.74 `TOMsimilarity` → `tomSimilarityFromAdj`
(CRAN `networkFunctions.c`).

## Reference algorithm

1. Force `diag(A) = 1`; replace NA with 0.
2. `k_j = ∑_i |A_ij|`.
3. `G = A Aᵀ` (`dsyrk` or internal multiply).
4. For each pair, normalize by type, e.g. unsigned
   `(G_ij − A_ij) / (min(k_i, k_j) − A_ij)`.
5. Set diagonal of TOM to 1.

The cubic product is already BLAS. The remaining defect is the
pair-wise C loop and the extra dense buffer / `.Call` / `gc()` around it.

## Algorithm change

Closed form + one NumPy GEMM + `minimum.outer` / `divide(..., where=)`.
No pair loop. Same arithmetic as 1.74, including `* 2` variants.

Sharing a different overlap (e.g. only existing edges) would be another
estimator and is not the default.

## Validation

Environment: Python 3.12, NumPy 2.4.6, WGCNA 1.74, 8 OpenBLAS threads.

`pytest -q`: 6 passed.

| TOMType | n | Max abs vs WGCNA |
|---|---:|---:|
| unsigned | 20 / 400 | `< 10⁻¹²` / `5.6×10⁻¹⁶` |
| signed | 20 | `< 10⁻¹²` |
| signed Nowick | 20 | `< 10⁻¹²` |
| unsigned 2 | 20 | `< 10⁻¹²` |
| signed 2 | 20 | `< 10⁻¹²` |

## Performance

| n | WGCNA (proc.time around `TOMsimilarity`) | Fast | Speedup |
|---|---:|---:|---:|
| 400 | 0.270 s | 0.002 s | ~135× |
| 800 warm | 0.283 s | 0.019 s | 14.7× |

The n=400 ratio includes more R wrapper overhead relative to GEMM.
n=800 is the fairer BLAS-vs-BLAS figure.

## Limitations

- Only `TOMsimilarity` (adjacency → TOM). `adjacency` / bicor / blockwise
  modules are out of scope.
- `suppressTOMForZeroAdjacencies` follows the C signed/Nowick branch.
- Exact dense TOM is still `O(n²)` storage; sparse-approximate TOM is a
  different method.
