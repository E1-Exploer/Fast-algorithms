# AUCell-Fast optimization report

## 2026-09-18：CPU 和内存优化（本轮）

本轮只修改算法实现并做小规模正确性验证。以下旧版本的性能表属于历史记录，不能代表本轮收益；大规模实验启动命令见 [实验计划.md](实验计划.md)。

### 瓶颈与改法

设细胞数为 C、基因数为 G、regulon 数为 R、最大成员数为 K、实际成员总数为 M。

1. **不等长 regulon 的填充。** 旧版把每个 regulon 都补到 K：索引和权重占 O(RK)，NumPy 每个细胞还提取 RK 个元素，Numba 也遍历填充槽。现在用成员索引、权重和起止位置保存，存储和计算按实际 M 增长；空 regulon、重复基因、原始成员顺序均保留。NumPy 用分段求和，Numba 直接遍历各自起止位置。存在少数很长 regulon 时，收益取决于 RK/M，等长时不会获得这部分减少。
2. **NumPy 临时副本和并行内存。** 旧版提取、浮点转换、相减及截断同时产生多个数组，且约 64 MiB 的预算按每个 worker 使用。现在相减、截断、加权原地进行，默认把约 64 MiB 的提取预算在所有 worker 间分配。该预算不包含输入、输出、求和结果和 Python 开销；单细胞的完整成员表超过预算时仍至少处理一行。显式 `cell_chunk` 仍由调用者决定大小。
3. **排序整图复制。** 旧版先转整图 float64，打乱列时再复制整图，最后另分配一份 ranks 恢复列序。现在只转换当前细胞块，将排序索引映射回原基因列并直接写 uint32 输出；临时工作量按共享预算分块。排序复杂度仍为 O(CG log G)，输出仍需 4CG 字节，不采用近似排序。
4. **Numba ranks 转型。** 不再把整张 uint32 排名复制为 float64；保留输入类型读取，在减法处与浮点 cutoff 运算。Numba 路径现在每次尊重 `n_jobs`，并限制在其运行时允许的线程数内，避免 `os.cpu_count()` 超过 Numba 上限时报错。

恢复面积公式、cutoff 舍入、80% 覆盖过滤和 seed 对应的列排列未改。NumPy 分段归约改变浮点加法顺序，允许极小舍入差；不宣称逐位一致。

### 已完成的简要验证

- `PYTHONPATH=AUCell-Fast/src ../work/cellchat-optimization/runtime/env/bin/python -m pytest AUCell-Fast/tests -q`：**10 passed，4 skipped**。
- 新测试用逐成员标量公式对照，覆盖不等长、空 regulon、重复索引、零权重、低覆盖过滤，以及强制小工作块下的单/多线程排序；含 ties、NaN、正负无穷和 float32 输入，检查输入未被改写。
- 新旧实现分别运行微型入口：16 cells × 100 genes、7 regulons（首个 80，其余 3 成员）；排名完全一致，AUC 最大绝对差 **2.78e-17**。
- 日志保存在 `../outputs/six-algorithm-validation/AUCell/`。进程耗时/RSS只证明入口可运行，不作为正式性能结果。

### 尚未覆盖的边界

当前环境无 ctxcore、pySCENIC、Numba，因此 4 项测试跳过：未实测 JIT 编译路径，也未重新验证官方 ctxcore。已增加 NumPy/Numba 共用的独立参考测试，装好 Numba 后会执行其分支。这里实现的是 ctxcore/pySCENIC 的公式；R AUCell 的最大面积归一化、rank cutoff 和 `normAUC` 选项需要独立对齐，不能把本次结果写成“与 R AUCell 全流程等价”。不对超出有效排名/权重输入范围的数据作新的科学等价承诺。

## Iteration 0.2.1: host-core Numba / tile pools

### Change

`aucell_thread_count()` / `AUCELLFAST_NUM_THREADS` binds Numba once
(`_NUMBA_BOUND`). NumPy tiles cells on a host-core pool. Ranking splits
cells only if `n_cells ≥ 256`. Never a hardcoded 8. Numba remains optional.

### Validation

- 10 tests passed.
- Kernel 800×1000×150×25 vs frozen 0.2.0: max abs **0** (parity on a
  2–4 ms kernel).

## 0.2.0 iteration-v2: fused exact recovery AUC

### Reference defect (unchanged estimator)

`pyscenic.aucell.aucell4r` / ctxcore `auc2d` loops regulons and cells into
`weighted_auc1d`. With 0-based ranks the 1-D step is exactly

    sum_g w_g * max(cutoff − rank_g, 0) / ((cutoff + 1) * sum w)

`cutoff = round(auc_threshold * n_genes) - 1`.

### v1 (0.1.0)

One padded gather built a dense `(n_cells, n_regulons, max_k)` float64
tensor, then `clip` + `einsum`. Algebra matches ctxcore; cost and peak
RSS scale as `O(n_cells · n_reg · max_k)` memory traffic.

### v2 algorithm change

1. **Numba fused kernel (default `backend='auto'` when Numba is present).**
   For each cell × regulon, stream gene indices and accumulate
   `w * max(cutoff − rank, 0)` in registers. Same arithmetic; no 3-D
   gather. Complexity remains `O(n_cells · Σ|regulon|)`, but memory
   traffic drops from writing/reading the full padded cube to reading
   ranks by index only.
2. **Chunked NumPy fallback (`backend='numpy'`).** Same padded algebra as
   0.1.0, tiled over cells so gather workspace stays near ~64 MiB.
   Padding weights are already 0, so the explicit pad mask multiply is
   omitted without changing results.

Equivalence: unit-weight and ctxcore golden paths give max abs `0` versus
frozen 0.1.0 and ctxcore `aucs`. Weighted float sums may differ by one
ulp across reduction orders (`< 1e-15`).

### Validation

Environment: Python 3.12, NumPy 2.4.6, Numba (ctxcore 0.2.0 stack),
`OMP_NUM_THREADS=8`, `OPENBLAS_NUM_THREADS=1`.

`pytest -q`: **9 passed** (cutoff, formula, ctxcore, overlap, ranking,
numba↔numpy variable lengths, chunk invariance, pathological cutoffs).

### Performance (this machine, seed 21, warm 3-run median)

| Size | v1 | v2 | ctxcore | v1→v2 | ctx→v2 | max abs v1/v2 |
|---|---:|---:|---:|---:|---:|---:|
| 200×400×40×15 | 0.00126 s | 0.00050 s | 0.0114 s | 2.53× | 23× | 0 |
| 500×800×80×20 | 0.00731 s | 0.00117 s | 0.0568 s | 6.26× | 49× | 0 |
| 800×1000×150×25 | 0.0246 s | 0.00232 s | 0.175 s | 10.6× | 75× | 0 |
| 2000×2000×300×40 | 0.192 s | 0.0119 s | 2.11 s | 16.2× | 178× | 0 |

Fresh-process peak RSS (2000×2000×300×40, 3 scored calls): v1 **702 MB**,
v2 **229 MB**.

End-to-end (rank + score, warm median):

| Size | v1 | v2 | v1→v2 |
|---|---:|---:|---:|
| 800×1000×150×25 | 75.9 ms | 56.0 ms | 1.36× |
| 2000×2000×300×40 | 489 ms | 310 ms | 1.58× |

Cold process (import + first Numba compile + one 800×1000×150×25 score):
~0.63–0.68 s wall. Subsequent warm calls use the Numba cache.

### Limitations

- Not a loom/CLI wrapper.
- Ranking shuffle may differ from pandas `sample`; compare AUC on a
  shared rank matrix.
- Numba is optional; without it the chunked NumPy path is used (memory
  win, smaller speed win than Numba).

## Context (0.1.0)

After verifying Arboreto-Fast 0.1.0. pySCENIC / ctxcore are installed.
MAGIC / inferCNV are not.

## Reference defect

`pyscenic.aucell.aucell4r` loops regulons. Each call hits
`ctxcore.recovery.auc2d`, a Python loop over cells into
`weighted_auc1d` (sort + cumsum of hits below the cutoff).

The weighted recovery AUC with 0-based ranks is exactly

    sum_g w_g * max(cutoff − rank_g, 0) / ((cutoff + 1) * sum w)

`cutoff = round(auc_threshold * n_genes) - 1`.

## Algorithm change (0.1.0)

Gather `ranks[:, genes]` for every regulon (padded), clip
`cutoff - rank`, multiply by weights, sum. No per-cell sort.

## Validation (0.1.0)

ctxcore / pySCENIC on this machine. `pytest`: 6 passed.

| Pair | Max abs |
|---|---:|
| cutoff vs ctxcore | `0` |
| AUC vs ctxcore `aucs` | `0` |

## Performance (0.1.0)

Warmed ctxcore (numba already compiled):

| Size | Batched | ctxcore loop | Speedup |
|---|---:|---:|---:|
| 200 × 400 × 40 × 15 | 0.0017 s | 0.012 s | **7.1×** |
| 500 × 800 × 80 × 20 | 0.011 s | 0.062 s | **5.7×** |
| 800 × 1000 × 150 × 25 | 0.030 s | 0.186 s | **6.2×** |

## Limitations (0.1.0)

Not a loom/CLI wrapper. Ranking shuffle may differ from pandas
`sample`; pass a shared rank matrix to compare AUCs.
