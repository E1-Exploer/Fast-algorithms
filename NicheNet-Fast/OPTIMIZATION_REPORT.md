# NicheNet-Fast optimization report

## 2026-09-18：CPU 和内存优化（本轮）

本轮只做实现优化与小规模验证；以下历史性能数字未在本轮重跑。大规模任务、真实 prior 和官方 nichenetr 对照均列入 [实验计划.md](实验计划.md)。

### 计算与内存分析

设背景基因数 G、配体数 L、细胞数 C、PPR 节点数 N、种子数 S。

- **单 geneset 重复排序。** 旧版 AUROC 平均秩与 AUPR 分别排序同一份 prior。现在每个配体块只作一次稳定降序排序，用同分组的末端累计阳性数同时得到平均秩和 PR 曲线。各组紧凑存为一维向量，取消完整 ranks 矩阵及按最大阈值数填充的 PR 数组。排序仍为 O(LG log G)，排序次数从两次减为一次。块宽和 worker 数共同受约 64 MiB 工作预算约束，每个 worker 有足够配体时才并行；最小单位仍是一列，预算不是进程 RSS 的硬上限。
- **单细胞三维提取。** 旧版产生 cells × genes × ligands 的标签及累计数组；0.2.1 的预算还随核数增长。现在沿每个配体顺序读取一批细胞，只有二维 cells × genes 临时数组，累计和原地写入；总预算由所有 worker 共享，不再按核数扩张。排序、平均秩和同分末端仍在全部细胞间复用。实际遍历复杂度仍是 O(CGL)，主要减少中间读写和内存压力，CPU 收益须按 ties 程度、细胞数和线程数实验确认。
- **PR 面积归约。** 将 recall 的差改写为累计阳性数的差，求完面积后只除一次阳性总数，省去 recall 矩阵和两次首行拼接；保持 ROCR 的同分阈值合并及起点 `(0, 1)`。显式 `aupr_ties=False` 仍保留稳定打散 ties 的既有含义。
- **Pearson。** geneset 在配体块内中心化；单细胞按细胞块中心化，平方范数用直接归约，避免另建同尺寸平方矩阵。保留中心化计算，避免用平方和相减造成大偏移数据的精度损失。
- **PPR。** 每次稀疏乘法产生下一轮结果后原地缩放和累加，重复使用一个 N × S 工作数组作重启项及收敛差。无 dangling 节点时跳过其归约。转移矩阵、个性化重启、迭代阈值和停止条件未变；减少的是多个 N × S 表达式临时数组，而不是近似迭代。

### 已完成的简要验证

- `../work/cellchat-optimization/runtime/env/bin/python -m pytest NicheNet-Fast/tests/test_cpu.py -q`：**13 passed**。
- AUROC 对照 SciPy 平均秩公式；AUPR 对照逐配体、逐阈值独立积分；Pearson 对照 `np.corrcoef`。覆盖 1/7/70 配体、ties/不合并 ties、常量配体、全零/全一细胞、小工作预算和多线程分块。
- PPR 在 17 节点/4 seeds 下对照独立稠密线性方程求解，覆盖 damping=0/0.5/0.9、有/无 dangling，并检查概率和与输入不变。
- 新旧独立进程微型运行：300 genes × 40 ligands，12 cells；AUROC 完全一致，AUPR/校正 AUPR 最大绝对差 **2.78e-17**，Pearson 最大 **6.94e-16**。PPR 100 节点 × 8 seeds 结果逐位一致。
- 日志在 `../outputs/six-algorithm-validation/NicheNet/`。小规模耗时不作为正式加速比，RSS 包含载入数据和运行库；没有运行大规模实验。

### 尚未覆盖

本地缺少真实 ligand-target prior，未执行官方 nichenetr/ROCR、R wrapper 或 igraph prpack 对照；不能把合成矩阵结果说成真实 prior 的科学验证。新入口必须明确选择 `--input` / `--adjacency` 或 `--synthetic`，缺失真实数据不会悄悄退回随机矩阵。GPU 未运行且不在本轮 CPU 优化承诺内。共享 AUPR helper 在 GPU 精确路径也会使用，其数学行为由 CPU 单测覆盖，但不等于 CUDA 集成验证。全流程与科学排序影响需按实验计划补验。

## Iteration v2.1: host-core ligand chunks (0.2.1)

### Amdahl/scientific audit

On the geneset path (primary working point: 1,226 ligands × 200-gene set ×
8,000 background), 0.2.0 spent ~1 s in `scipy.stats.rankdata(..., axis=0)`
and ~0.9 s in a Python per-ligand `_aupr_one` loop. Pearson GEMM was 0.05 s.
A fully vectorized AUPR over all 1,226 columns was *slower* than the loop
(padded trapz of unique scores ≈ the no-tie path). Threading the *Python*
AUPR loop did not help: short NumPy calls reacquired the GIL.

`scipy.rankdata` on a ligand slab *does* release the GIL for a long C call,
so column chunks scale. The AUPR win is the same idea: each worker runs one
batched `argsort` + padded ROCR trapz on its slab.

Single-cell 0.2.0 already reused one ligand order, but the 8 MiB gather cap
forced `batch_size=1` at 4000 genes × 200 ligands (200 gathers). The budget
now scales with `os.cpu_count()`.

### Validation (live vs frozen 0.2.0)

v2 prior slice, seed 21, 8,000 genes × 1,226 ligands × 200 positives,
Python 3.12, 16 logical cores, `OMP_NUM_THREADS=os.cpu_count()`:

| 配体活性 geneset | 0.2.0 | 0.2.1 | Result |
|---|---:|---:|---:|
| Warm median, 3 runs | 1.713 s | 0.622 s | **2.76×** |
| AUROC / Pearson max abs | — | `0` | bit match |
| AUPR max abs | — | `3.47×10⁻¹⁷` | documented tiny |

| 单细胞 4000×200×200 | 0.2.0 | 0.2.1 | Result |
|---|---:|---:|---:|
| Warm median, 3 runs | 3.175 s | 2.879 s | **1.10×** |
| AUROC / Pearson max abs | — | `0` | bit match |
| AUPR max abs | — | `4.86×10⁻¹⁷` | documented tiny |

Workers are `min(os.cpu_count(), n_ligands)` and never a hardcoded 8.
Small matrices (`< 8` ligands for ranks, `< 32` for AUPR) keep the 0.2.0
serial loop so existing testthat cases stay on the bit-identical path.

### Fair benchmark notes

The 0.2.0 README geneset number (5.04 s CPU) was an earlier machine pass
that included R/reticulate overhead on a different gene subset. This
iteration compares **old Fast vs new Fast live** on the same v2 slice.

Official nichenetr 2.2.1.1 on the **same** v2 slice (live this pass):
**70.978 s**. New Fast 0.622 s → official-vs-Fast **114×**.
See `benchmarks/iteration_v021_results.txt`.

## Iteration v2: shared-order exact single-cell scoring (0.2.0)

### Amdahl/scientific audit

The 0.1.0 CPU single-cell path reused ligand ranks for AUROC, but called
the AUPR routine once per cell. That routine stable-sorted every ligand
column again, so a 200-cell workload repeated the same `O(g log g)` sort
200 times. It also used stable tie breaking rather than ROCR threshold
collapse, causing the documented ~9e-5 AUPR drift on real priors.

### Mathematical/kernel rewrite

Version 0.2.0 performs one descending stable sort per ligand. The sorted
scores provide two reusable sufficient structures:

- average ordinal ranks for Wilcoxon AUROC;
- end indices of equal-score runs for ROCR's tied-threshold PR curve.

For each cache-sized cell batch, binary labels are gathered through this
shared order and cumulative true positives are computed once. AUROC uses
the shared average ranks; AUPR samples cumulative counts only at tied-run
ends and integrates the same `(recall, precision)` points as the geneset
scorer. The default working target is one million elements (~8 MiB), so
the optimization also lowers measured peak RSS.

### Validation

- R testthat suite passes with tied and degenerate-cell additions.
- Random no-tie 4000×200×200 comparison to frozen 0.1.0:
  AUROC/Pearson max absolute error `0`; AUPR `<4.9e-17`.
- Rounded tied matrix versus exact `_aupr_cols` geneset path:
  AUPR max absolute error `<2.8e-17`.
- Zero-positive and all-positive cells preserve NaN AUROC behavior;
  zero-positive AUPR is NaN.
- Exact tie collapse is the default for CPU and GPU. The old stable
  tie-breaking behavior is available only via explicit `aupr_ties=False`.

### Fair benchmark

Python 3.12, fixed seed 21, float64, one BLAS thread:

| 4000 genes × 200 ligands × 200 cells | 0.1.0 | 0.2.0 | Result |
|---|---:|---:|---:|
| Warm median, 3 runs | 14.8692 s | 2.6810 s | 5.55× |
| Cold-process median | 15.42 s | 3.55 s | 4.34× |
| Peak RSS | 184,520 KiB | 169,776 KiB | 8.0% lower |
| No-tie max output error | — | `<4.9e-17` | numerical equivalent |

GPU on the same workload is 2.751 s with exact tie collapse. The explicit
`aupr_ties=False` path is 0.0314 s, but an artificial heavily tied workload
showed AUPR deviation up to 0.0254, so it is not the default and must not be
reported as exact.

Raw timings and a frozen-v1 implementation are in `benchmarks/`.

## Scope

Exact-equivalent acceleration of nichenetr 2.2.x ligand-activity scoring
and batched personalized PageRank. Multi-ligand random forest
(`single = FALSE`) is not reimplemented.

## Algorithm / implementation changes

nichenetr scores one ligand at a time through ROCR + `caTools::trapz` +
`cor.test` + `limma::wilcoxGST`. Single-cell mode repeats that per cell.

NicheNet-Fast:

- column-batched Wilcoxon AUROC (average ranks) and Pearson (one GEMM);
- trapezoidal AUPR with ROCR tie-collapse on the geneset path;
- single-cell: rank the ligand–target matrix once, then `Y %*% ranks`;
- optional PyTorch FP64 GPU;
- personalized PageRank as a batched power iteration.

These are batched / data-layout rewrites of the same estimators, not a
new communication model.

## Validation (nichenetr 2.2.1.1, RTX 4090)

| Task | nichenetr | CPU | GPU | Max error |
|---|---:|---:|---:|---|
| Ligand activity, 1,226 × 200 genes | 89.8 s | 5.04 s (18×) | 2.84 s (32×) | AUROC/AUPR/Pearson `< 2×10⁻¹⁵` |
| Single-cell, 1,000 × 200 ligands | ~2.3 h (extrapolated) | 61.8 s | 0.28 s | AUROC/Pearson `10⁻¹⁵`; AUPR ~`9×10⁻⁵` (no tie-collapse on cell path) |
| PPR, 800 nodes × 40 seeds vs igraph prpack | — | — | — | rel. `2.2×10⁻¹¹`, Pearson = 1 |
| PPR, 15,000 × 400 seeds | — | 3.60 s | 0.075 s (48×) | — |

Numbers are from the 2026-08-27 release notes / README on this machine.
This packaging pass did not re-run those wall-clock jobs.
