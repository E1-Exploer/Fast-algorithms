# CellChat-Fast optimization report

## 0.3.2：减少表达汇总与基因解析开销（2026-09-17）

本轮只修改 CellChat-Fast 的通信概率相关计算。官方 R 包源码保持不变。
0.3.1 在修改前保留了完整源码快照，所有版本按同一验证步骤比较。

### 实现

- 先解析本次配体、受体、复合物和辅助因子实际引用的基因，只对这些基因
  做观测及 100 次置换的分组汇总。所有版本的归一化与缩放在此之前统一完成，
  没有重新按筛选后的小矩阵缩放。
- 分位数只在本函数拥有的临时数组上原位计算，避免再次复制；按基因及
  置换分块。用户输入保持不变，包括只读和非连续数组。
- 所有线程共享默认 128 MiB 的取数/分位数工作预算，并直接写入预先分配的
  不重叠结果区。该预算不含输入、完整汇总/配体受体数组、概率计算及运行时，
  不是进程 RSS 的硬上限。
- 基因名称和复合物组成只解析一次。相同复合物和辅助因子在一次置换内
  复用计算，跨置换不复用数值；亚基计算顺序和重复亚基语义不变。
- 配体、受体及辅助因子的置换结果直接填入一次分配的数组，避免列表
  暂存后再复制拼接；用完基因置换汇总后及时释放引用。

R 的随机排列序列、triMean 定义、Hill 公式和严格大于的 p 值比较均未改变。
没有降低数值精度、减少置换次数或改变候选配体–受体集合。

### 验证方式

- 使用本地 GSE131907 原始 UMI 文件（642624916 字节）。文件实测为
  29634 × 208506 的整数列 data.frame；按列流式读取，避免全表展开。
- seed=21 一次抽取 800 个细胞，按这些细胞的原始表达均值选 2000/10000
  个基因。两档共用一次计算并保存的九群 Louvain 标签。
- 统一保存 NPZ 和 RDS；二者双精度数值逐值核对。所有版本共用归一化、
  CellChatDB.human 交集及候选顺序。两档分别 32 和 430 对配体–受体。
- 官方 CellChat 2.2.0.9001、旧版 0.3.1、新版 0.3.2 和四项消融顺序运行。
  全部 100 次置换，算法种子为 1，与抽样种子 21 分开记录。
- 耗时只计通信概率入口；RSS 是新子进程的整体峰值，含依赖和载入的数据。
  官方采用默认单 worker，新旧 Fast 使用相同的线程设置。与旧版的比较
  用于衡量本轮改动的收益，官方对照还包含语言及运行方式差异。
- 完整概率、p 值逐元素比较 max-abs 和 RMSE，不以总和代替。
  每档每组各运行一次；细小时间差不能视为稳定趋势。
- 完整 Python/R 回归测试：**30 passed in 7.86s，零跳过**。
  合成回归仅检查边界，不作为主性能证据。

正式实验产物保存在执行验证的本机工作区 `outputs/cellchat-validation/`，
不随源码上传；关键测量结果见下表。
完整参数与复验方法见 `benchmarks/gse131907/README.md`。
本轮验证时使用源码归档，没有 Git 仓库；当时结果的 commit 为 null，保留版本及来源路径。

### 本轮真实数据结果

Mac，`hw.memsize=17179869184` 字节。每组单次测量，GB 按 10⁹ 字节计。

| 基因 × 细胞 | LR 数 | 官方 R 耗时 | 0.3.1 耗时 | 0.3.2 耗时 | 相对旧版加速 | 旧版 → 新版峰值 RSS |
|---|---:|---:|---:|---:|---:|---:|
| 2000 × 800 | 32 | 29.753 s | 2.756 s | 0.191 s | 14.44× | 0.955 → 0.080 GB |
| 10000 × 800 | 430 | 273.663 s | 136.872 s | 0.314 s | 435.71× | 1.223 → 0.337 GB |

两档进程峰值内存分别下降 **91.6%** 和 **72.5%**。实际需要汇总的基因分别为
35 和 364；配体–受体候选数保持 32 和 430 不变。收益来自减少无用汇总和
反复解析，以及减少复制。旧实现的辅助因子路径会逐个候选、逐次置换重建
整个基因字典，即使某个候选的辅助因子为空也会重复。这使本例大档的旧版
开销增长特别明显。不能将此处 435.71× 外推为全部数据集、全部 CellChat
流程的固定加速倍数。

14 组实验全部正常结束，无 OOM 或超时。所有新版和消融结果对旧版的
完整 Prob/Pval 数组，max-abs 与 RMSE **均为 0**。对官方 R，所有 Python
版本 Prob 最大绝对差为 **1.3877787807814457e-17**，两档 RMSE 分别为
8.223714088247277e-19、2.3789244151268143e-19；Pval 的两项误差均为 **0**。

10000 基因档的单项消融如下。倍数为本行耗时 / fast_all 耗时；小于 1
表示本次测得更快，保留该结果而不修改标准。全部仍与旧版逐值一致。

| 设置 | 耗时（s） | 相对 fast_all 耗时 | 峰值 RSS（GB） |
|---|---:|---:|---:|
| 全部开启 | 0.314 | 1.000× | 0.337 |
| 关闭分块 | 0.290 | 0.922× | 0.482 |
| 关闭分组汇总并行 | 0.436 | 1.388× | 0.321 |
| 关闭必要基因筛选 | 1.527 | 4.862× | 0.485 |
| 恢复分位数额外复制 | 0.326 | 1.037× | 0.344 |

关闭分块本次快约 0.024 秒，但内存从 0.337 GB 增至 0.482 GB；保留默认
分块以控制内存。关闭基因筛选后耗时约为 4.86 倍，说明该优化有直接收益。
其它细小时间差需要重复测量才可判断稳定性。本轮不涉及超大细胞数或空间
数据的性能结论，也不计数据准备、候选发现、可视化等完整分析流程的耗时。

## 历史记录（不作为本轮 Mac 结果）

## Iteration v2: memory-bounded bootstrap reduction (0.3.0)

### Amdahl and memory audit

The 0.2.0 implementation removed the R closure loop but materialized both
the product and Hill probability tensors with shape
`(n_boot, n_lr, n_cluster, n_cluster)`. At 100 bootstraps, 500 LR pairs,
and 20 clusters, one float64 cube is 152.6 MiB and NumPy needs several
simultaneous cube-sized temporaries. The measured process peak was
683,948 KiB. This was the dominant memory term in both the probability
kernel and the complete cluster-summary pipeline.

### Mathematical/kernel rewrite

CellChat's p-value for each LR/cluster pair depends only on the sufficient
integer count

`count = sum_b 1[P_boot(b) - P_observed > 0]`.

Bootstrap slices are independent, so 0.3.0 partitions the bootstrap axis
into cache-sized tiles, computes Hill/P2/P3/P4/spatial factors for one
tile, and immediately accumulates its integer count. Associativity of
integer addition makes this the same estimator; no probability reduction
is reordered. The default targets about one million float64 elements
(~8 MiB) per tile, while `boot_batch_size` permits explicit control.

### Validation

- 11 tests pass, including existing local CellChat 2.2.0.9001 goldens.
- Randomized frozen-0.2.0 comparison over multiple tile sizes: maximum
  absolute probability and p-value error `0`.
- Chunk sizes 1, 2, 7, full bootstrap count, and over-sized chunks agree
  exactly.
- Agonist, antagonist, population, and spatial factors are chunk-invariant.
- Zero observations preserve `Pval[Prob == 0] = 1`; invalid shapes and
  non-positive batch sizes are rejected.

### Fair benchmark

Fixed seed 21; float64; same arrays in one process; median of seven warm
runs. The numbers below were measured with `OMP_NUM_THREADS=8` and BLAS
threads 1 on the Linux GPU box; the gift-pack runner no longer pins to 8
and instead uses this host’s logical core count (`nproc` /
`os.cpu_count()`):

| Workload | 0.2.0 full cube | 0.3.0 tiled | Result |
|---|---:|---:|---:|
| 100 boot × 500 LR × 20 clusters | 0.198986 s | 0.109564 s | 1.82× |
| Peak RSS, separate cold process | 683,948 KiB | 98,004 KiB | 85.7% lower |
| Cold wall-clock median, including import | 0.44 s | 0.37 s | 1.19× |
| Max absolute output error | — | 0 | exact |

For an end-to-end 1000-gene × 1000-cell × 20-cluster, 500-LR,
100-bootstrap run (including cluster triMeans), cold wall-clock medians
were 4.06 s and 3.99 s. That pipeline is cluster-summary bound, but its
peak RSS still fell from 687,760 KiB to 103,336 KiB (85.0%). Publication
therefore passes the significant-memory-reduction criterion independently
of the small full-pipeline timing change.

Reproduce with `benchmarks/bench_iteration_v2.py`; raw results are in
`benchmarks/iteration_v2_results.txt`.

## Context

Phase 2 after CellChat-Fast 0.1.0. Local CellChat is 2.2.0.9001.
MAGIC and inferCNV are not installed; this release extends the
already-installed CellChat path instead of adding those packages.

## Reference defect

`computeCommunProb` (2.2.0.9001):

1. Bootstrap cluster means (already batched).
2. Per L–R pair, `sapply` over `nboot` that rebuilds ligand/receptor
   means (including complexes), Hill `P1`, agonist/antagonist outer
   products, population size, and `P.spatial`.
3. `computeRegionDistance` is a sample × cluster-i × cluster-j loop
   with Annoy `queryKNN(..., k=1)`.

Step 2 is `O(nLR · nboot)` R closures. The arithmetic is outer
products and a Hill function. Step 3 is exact 1-NN plus a 10%
trimmed mean.

## Algorithm change

Assemble L/R (and optional agonist/antagonist) as `(n_lr, n_c)` and
boots as `(n_boot, n_lr, n_c)`, then

    P_obs  = hill(L[:,:,None] * R[:,None,:]) * outer(ago) * outer(ant) * outer(pop) * P.spatial
    P_boot = same broadcast on the boot tensors
    p      = mean(P_boot − P_obs > 0, axis=0)

Complexes use `exp(mean(log(subunits)))` per cluster. Coreceptors
are `prod(1+x)` over cofactor genes. Spatial kernel matches

    d ← d * scale.distance;  diag ← NaN;  P ← 1/d;  P[NA]←0;  diag(P)←max(P)

Region distance replaces Annoy 1-NN with pairwise `min` (same
estimator when Annoy does not approximate).

## Validation

CellChat 2.2.0.9001, NumPy 2.4.6. `pytest`: **8 passed**.

| Pair | Max abs |
|---|---:|
| Hill | `< 10⁻¹²` |
| triMean | `< 10⁻¹⁰` |
| Prob vs R `crossprod` loop | `< 10⁻¹²` |
| Pval vs that loop | `0` |
| `computeExpr_LR` complexes | `< 10⁻¹²` |
| coreceptor / agonist / antagonist | `< 10⁻¹²` |
| `P.spatial` + P1–P4 compose | `< 10⁻¹²` |
| region-distance trimmed mean vs R `mean(, trim=0.1)` | `< 10⁻¹²` |

## Performance

| Workload | Fast | Baseline | Speedup |
|---|---:|---:|---:|
| 80 LR × 8 clusters `computeExpr_LR` + Hill | 0.0015 s | CellChat R 0.041 s | **27×** |
| 80 × 8 compose P1–P4+spatial | 0.0001 s | Python pair loop 0.0008 s | 5.8× |
| 200 × 10 compose | 0.0004 s | 0.0021 s | 4.9× |
| 80 × 8 × 100 boot simple Hill (0.1.0) | 0.007 s | Python loop 0.045 s | 6.4× |

## Limitations

Not an S4 drop-in. Annoy 1-NN
can differ from exact 1-NN on large noisy clouds; the 1-NN
trimmed-mean estimator matches R `mean(, trim=0.1)`. Contact-dependent
L–R pairs need the caller to pass `spatial * adj_contact`.
