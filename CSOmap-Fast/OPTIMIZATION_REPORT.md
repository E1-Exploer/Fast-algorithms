# CSOmap-Fast optimization report

## 2026-09-18：CPU 梯度分批与邻域统计（仅简要验证）

### 分析与实现

已有 fused 对称 df=1 路径消除了距离/Q 的 N×N 临时矩阵，但可重复模式仍为
每个 64 行块保存 N×D 梯度：内存为 `ceil(N/64)*N*D*8` 字节，仍随 N² 增长。
旧的连续静态分派还会让三角遍历开头的线程承担较多配对。

本轮只在 fused 可重复路径保留最多 `4*线程数` 个块，完成一批就按原顺序加到
输出梯度。每块的配对顺序和全局求和顺序保持不变；块按循环顺序分给线程。
临时梯度变为 O(T*N*D)，T 是线程数。N=10000、D=3 时，旧的梯度数组约
37.68 MB，新版单线程约 0.96 MB、8 线程约 7.68 MB（数组大小推算，非 RSS 实测）。
输入亲和矩阵仍约 800 MB；不能称总算法线性内存。多批次会增加线程调度次数，
是否影响短迭代或小 N 的速度须按实验计划测量。fast、非对称、其他 df 的核心计算未改变。

邻域统计的两个距离遍历中，旧实现每块重复计算所有坐标的平方和及转置，
逐类型扫描命中邻居，并为每个类型对重扫全部连接。现在共享坐标统计和转置，
用一次计数归类邻居，并按类型对一次分组边索引。保持详细连接的原有行优先顺序、
同类型只保留一个方向和 p/q 值公式；补齐单类型的空跨类型组合。
密集重复坐标可能一次产生超过缓冲容量的连接，增长时直接覆盖所需容量，避免连续隐式扩容。

距离计算仍是 O(N²D)，临时距离块为 O(block_size*N)；边分组减少了逐类型对
反复 O(E) 的扫描，但详细输出仍需 O(E) 存储，最坏 E≈N²。不保留详细连接时不分配边列表。

### 本轮简验与既有问题

- 本机 R 4.4.3/clang/OpenMP 编译成功；旧、新安装到独立库。
- 新增 `tests/significance.R`：独立稠密距离/计数参考，3 个分块大小、单类型、
  重复坐标/全相同坐标、详细连接开关及顺序均通过。
- 新增 `tests/streaming.R`：577 细胞/3 次迭代覆盖多批次，buffered/fused 的
  Y/uY/gains 一致；1/2/3 线程一致；80 细胞/50 次迭代 fused 的 costs 也跨线程一致。
- 本轮修改前与修改后独立进程、共享初始坐标，在 577 细胞/3 次迭代的
  Y/uY/gains/costs 全部完全相同。实验脚本的优化与邻域统计入口均以小输入跑通。
- **既有 `tests/regression.R` 并未全通过**：本机旧版、新版都在 buffered/fused costs
  `identical` 断言失败，80 细胞/50 次迭代最大差 1.38777878078145e-17；Y/uY/gains
  完全相同。这个历史浮点末位差异没有通过放宽断言掩盖，完整测试和正式实验应继续记录。

以上不构成大规模性能结论；CPU/内存/线程/邻域实验启动方式见
[实验计划.md](实验计划.md)。下文历史速度和内存结果未在本轮重跑。


## Iteration v2: fused exact CPU pair kernel (1.4.0)

### Amdahl/memory audit

The 1.3.0 symmetric CPU path computes pair distances into a dense
`N x N` buffer, converts that buffer to Q, then reads Q again for gradient
updates. This buffer is the dominant kernel scratch and creates multiple
full-memory passes per iteration. The dense input affinity P is required by
exact CSOmap and is not changed.

### Exact rewrite

For symmetric `df=1`, each pair has
`q_ij = 1 / (1 + ||y_i - y_j||^2)`. Version 1.4.0 uses:

1. a streaming unordered-pair pass to compute the same `sum_Q`;
2. a second streaming pass that recomputes the identical `q_ij` and
   immediately accumulates `(P_ij - q_ij/sum_Q) q_ij (y_i-y_j)`.

The second distance evaluation trades a few arithmetic operations for
eliminating all `N x N` distance/Q traffic. Fixed row chunks, ordered sums,
pair traversal, and endpoint gradient updates are preserved. The same
rewrite is used for periodic objective evaluation. General `df`, asymmetric
affinities, and CUDA retain their prior implementations.

### Validation

- Buffered and fused Y, costs, velocity, and gains are bitwise identical
  in reproducible mode.
- Fused output is identical across 1 and 2 threads in reproducible mode.
- Fast-mode buffered/fused output at 3000 cells / 20 iterations is also
  bitwise identical.
- Random symmetric tests at 2000 and 3000 cells have max absolute Y/cost
  error `0`.
- Asymmetric affinity and `df=2` select the unchanged general fallback.
- Tiny N=2/N=5 and uniform/tied affinities remain finite and bitwise match.

### Fair benchmark

Eight OpenMP threads, one BLAS thread, CPU, `df=1`, reproducible mode:

| Workload | 1.3.0 buffered | 1.4.0 fused | Result |
|---|---:|---:|---:|
| 6000 cells × 50 iterations, warm median of 3 | 3.414 s | 2.445 s | 1.40× |
| Cold process median | 2.30 s | 1.80 s | 1.28× |
| Peak process RSS | 653,088 KiB | 372,632 KiB | 42.9% lower |
| Approx. kernel scratch | 287.6 MiB | 12.9 MiB | 95.5% lower |
| Max absolute Y/cost error | — | 0 | bitwise identical |

At smaller random-affinity workloads, speedup is 1.04× (2000) and 1.17×
(3000), as expected before memory traffic dominates. Independent 6000-cell
20-iteration repeats gave 1.33× and 1.40×. The 50-iteration result
meets the 1.3× criterion, and the independently measured 42.9% process-RSS
reduction also meets the significant-memory criterion.

Reproduction script and raw timings are under `benchmarks/`.

## Scope

Exact-equivalent CPU/OpenMP and optional CUDA FP64 optimization of
CSOmapR exact 3D t-SNE and affinity. Not a new spatial-inference model.
R package name remains `CSOmapR`.

## Algorithm / implementation changes

- OpenMP exact t-SNE (`fast` / `reproducible` reductions).
- Symmetric `df=1` pair kernel: each unordered pair once; one `N × N`
  buffer instead of three (~1.43 GiB → ~0.48 GiB at 8k cells).
- Optional CUDA FP64 exact t-SNE (`-fmad=false`, no fast-math).
- Parallel affinity denoise and blocked exact significance.

The symmetric-kernel rewrite is a data-structure / complexity change,
not only threading.

## Validation (RTX 4090 vs 16-thread CPU, 8,000 cells)

| Backend | 50 iters | 800 iters | vs original 1-thread |
|---|---:|---:|---:|
| Original CSOmapR (1 thread) | 147.8 s | ~39 min | 1× |
| CSOmap-Fast CPU (16 threads) | 4.05 s | 59 s | ~36× |
| CSOmap-Fast GPU | 0.94 s | 14.3 s | ~102× (t-SNE stage) |

GPU vs CPU golden (same seed, 8k / 800 iters): Procrustes SSR `1.8×10⁻⁴`,
kNN@15 overlap 0.94, coordinate correlation 0.9999.
CPU v1.2 vs prior exact CPU: Procrustes RMSD `8.3×10⁻¹⁵`; connection and
q-value matrices identical.

Numbers are from NEWS.md / README on this machine (2026-08-26/27).
This packaging pass did not re-run the 8k-cell jobs.
