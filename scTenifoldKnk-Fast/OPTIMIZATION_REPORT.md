# scTenifoldKnk-Fast optimization report

## 2026-09-18：本轮 CPU 与内存优化（仅短验证）

本轮只修改 Knk 包。`pcNet`、CP 分解、Box–Cox / `dRegulation` 的计算由当前
`scTenifoldNet-Fast` 提供，未修改、未重新计作 Knk 成果。下文旧版 0.2.x 的性能
表是历史结果，不能用来代表本轮提速；本轮没有运行大规模计时实验。

### 瓶颈与改动

1. **多 KO 的 WT 统计复用。** 旧实现已复用 WT 网络，但每次 KO 的流形准备仍
   重新扫描 WT、KO，进行求和、对称性检查和名称对齐。现在每个批次只准备一次
   WT 列和、总和、对称性与名称位置。KO 清空第 `i` 行，因此
   `colsum(KO) = colsum(WT) - WT[i,:]`，`sum(KO) = sum(WT) - sum(WT[i,:])`。
   这部分每个 KO 的准备工作从 O(n²) 降为 O(n)。矩阵乘法仍为 O(n²)，没有
   声称改变整个流形的复杂度。
2. **流形少复制大矩阵。** 批量单行 KO 直接使用已有 WT/KO；一般接口的完整同序
   名称走本包的同序免复制分支，重排或取交集仍正确取子矩阵。这个小辅助函数
   保留在 Knk 内，以兼容最低支持的 Net 0.3.1。原 Knk
   每个活跃 KO 额外复制 WT、KO 共 `16 n²` 字节，现同序连续输入省去这两份。
   5000 基因时这一项理论上约 400 MB / 活跃 KO，不是实测 RSS。通用接口中
   `y` 名称集合从在每个基因内重建改成构造一次，名称匹配由 O(n²) 降为 O(n)。
3. **避免平移矩阵与重复访问。** 使用 `sum(X + 1) = sum(X) + n²` 计算连接权重，
   同一次求解结果信息直接复用该权重；不构造 `X+1` / `Y+1` 临时矩阵。
   单行 KO 的乘法用 `WT @ v` 后将第 `i` 项置零，保持与 `KO @ v` 相同的算子，
   两个乘法读取同一 WT，有利于缓存复用。完整 KO 仍按原接口保留在结果中。
4. **CPM、方向筛选与抽样减少临时内存。** CPM 保留原先先除后乘的顺序，乘法写回
   新输出；`strict_direction` 按 128 行处理，保持原先比较规则、平局和混合运算。
   全部基因表达时 pcNet 直接使用抽样矩阵，省掉每个并行任务的布尔切片副本。
5. **结束后释放中间结果。** `networks=` 重放不再计算无用 CPM，也不为输入计数
   提前强制生成浮点副本。QC/归一化中间结果在进入 CP 前释放；未要求
   `keep_networks` 时，构建出的网络列表在进入 KO 评分前释放。

### 简要验证

运行 Python 3.12.14、NumPy 2.5.3、SciPy 1.18.1，CPU 线程设为 1：

```bash
cd /Users/xiehongjie/Documents/Cell/Fast-algorithms
PYTHONPATH=scTenifoldKnk-Fast/src:scTenifoldNet-Fast/src \
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
RSCRIPT=/Users/xiehongjie/Documents/Cell/work/cellchat-optimization/runtime/env/bin/Rscript \
R_LIBS_USER=/Users/xiehongjie/Documents/Cell/work/multi-algorithm-optimization/Rlib \
../work/cellchat-optimization/runtime/env/bin/python -m pytest -q scTenifoldKnk-Fast/tests
```

- **23 passed、2 skipped**：包括现有单/多 KO、串行/并行回归，独立构造稠密
  Laplacian 验证单行 KO 算子，名称重排、263 基因跨块方向筛选、非连续输入、
  输入不被修改、固定网络绕过 CPM。CPM 与方向筛选对旧公式逐元素完全相等。
- 另用独立进程加载最低支持的 Net **0.3.1**，确认 Knk 可导入、同序切片共用
  输入存储、重排切片数值正确；没有依赖新版 Net 才提供的辅助函数。
- 官方测试改用已有的可移植 R 发现逻辑。scTenifoldNet 1.4 的 CPM / 固定抽样
  pcNet 两项已执行；本环境缺 scTenifoldKnk 1.1，另两项如实跳过。
- 实验入口仅在 **24 基因、30 细胞、2 KO** 上做启动和正确性检查。冻结旧 Knk
  与新 Knk 使用同一当前 Net：WT/KO 最大绝对误差 0，符号对齐流形
  `4.71e-13`、distance `5.95e-14`、Z `1.99e-9`，Box–Cox 网格选择相同。
- 同一 24 基因 WT 的 2 个 KO 与官方 scTenifoldNet 1.4 下游比较：符号对齐
  流形最大误差 `4.43e-11`、按基因对齐 distance 最大误差 `4.01e-13`。
  这是固定 WT 的流形/差异调控验证，不是官方 scTenifoldKnk 完整流程验证。
- 新增 Python / R 实验入口已做上述短启动检查。短进程的时间和 RSS 未用于
  提速结论；大规模实验、并发扫描和真实数据测试见 [实验计划.md](实验计划.md)。

日志与短例原始输出保存在仓库同级目录
`outputs/six-algorithm-validation/scTenifoldKnk/`，其中 `pytest.log`、
`net031-compatibility.log` 和 `smoke-summary.json` 分别记录测试、最低依赖与
旧新/官方下游对照。短例旧 Knk 使用早期冻结目录，但已逐文件确认其源码与本轮
`work/six-algorithm-optimization/baseline` 完全相同；后续实验统一使用本轮目录。

### 保留的边界

- 列和减去 KO 行、先求和再加常数与旧求和方式在浮点舍入上可能有微小差别；
  不承诺流形逐位相等。此次没有改求解容差、维数、特征值筛选或分数定义。
- **非对称流形的复特征向量相位问题仍在。** 官方 / Net 都取特征向量实部。
  复特征对的相位依赖求解器和初始向量，仅翻转正负号不足以比较；很小的算子
  舍入也可能产生不同的实部和 Z。重复或接近的特征值还可能旋转基。实谱短例的
  通过不能推广到任意有向网络。大型计划要求单独记录此类分歧，不据此放宽标准。
- `sc_tenifold_knk_many` 仍返回每个 KO 的完整矩阵，结果本身需要
  `8 × n_ko × n²` 字节，另有一个共享 WT。此轮省的是工作空间，并未消除输出
  的平方内存。更多并行任务会扩大求解工作空间；线程数继续由已有 `n_jobs`
  或环境设置控制，未引入猜测机器容量的限制规则。
- Net 的 CP、pcNet、Box–Cox 仍可能主导总时间/内存；共享依赖的历史改进必须
  和本轮 Knk 增量分开测量。R 抽样和 CP 初始化差异的原有说明继续适用。

## Iteration 0.2.1: host-core network and knockout pools

### Change

`make_networks` pre-draws every subsample (same RNG order as the serial
loop) and runs independent pcNet jobs on `os.cpu_count()` workers
(`make_networks_threadpool_workers`; `SCTENIFOLDKNK_NET_JOBS`). Each
worker pins BLAS to 1. GPU pcNet stays serial. `sc_tenifold_knk_many`
scores knockouts on `os.cpu_count()` (`knockout_threadpool_workers`).
Never a hardcoded 8.

Optional `td_init=` forwards a shared CP factor triple into
`tensor_decomposition_fast` so official-vs-Fast packs can replay R
`rnorm` init without changing the default seed path.

### Validation

- 15 tests passed (threaded nets bitwise vs serial; multi-KO sign-aligned).
- Medium 200×100, 8 nets × 50 cells, 1 KO vs frozen 0.2.0: 0.3119→0.1419 s
  (**2.20×**); WT/KO max abs **0**; distance **5.77×10⁻¹⁶**.

## Iteration v2: sparse networks + cached manifold (0.2.0)

### Amdahl audit

On a 300-gene / 10-network toy with the Net `dense` manifold forced, the
pipeline spent ~46% in manifold alignment, ~25% in CP-ALS, and ~23% in
`make_networks`. With the package default `manifold_backend='auto'`, Net
already switches to structured ARPACK near `n≈250`, so the remaining Knk
levers are:

1. stop densifying quantile-sparse pcNet factors before CP;
2. cache the exact Laplacian degree terms inside the structured matvec;
3. reuse one WT tensor across many knockouts (the real Knk workload).

Newton / secular PCR was **not** touched.

### Exact rewrites

- `make_networks` embeds each subsample into a `scipy.sparse.csr_matrix`.
  Nonzero values equal the 0.1.0 dense embedding (`max abs 0`). CP-ALS
  already converted dense nets to CSR internally, so the tensor path is
  algebraically unchanged.
- `manifold_alignment_knk` builds the same joint Laplacian operator as
  Net's structured path, but computes `X.sum(0)` / `Y.sum(0)` once.
  `auto` prefers this path for `n >= 64` (Net still prefers dense until
  ~250). `backend='dense'|'net'` remains available.
- `sc_tenifold_knk_many` runs CPM → networks → CP → direction/transpose
  once, then row-KO + manifold + `dRegulation` per gene.

### Validation

- 11 tests passed (direction, sparse/dense equality, cached manifold,
  multi-KO, R goldens for direction/CPM/pcNet/KO/manifold/dRegulation).
- Frozen 0.1.0 pipeline vs 0.2.0: WT/KO `0`; sign-aligned manifold
  `<2.2×10⁻¹⁴`; regulation distances `<1.1×10⁻¹⁵`.

### Fair benchmark

Fixed seed 21 (data) / 1 (pipeline), float64, OMP=8, OpenBLAS=1:

| Workload | 0.1.0 | 0.2.0 | Result |
|---|---:|---:|---:|
| Single KO 120×80, 5×40 | 0.071926 s | 0.055203 s | 1.30× |
| Single KO 200×100, 8×50 | 0.164286 s | 0.104428 s | **1.57×** |
| Single KO 300×120, 10×60 | 0.203720 s | 0.192769 s | 1.06× |
| 8 KO batch @ 200 genes | 1.176301 s | 0.251158 s | **4.68×** |
| Peak RSS 300×120 / 10 nets | 117,860 KiB | 110,552 KiB | −6.2% |

Publication rests on the single-KO **1.57×** mid-size win and the
multi-KO **4.68×** shared-tensor API. The 300-gene case is already past
Net's structured threshold, so residual gain is mostly CSR traffic.

Raw numbers: `benchmarks/iteration_v2_results.txt`.

## Context

RESUME next item after WGCNA-Fast. scTenifoldKnk 1.1 is a wrapper around
scTenifoldNet 1.4 plus `strictDirection` and a row knockout. Secular
pcNet, sparse CP-ALS, structured manifold, and `dRegulation` are already
in `sctenifoldfast` 0.2.0 and are **not** rewritten here.

Reference: `/root/data/conda_envs/NMU_Doctor_F_r453` packages
scTenifoldKnk 1.1 and scTenifoldNet 1.4 (functions deparsed).

## Reference pipeline

1. optional `scQC`
2. CPM (`X / colSums × 1e6`)
3. `set.seed(1); makeNetworks` — sample cells with replacement, `pcNet`
4. `set.seed(1); tensorDecomposition`
5. `strictDirection(WT, nc_lambda)` (default λ = 0 → identity)
6. `diag(WT) ← 0`; `WT ← t(WT)`
7. `KO ← WT`; `KO[gKO, ] ← 0`
8. `manifoldAlignment(WT, KO, d = ma_nDim)` (default d = 2)
9. `dRegulation`

## Algorithm / implementation changes (0.1.0)

- `strictDirection`: boolean mask `|X| < |Xᵀ|` instead of R's element
  assignment. Ties kept (strict `<`).
- Knockout: one row write.
- `makeNetworks`: same drop-zero-gene / re-embed-as-zeros layout, but
  each subsample calls Fast `pcNet` (secular by default when
  `n_cells ≪ n_genes`).
- QC uses `stats::fivenum`-style hinges; default pipeline tests set
  `qc=False` so lib-size 1000 does not empty synthetic matrices.

Sampling `sample.int(..., replace=TRUE)` after `set.seed(1)` is **not**
bit-identical to NumPy. Replay R draws with `cell_indices`. Independent
CP init is the same caveat as scTenifoldNet-Fast.

## Validation (0.1.0)

| Comparison | Max abs |
|---|---:|
| `strictDirection` vs `scTenifoldKnk:::strictDirection` | `< 10⁻¹²` |
| CPM vs `cpmNormalization` | `< 10⁻⁸` |
| Fast secular `pcNet` vs 1.4 RSpectra on a fixed 16-gene subsample | `< 5×10⁻¹²` |
| direction + transpose + KO vs 1.1 | `< 10⁻¹⁵` |
| manifold after KO, symmetric 14-gene, d=2 | `< 10⁻⁸` |
| `dRegulation` distances | `10⁻¹⁰` |

## Performance (0.1.0)

36 genes × 45 cells, 3 networks × 28 cells, `nComp=3`, `q=0.8`:

- R `makeNetworks` (nCores=1): 0.074 s
- Fast secular: 0.011 s (**6.4×**)

80 × 60, 3 × 40 cells: 0.131 s → 0.019 s (**7.0×**).

## Limitations

- Full end-to-end bit match to `scTenifoldKnk()` requires R's `sample`
  and `set.seed(1); rnorm` CP factors. Downstream of a shared network
  the Knk-specific steps match as above.
- Manifold eigenvectors have arbitrary sign; compare after alignment.
- Does not reimplement `plotKO`.
