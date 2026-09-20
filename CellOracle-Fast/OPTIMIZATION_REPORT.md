# CellOracle-Fast optimization report

## 0.2.2：CPU 批量 Gram + Cholesky（算子 A），共享设计复用（算子 D）

Linux 正文里 CellOracle CPU 为 slower（TAS −1.60），因为产品路径
`bagging_ridge_cpu_many` 仍对每个靶调用 sklearn `BaggingRegressor`+`Ridge`。
GPU 路径早已把同一估计量写成批量 Gram + Cholesky。本轮把该充分图落到 CPU。

- 算子 A：袋轴上一次 `X_cᵀ X_c` 与批量 Cholesky，而不是 200 次独立 Ridge。
- 算子 D：testpack / 相同调控因子集合时，设计矩阵是同一对象，bootstrap
  下标、Gram 与 Cholesky 因子只算一次，多靶只换右端 `X_cᵀ y_c`。
- 算子 C：bootstrap gather 按约 64 MiB 分块。
- `bagging_ridge_cpu` 仍是 sklearn 逐值参照（重复列名、`check_exact` 装配）。
  产品路径相对 sklearn 的误差在 EPAB 门 `coef_max_abs ≤ 1e-6` 内；float64
  实测约 `10⁻¹⁶`。

| 规模（targets×cells×tf×bags） | numpy CPU | sklearn 估计 | 加速 | max-abs |
|---|---:|---:|---:|---:|
| 50×500×40×50 | 0.086 s | 3.30 s | 38× | 3.6×10⁻¹⁶ |
| 200×2000×100×200（Medium） | 4.92 s | 128 s | 26× | 1.7×10⁻¹⁶ |
| 500×5000×200×200（Large 形状） | 120 s | — | 相对本机旧 Fast ~477 s 约 **4.0×** | — |

sklearn 估计用 `n_jobs=1` 的单靶墙钟外推，不是官方全量重跑。官方 Medium
此前 Fast CPU 慢于官方；本轮充分图与 GPU 一致，应把 Linux CPU 从 slower
拉到 advantage。未推 GitHub。

## 2026-09-18：CPU 计算与内存优化

本轮对照为修改前的 `40f6d5e2a506ef6e04f573333c88373289f79467`，
保存在 `work/six-algorithm-optimization/baseline/CellOracle-Fast`。
本轮只做小规模正确性验证和实验入口检查；下面历史章节的 GPU 性能数字不代表本轮结果。

### 分析与取舍

- CPU 仍由 sklearn 的 BaggingRegressor + Ridge 计算。每个目标重置随机种子 123、
  80% 特征抽样、细胞有放回抽样、截距和求解器均保持原样。
  常见的细胞数远大于调控因子数时，单袋主要工作仍是矩阵乘法和线性方程求解，
  约为 `O(N K² + K³)`；本轮没有换掉这个内核，也没有改变估计方式以换取速度。
- 原 CPU 在每个袋上新建一个 pandas Series，再统一对齐列并 concat。
  对少量预测因子、大量目标/袋，这部分 Python 对象和列对齐成本明显可避免。
- 原 adapter 在开始计算前提取全部目标的 X，随后还保留全部系数，
  `save_coefs=False` 也要等所有目标完成才汇总。表达矩阵临时副本约随 `T×N×P` 增长，
  全部系数约随 `T×B×P` 增长；在调控因子重复的目标间，大部分输入副本内容相同。
- `bagging_ridge_cpu_many` 原本预先验证/转成连续数组，调用单目标接口后又验证一次。
  对非连续输入，这还会同时保留所有目标的转换副本。
- 汇总统计已经向量化，但平方偏差仍产生另一张 `B×P` 的 float64 临时矩阵。

### 实现

1. CPU 系数直接填入预分配 NumPy 矩阵，最后只创建一次 DataFrame。
   保留首次出现的列顺序、未抽中特征的 NaN、float32/float64 类型以及单袋只包含部分列的行为。
   重复列名继续使用原 pandas 对齐逻辑，避免改变特殊输入的结果或报错方式。
2. CPU 多目标在目标开始执行时才验证/转换，取消预先转换全部输入和重复扫描；
   单工作线程直接循环，仍保留原来的 BLAS 线程限制。
   `n_jobs=-1/None` 保持 sklearn 按袋并行的方式，正数仍表示目标线程数。
3. adapter 先保存目标/调控因子名字，再按 `target_batch_size` 提取 X、拟合和汇总。
   默认一次 32 个目标；CPU 现在也使用该参数。上一批返回后才提取下一批。
   保存所有基因的列名列表只做一次，不改变原 set 交集的顺序。
   最终结果按原目标顺序写入 Net；拟合途中失败不会发布已完成批的拟合结果。
4. `save_coefs=False` 时每批结束即释放袋系数，只保留必须输出的统计表；
   `save_coefs=True` 则继续保留用户要求的全部系数。
5. 汇总在偏差缓冲区内原地平方，减少一张 `8×B×P` 字节量级的临时矩阵，
   不修改传入的系数矩阵。

在 CPU 路径，令批大小为 C、目标并发数为 W，表达切片和转换副本约为
`O((C+W)NP)`，未保存系数约为 `O(CBP)`；相对原先的 `O(TNP+TBP)`，
主要收益是目标数增多时临时内存不再一起增多。Net 本身的表达数据、全部目标元数据、
必须输出的 `O(TP)` 统计表，以及 `save_coefs=True` 下的 `O(TBP)` 系数仍然存在。
sklearn 模型内部数组和按袋进程并行的额外内存也仍然存在。

### 简要验证

环境：macOS arm64、Python 3.12.14、NumPy 2.3.5、pandas 2.2.3、
SciPy 1.18.1、scikit-learn 1.9.1。复用了本机两个现有 Python 目录的只读依赖，
没有安装或修改依赖环境。

`pytest -q`：**24 passed，5 skipped**（CUDA 不可用）；本轮全部小测均已通过。

- 测试覆盖原始 sklearn + Series/concat 与新实现逐值一致、float32/64、单预测因子、
  单袋只抽中部分列、重复名字、按目标并行、批大小 1/2/8、缩放和附加状态列。
- 弱引用回归确认：`save_coefs=False` 时，下一批拟合开始前，上一批表达切片和
  系数 DataFrame 已释放；另外检查自动 GPU 失败后的 CPU 回退及中途失败的对象状态。
- 4 个独立进程入口小样例：core 为 2 目标×31 细胞×5 因子×5 袋；adapter 为
  4×32×5×5（混合因子数、批大小 2）；assembly 为 2 次×5 因子×5 袋；
  summary 为 2 次×5 因子×20 袋。每例旧/新输出最大绝对差为 **0**。
- 对照显式 sklearn/pandas/SciPy 定义时，系数组装完全相同；包括汇总字段的最大绝对差
  不超过 `4.39e-7`，属于此前向量化统计与逐列 SciPy 计算的 float32 舍入差异。

短测试时间/峰值内存受进程启动和同时运行的其他任务影响，不作为加速比或内存下降结论。
正式 CPU 与内存实验的命令、对照范围和观测指标见 [实验计划.md](实验计划.md)。

### 验证边界

没有可导入的完整官方 CellOracle 对象/官方数据流程。本轮的独立对照是 sklearn 核心定义，
adapter 使用具有相同属性的简小对象；不能称为官方 CellOracle 全流程验证。
没有 CUDA，本轮没有验证或修改 GPU 求解内核；GPU 批处理相关的现有测试跳过。
贝叶斯回归、下游模拟、真实大数据和正式性能测量均不在本轮执行范围。

## 0.2.1: occupancy-aware GPU tiles + host-core schedule

### Amdahl audit

On Medium (200 targets × 2,000 cells × 100 predictors × 200 bags) the
warm 0.2.0 GPU path was 0.635 s. Stage split on a 32-target slice showed
centering + Gram + Cholesky at ~70% and the Python gather loop / per-batch
host transfers as the rest. Summary statistics were already cheap after
0.2.0.

### Changes (same estimator)

- Default GPU tiles 32 targets × 16 bags instead of 8 × 32. Same
  centered Cholesky; chunk invariance already holds at `2e-6` float32.
- Upload stacked `X`, `y`, and the shared schedule once; scatter
  coefficients on device; one download.
- `first_seen_feature_order` uses `numpy.unique` first-occurrence indices.
- Independent bag-index draws run on `os.cpu_count()` threads after the
  sequential `random_state=123` seed vector.
- `bagging_ridge_cpu_many`: `n_jobs=-1` stays sklearn bag-parallel (old
  Fast); positive `n_jobs` threads over targets with BLAS threads 1.

### Validation

`pytest -q`: **13 passed**.

Medium seed 21, three-run warm median, RTX 4090:

| 200×2000×100×200 | 0.2.0 | 0.2.1 | Speedup |
|---|---:|---:|---:|
| warm GPU coefficients | 0.635 s | 0.447 s | **1.42×** |

- coefficients vs frozen 0.2.0: `5.22e-8`
- summary p vs frozen 0.2.0: `5.36e-7`
- schedule feature/sample indices: exact match

Official CellOracle was not re-run (pins / not installed). Primary
control is frozen Fast 0.2.0.

## 0.2.0 iteration-v2: vectorized exact summary statistic

### Amdahl audit

On 16 targets × 1,000 cells × 50 predictors × 200 bags, the warm v1 GPU
ridge kernel took 0.032 s, while CellOracle-compatible summary generation
took 0.415 s. The remaining bottleneck was therefore not Gram construction:
the pandas `apply` loop dispatched `scipy.stats.ttest_1samp` once per
regulator and consumed about 93% of fit-plus-summary wall time.

### Mathematical rewrite

For every coefficient column after omitting NaNs, v1 computes
`ttest_1samp(x, 0)`. Version 0.2.0 evaluates its sufficient statistics in
one matrix pass:

    mean = sum(x) / n
    s²   = sum((x - mean)²) / (n - 1)
    t    = mean / sqrt(s² / n)
    p    = 2 * F_t(df=n-1, -abs(t))

This is the same two-sided one-sample Student t-test, not a changed
biological estimator. Empty/constant/one-observation degeneracies retain
CellOracle's effective `p=1` handling. Complexity remains `O(BP)` per target,
but Python/SciPy dispatch count falls from `O(P)` to one vectorized pass.
The ridge/Gram kernel and exact sklearn sampling schedule are unchanged.

### Validation

`pytest -q`: **11 passed**. Added random missing-value, float32, float64,
constant, and one-observation regression tests.

- coefficient matrices: unchanged by v2;
- v1→v2 p-value maximum absolute difference: `1.72e-7`;
- v1→v2 maximum across all summary fields: `9.61e-6` (`-logp`);
- GPU coefficients vs sklearn: `2.83e-7`, unchanged from v1;
- GPU summary p-values vs sklearn on this run: `1.27e-6`.

The latter remains within the existing float32 validation tolerance and is
caused primarily by CUDA/BLAS coefficient reduction order, not an estimator
change. Float64 summary tests use `1e-12` tolerance.

### Fair performance

Seed 21, `OMP_NUM_THREADS=8`, `OPENBLAS_NUM_THREADS=1`; one initialized
CUDA context and three measured runs (median):

| 16×1000×50×200 stage | v1 | v2 | Speedup |
|---|---:|---:|---:|
| GPU ridge coefficients | 0.0321 s | 0.0321 s | unchanged |
| summary statistics | 0.4150 s | 0.00354 s | 117× |
| GPU fit + summary | 0.4471 s | 0.0357 s | **12.5×** |

Sklearn coefficient fitting median was 1.475 s. Exact schedule generation
was 0.0300 s. First GPU compute was 0.244 s (schedule + compute 0.274 s).

Fresh-process internal timing (data allocated before timer), three-run
median for schedule + first GPU fit + summary:

- frozen v1: 0.878 s;
- v2: 0.516 s (**1.70×**).

Peak process RSS was effectively unchanged (~1.24 GB), because the ridge
bootstrap tensors—not summary statistics—set the peak.

## Scope

The accelerated path reproduces CellOracle 0.18/0.20
`get_bagging_ridge_coefs` semantics. Bayesian ridge and downstream simulation
are not reimplemented.

## Reference algorithm

For each target gene, CellOracle:

1. intersects the target-specific regulator list with detected genes;
2. removes the target from its own regulator list;
3. appends optional cell-state covariates;
4. creates a new `BaggingRegressor(random_state=123)`;
5. draws all cells with replacement and 80% of predictors without replacement;
6. fits a `Ridge(alpha=alpha, fit_intercept=True)` model per estimator; and
7. computes coefficient means and one-sample t-tests while ignoring missing
   coefficients from estimators that did not select a regulator.

## Optimizations

- Reproduce sklearn's private bagging-index generator exactly and cache its
  output by `(n_cells, n_predictors, n_estimators)`.
- Group targets with equal dimensions.
- Batch target and estimator dimensions on CUDA.
- Center every bootstrap replicate independently.
- Use batched Gram products and Cholesky solves.
- Preserve the first-seen feature ordering created by pandas concatenation.
- Keep sklearn as the CPU reference and automatic fallback.

## Validation environment

- NVIDIA GeForce RTX 4090, 24 GB
- PyTorch 2.9.0+cu128
- scikit-learn 1.9.0
- NumPy 2.4.6
- SciPy 1.16.3
- pandas 2.3.3

Eight tests cover exact sampling indices, float32/float64 coefficient parity,
summary statistics, chunk invariance, multi-target batching, single-predictor
input, and mutation of CellOracle-compatible object attributes.

Observed numerical differences:

- float32 coefficient maximum absolute difference: below `3e-7`
- float32 p-value maximum absolute difference: below `8e-7`
- float64 test tolerance: `1e-10`

## Performance

Synthetic benchmark with 16 targets, 1,000 cells, 50 predictors, and 200 bags:

- sklearn CPU: 2.774 s
- exact schedule generation: 0.063 s
- first GPU compute: 0.275 s
- first end-to-end GPU run: 0.338 s (8.2x)
- warm GPU run with cached schedule: 0.034 s (80.7x)

The first CUDA call has lazy linear-algebra initialization overhead.
Multi-target and multi-cluster fitting amortizes this cost.

## Windows

CellOracle-Fast itself is pure Python (`numpy` / `pandas` / `scipy` /
`scikit-learn` wheels; optional `torch`). There is no Cython, no shipped
`.so`/`.pyd`, no R, and no scanpy pin. The CPU bagging-ridge path can
run on native Windows. The GPU path needs a Windows CUDA PyTorch build.

Official CellOracle 0.18 docs state it **cannot be installed on Windows**
because dependencies (velocyto, pybedtools/bedtools, gimmemotifs, …)
do not build there. WSL is possible but unsupported and often very slow.
Full GUI / GRN tutorials therefore need Linux, macOS, or the Ubuntu
Docker image—not native Windows.

## Current limitations

- Full CellOracle 0.20 import validation could not be performed in the server's
  modern Python 3.12 environment. CellOracle pins NumPy 1.26.4, pandas <=1.5.3,
  matplotlib <3.7, and AnnData <=0.10.8; its pandas/matplotlib pins do not have
  the required Python 3.12 wheel path in this environment.
- The adapter was validated against the actual CellOracle source contract and
  mock objects carrying the same attributes. A dedicated Python 3.10/3.11
  CellOracle environment is still required for official tutorial-data
  end-to-end validation.
- GPU fallback for singular `alpha=0` systems uses least squares and is not
  promised to be bitwise identical to sklearn. Positive `alpha`, including
  CellOracle's default `alpha=1`, uses the validated Cholesky path.
- Floating-point bitwise identity across BLAS and CUDA is not expected.
