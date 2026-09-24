# VISION-Fast：共享细胞图上的局部一致性原型

这是 **VISION 的一个计算步骤**，不是完整 VISION 的替代品。它接收同一批细胞的「细胞 × 基因程序得分」和已固定的近邻图，判断一个程序的高低变化是否沿着相似细胞的邻域成片出现。每个程序返回一个一致性统计量。

它补充的问题是「哪些程序与细胞状态结构一致」，因此没有再次实现与 AddModuleScore 重叠的普通基因均值评分。这里的图是细胞状态图；没有组织坐标时，结果不能解释成细胞在切片中的物理移动。

## 原作者代码及计算语义

核对版本：[YosefLab/VISION，commit 0de1c08ec06100a6831684ba62ec4202772e7b90](https://github.com/YosefLab/VISION/tree/0de1c08ec06100a6831684ba62ec4202772e7b90)。

- [R/methods-Signature.R，sigsVsProjection_n](https://github.com/YosefLab/VISION/blob/0de1c08ec06100a6831684ba62ec4202772e7b90/R/methods-Signature.R#L335)：每个程序在细胞之间作平均并列排名，然后计算 Geary C，最终返回 `1 - C`。这里实现的是这个数值基因程序分支，不包括分类元数据分支。
- [src/Geary.cpp，geary_sparse_all / geary_sparse](https://github.com/YosefLab/VISION/blob/0de1c08ec06100a6831684ba62ec4202772e7b90/src/Geary.cpp#L50)：原版已经使用 C++ 和稀疏近邻表示；每个程序重新遍历近邻及累加总权重。
- [R/Projections.R，computeKNNWeights](https://github.com/YosefLab/VISION/blob/0de1c08ec06100a6831684ba62ec4202772e7b90/R/Projections.R#L357)：`sigma_i=max_j(distance_ij)`，零值改为 1；`w_ij=exp(-distance_ij²/sigma_i²)`，之后按行归一化。图有方向，不能随意用别的图代替后声称与原版相同。

令 `x_i` 为某个程序在细胞间的平均并列排名，`W_ij` 为原图权重，`S=sum_ij W_ij`，`n` 为细胞数：

```text
C = (n - 1) × sum_ij W_ij (x_i - x_j)²
    / [2 S × sum_i (x_i - mean(x))²]

VISION consistency = 1 - C
```

分数越大，程序在图上的邻近细胞越一致。常数程序的分母为零，返回 `NaN`，与原版公式一致。本原型不计算随机程序、经验 p 值、完整 signature scoring、近邻搜索或可视化。它也不是 `geary_sparse_local` 的逐细胞输出。

## 改动

将同一张图整理一次并供所有程序复用。令 `z=x-mean(x)`，`d_out`、`d_in` 分别为图的行和、列和：

```text
sum_ij W_ij (z_i - z_j)²
  = sum_i (d_out_i + d_in_i) z_i² - 2 sum_i z_i (W z)_i
```

因此可以按一批程序一起做稀疏矩阵乘法，避免每个程序重复读取整个图、重新统计图权重。两侧度数均保留，支持有向图、自连接和重复近邻；重复近邻权重相加。先居中减少二次式相减的误差，最终将舍入造成的微小负分子归零。

排名与计算均按列分块，临时得分数组为 `O(细胞数 × block_size)`，不会产生「所有边 × 所有程序」的大数组。原版也采用稀疏图并会对程序分批，**这里不声称比原版更省峰值内存**；额外 CSR 存储和批宽之间仍有取舍。算法复杂度仍为 `O(边数 × 程序数)`，改进来自图共享、数据访问顺序和批计算。


## 本机 paper-benchmark 实测

**机器：** `AMD EPYC 7543 32-Core Processor`，16 个逻辑 CPU，`MemTotal` 96806260 kB（读自 `/proc/cpuinfo` 与 `/proc/meminfo`）。

**协议：** 三个新进程；每个重复内先 Fast 再官方；`OPENBLAS` / `OMP` / `MKL` / 算法线程 = 1；核时间在 import 完成、数据已在内存之后、写盘之前。报告中位数与三次取值；有记录时给出进程峰值 RSS（`/usr/bin/time -v`，含解释器）。

**范围：** 仅 Geary 一致性的分块核（`vision_blocks`）；**未**调用完整 VISION 对象、随机签名或 p 值。官方臂未运行（Fast-only）。

**参数：** 冻结 PBMC；40 列分数；合成 15 近邻环上的 Geary；主表 `pbmc3k__c800_g2000` 与 `c800_g10000`。

| 子集 | Fast 三次核时间（s） | Fast 中位（s） | Fast RSS 中位 | 官方 | 数值 |
|---|---|---:|---:|---|---|
| pbmc3k `c800_g2000` | 0.004452, 0.003897, 0.003928 | 0.003928 | 113.5 MB | 未运行 | fast_only |
| pbmc3k `c800_g10000` | 0.003996, 0.004058, 0.004429 | 0.004058 | 162.5 MB | 未运行 | fast_only |

消融 `no_block` 中位核时间 0.003856 s（RESULTS ablations）。上文 GSE131907 短基准为**历史**测量。

## 使用

```bash
python -m pip install -e 'Fast-algorithms/VISION-Fast[test]'
python -m pytest Fast-algorithms/VISION-Fast/tests -q
```

```python
from visionfast import GearyGraph

# scores: cells × signatures
# indices: cells × neighbors，Python 从 0 开始；R 导出需减 1
# weights: 与 indices 同形状，直接传入原图权重
graph = GearyGraph.from_neighbors(indices, weights)
consistency = graph.consistency(scores, block_size=64)

# 输入已排名时避免再次排序：
c = graph.geary_c(ranked_scores, block_size=64)
```

默认 `consistency()` 会作平均并列排名；`geary_c()` 默认按输入值直接计算，便于复用已经算好的排名。`weights_from_distances()` 只复现原作者距离转权重的公式，不负责近邻搜索。不改变图、细胞顺序、权重、得分或并列规则才能进行严格对照。仅支持有限实数输入；缺失值需在调用前处理。

## 小型试验

### 固定 GSE131907 800 细胞：接到已有 AddModuleScore 后面

已复用 `outputs/cellchat-validation/_slices/gse131907_seed21_g2000_c800.npz` 中原有的 800 细胞、2000 基因，没有重新抽样。`prepare_gse131907.py` 调用已有 AddModuleScore-Fast，在 Hallmark 7.5 与该基因范围的交集上得到 49 个程序得分；每个程序至少含 2 个基因。

评分参数为 `nbin=24, ctrl=50, seed=1`。2000 基因分成 24 箱，每箱约 83 个，不能不放回抽 100 个对照，所以本试验明确使用 50。得分生成只做一次，两个一致性实现读取相同得分；不声称 NumPy 的对照抽样与 Seurat R 的随机数一致。

同一表达矩阵再经过 `PCA(n_components=20, svd_solver="randomized", random_state=21)` 和排除自身的精确 28 近邻搜索，距离按上文原作者公式转为权重。这是一张供两边共用的细胞状态图，**不是对 VISION 默认找邻居过程的完整复现，也不是切片空间邻居**。没有按谱系筛细胞，程序一致性可能同时反映细胞类型差异。

短基准结果见 `benchmarks/gse131907_g2000.json`，单线程环境，暖测 3 组，每组 5 次：

| 范围 | 原版 C++ | 原型 | 比值 |
|---|---:|---:|---:|
| 已排名得分的 Geary C | 6.600 ms | 0.2961 ms | 22.29× |
| 排名 + Geary C | 7.800 ms | 1.776 ms | 4.39× |

图准备另需约 0.3082 ms；得分、PCA、近邻搜索和读写合计约 0.178 s，均在上述 kernel 计时之外。与原版输出最大绝对误差 `6.33e-15`。这只是同图统计量的短验证，不能推广成整个生物流程的耗时或峰值内存结论。

`outputs/new-methods-validation/VISION/gse131907_g2000_inputs.npz`（在包外）保留 `cell_barcodes`、`gene_names`、`gene_set_names`、每个程序的成员下标、源数据行列下标、PCA 坐标及近邻距离；同名 JSON 保留源输入和参数说明。

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python Fast-algorithms/VISION-Fast/benchmarks/prepare_gse131907.py \
  --slice outputs/cellchat-validation/_slices/gse131907_seed21_g2000_c800.npz \
  --gmt work/multi-algorithm-optimization/resources/h.all.v7.5.symbols.gmt \
  --output /tmp/vision-gse-inputs.npz

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python Fast-algorithms/VISION-Fast/benchmarks/benchmark.py \
  --input /tmp/vision-gse-inputs.npz --rscript /path/to/Rscript \
  --repeats 3 --inner 5 --output /tmp/vision-gse-result.json
```

输入准备额外依赖已有 AddModuleScore-Fast 和 scikit-learn；kernel 本身只需 NumPy/SciPy。

### 对照方法

真实数据短测使用 macOS arm64、NumPy 2.5.3、SciPy 1.18.1、R 4.4.3、Rcpp 1.1.2、matrixStats 1.5.0。Rcpp 编译、进程启动、文件读写均在计时之外。这里对照的是单进程函数调用，没有与完整 VISION 的多进程调度做比较。

`vendor/Geary.cpp` 为固定 commit 的原文件，保留许可证。对照程序通过 `Rcpp::sourceCpp` 运行它；排名调用上游相同的 `matrixStats::colRanks(..., ties.method="average", preserveShape=TRUE)`，没有拿 Python 参考实现充当原版。

```bash
# 使用真实数据：NPZ 包含 scores / indices / weights 三个数组
python Fast-algorithms/VISION-Fast/benchmarks/benchmark.py \
  --input /path/to/fixed-input.npz --rscript /path/to/Rscript \
  --output /tmp/vision-real.json
```

R 需安装 Rcpp、matrixStats 及可用编译器。本仓库已存在的运行环境可直接使用 `work/cellchat-optimization/runtime/env/bin/python` 和 `work/cellchat-optimization/runtime/env/bin/Rscript`，不依赖已作废算法本身。9 项测试涵盖有向图、重复近邻、自连接、并列排名、常数程序（包括常数小数）、大偏移和不同分块宽度。绕过排名时，常数小数列也明确按零方差返回 NaN；原作者逐次求和的舍入有时会给出 0。默认排名路径不受该边界处理影响。
