# VAM-Fast：仅优化平方距离

这是 [VAM](https://pmc.ncbi.nlm.nih.gov/articles/PMC7498348/) 的 `distance.sq` 计算内核。输入为细胞 × 基因的非负归一化表达，输出为细胞 × 基因集的平方距离。**没有实现 Gamma 校准、CDF 活性分数或 p 值，不是完整 VAM 包的替代品。**

作者发布版本为 CRAN VAM 1.1.0（2023-11-05）；对照源文件是 [R/VAM.R](https://github.com/cran/VAM/blob/9921c5a7cd677dac1e9fd15920a72195eb7e2842/R/VAM.R)。实现依据其对角协方差公式。

## 同一批 GSE131907 细胞的实测（历史）

固定 seed 21、800 细胞；Hallmark 7.5；每条执行路径独立进程，单线程，3次时间中位数。统计量计算在计时内。下表的R是**作者距离阶段**，均不包含Gamma/CDF；RSS为整个进程峰值，MB按1,000,000字节。

| 基因数 | 有效集合 | 作者R距离 | Fast稠密 | 加速 | R / Fast稠密 RSS |
|---:|---:|---:|---:|---:|---:|
| 2,000 | 49 | 0.103 s | 0.00710 s | 14.51× | 221.7 / 87.5 MB |
| 10,000 | 50 | 0.326 s | 0.03011 s | 10.83× | 404.8 / 227.7 MB |

CSR路径分别为0.01473 / 0.02387秒、115.0 / 199.2 MB。2,000基因时CSR比稠密路径慢且峰值更高；10,000基因时CSR更快且占用更低。真实输入密度分别为37.95% / 14.92%，峰值还包含从稠密NPZ转换CSR的开销。

Fast直接对作者R比较，最大绝对误差分别为`8.07e-12` / `2.65e-11`，RMSE约`2.23e-13` / `7.16e-13`。通过`rtol=atol=2e-12`的逐元素比较，**不声称绝对误差小于1e-12**。毫秒级短计算的单机3次结果属于初步性能证据；完整数据见 [gse131907_results.json](benchmarks/gse131907_results.json)。2,000基因中HEDGEHOG集合交集不足2个基因，因此保留49个集合，10,000基因保留50个。

## 改动及等价范围

作者 `vamForCollection` 逐基因集调用 `vam`，每次重新计算基因均值和样本方差，再逐细胞计算 `row %*% diag(1 / technical_variance) %*% row`。同一细胞集合中，基因的均值和方差不受它出现在哪个基因集影响，因此只计算一次。

对集合 S，距离等于：

```text
sum over g in S: weight[g] * (X[cell,g] - center[g])²
                / (sample_variance[g] * tech_var_prop[g])
```

默认 `center[g]=0`；`center=True` 时等于该基因均值。样本方差分母始终为细胞数减 1，与 R `var()` 一致。未提供技术方差比例和权重时均为 1。

这里没有自动估计真正的技术噪声。与原作者默认分支相同，未给 `tech_var_prop` 时直接把全部样本方差用于分母，其中可能包含生物学差异；因此默认距离不能解释为已经分离了技术和生物变异。只有提供独立估计的技术方差比例时，才使用相应噪声校正。

实现把所有集合的系数保存在稀疏矩阵中，按细胞分块计算平方和。默认不中心化时，稀疏表达始终保持稀疏；中心化会使零值变成非零，只对当前细胞块转换为稠密数组。均值方差的计算也按块使用临时空间。输出本身需要细胞数 × 集合数的内存。

支持共享基因权重或不同集合各自的权重、重叠集合、单基因集合、稠密/CSR/CSC 输入。零均值和恒定基因按作者规则剔除；完全没有有效基因的集合报错。输入限定为有限非负表达，技术方差比例和权重要求正数。数值可能因求和顺序有浮点误差。

作者默认 `gamma=TRUE` 会对每个集合分别随机置换、拟合 Gamma 分布。本实现不产生随机数，也不共享或替换这些置换。距离结果可以作为未来保留原校准流程的基础；目前不能据此报告完整 VAM 加速。


## 本机 paper-benchmark 实测

**机器：** `AMD EPYC 7543 32-Core Processor`，16 个逻辑 CPU，`MemTotal` 96806260 kB（读自 `/proc/cpuinfo` 与 `/proc/meminfo`）。

**协议：** 三个新进程；每个重复内先 Fast 再官方；`OPENBLAS` / `OMP` / `MKL` / 算法线程 = 1；核时间在 import 完成、数据已在内存之后、写盘之前。报告中位数与三次取值；有记录时给出进程峰值 RSS（`/usr/bin/time -v`，含解释器）。

**参数：** 冻结子集；Hallmark 7.5；`vamForCollection(..., gamma=FALSE)` 平方距离；不含 Gamma/CDF。

| 子集 | Fast 三次（s） | Fast 中位 | 官方三次（s） | 官方中位 | Fast RSS 中位 | max abs | 结果 |
|---|---|---:|---|---:|---:|---:|---|
| pbmc3k `c800_g2000` | 0.017663, 0.017505, 0.019181 | 0.017663 | 1.455, 0.801, 0.820 | 0.820 | 85.9 MB | 2.27e-13 | pass |
| ov_cd4 `c788_g2000` | 0.018421, 0.018608, 0.016781 | 0.018421 | 0.968, 0.936, 0.855 | 0.936 | 85.3 MB | 5.68e-13 | pass |

上文 GSE131907 表为**历史**测量，与本机 paper-benchmark 分开标注。

## 使用

```sh
pip install ./Fast-algorithms/VAM-Fast
```

```python
from vamfast import vam_distance

# X: cells × genes; gene sets use zero-based indices.
distances = vam_distance(X, [[0, 2, 3], [3, 7, 11]], block_size=256)
distances = vam_distance(X, gene_sets, tech_var_prop=technical_proportions,
                         set_weights=weights_per_set, center=True)
```

## 核对

```sh
PYTHONPATH=Fast-algorithms/VAM-Fast/src python -m pytest Fast-algorithms/VAM-Fast/tests -q
PYTHONPATH=Fast-algorithms/VAM-Fast/src python Fast-algorithms/VAM-Fast/benchmarks/validate_official.py \
  --rscript /path/to/Rscript --r-source /path/to/unmodified/VAM.R \
  --output official_validation.json
```

已通过 21 项测试，覆盖稀疏/稠密、两种中心化、权重、重叠/重复基因、分块边界、恒定基因、很大的近恒定偏移以及不修改输入。独立调用未修改的作者 R 源码，在 47 × 23 输入上核对 12 种组合，全部通过，最大绝对误差约 `7.11e-14`，见 [official_validation.json](benchmarks/official_validation.json)。R 验证设 `gamma=FALSE` 只为提取确定性的 `distance.sq`；不声称验证了默认 Gamma 校准。

## 快速比较

```sh
PYTHONPATH=Fast-algorithms/VAM-Fast/src python Fast-algorithms/VAM-Fast/benchmarks/benchmark.py \
  --output /tmp/vam-distance-synthetic.json
PYTHONPATH=Fast-algorithms/VAM-Fast/src python Fast-algorithms/VAM-Fast/benchmarks/benchmark.py \
  --npz /path/to/gse131907_seed21_g2000_c800.npz \
  --gmt /path/to/hallmark.gmt --output /tmp/vam-distance-gse131907.json \
  --rscript /path/to/Rscript --r-source /path/to/unmodified/VAM.R
```

不传真实数据时明确使用合成矩阵。三条 Python 执行路径分别在独立进程运行：逐细胞二次型的公式参考、稠密 Fast、CSR Fast。计时包含各内核的基因均值、样本方差和技术方差准备，排除载入和 CSR 构建；峰值内存覆盖完整进程及这些准备步骤。真实切片不会重新抽样；需一并提供 GMT 和基因名称，2,000 / 10,000 基因用同一个入口。GSE NPZ原始`expression`为基因×细胞，入口根据基因名长度定位基因轴后转置。

传入 `--rscript` 和 `--r-source` 后增加原作者 R 距离阶段。脚本读取未修改源文件，复制 `vam` 函数并让它在 `if(gamma)` 校准分支之前直接返回已经算好的距离；此前的统计量、对角矩阵和逐细胞二次型均执行作者原表达式。循环所有集合和组织结果也计时。该比较是作者距离阶段，**仍不是完整 VAM 包默认流程**。原 VAM 实际总是采用对角协方差，没有 `diagonal`、`full.cov` 或 `return.distances` 参数；完整协方差计算在原代码中被注释掉。

不同规模的完整命令见[实验计划](实验计划.md)，结果范围和未完成部分见[优化记录](OPTIMIZATION_REPORT.md)。
