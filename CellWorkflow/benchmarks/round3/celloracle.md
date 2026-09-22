# CellOracle 第三轮：跨目标批次共享设计，按块保留统计量

本轮优化 CPU 的 bagging ridge。相同的完整、有序 TF 与状态列在整次 `fit_genes_fast` 中只准备一个设计矩阵，每个 bootstrap 的 Gram 矩阵与 Cholesky 分解供所有这些目标使用。`save_coefs=False` 时，求解后立即汇总系数块，不再为每个目标保存完整的 bags × predictors 系数表。

没有新增算法、改变生物先验或重抽细胞；没有把列数相同的不同设计合并。CUDA 内核没有改写，本轮没有 GPU 性能或正确性结论。

## 与冻结基线的区别

本轮基线是第三轮开始前冻结的第二轮工作树，包含当时尚未提交的第二轮修改：

`/Users/xiehongjie/Documents/Cell/work/shared-optimization-round3/baseline`

它已经具备同一目标批次内的设计复用、共享分解后的多目标三角求解，以及抽样表缓存。不能用裸 `adb0d82` 替代此基线。基线重建材料见同目录的 [`baseline-round2.patch`](baseline-round2.patch) 和 [`prior.md`](prior.md)。从 `Fast-algorithms/` 运行以下命令可在新目录重建，不修改当前工作树：

```bash
mkdir -p ../work/shared-optimization-round3/rebuilt-baseline
git archive adb0d82 | tar -x -C ../work/shared-optimization-round3/rebuilt-baseline
git -C ../work/shared-optimization-round3/rebuilt-baseline apply "$PWD/CellWorkflow/benchmarks/round3/baseline-round2.patch"
```

随后将该目录作为基准脚本的 `--baseline-root`。

| 环节 | 冻结的第二轮 | 本轮 |
|---|---|---|
| 设计复用范围 | 一个 32 目标批次内 | 整次拟合内相同的完整有序列组 |
| 分解使用 | 下一目标批次可能重算相同设计 | bag 块在外、目标块在内；目标块共享该 bag 的分解 |
| `save_coefs=False` | 先生成整个 bag 系数表，再求统计量并释放 | 每个系数块更新计数、均值归约状态及平方偏差；只返回统计表 |
| `save_coefs=True` | 保留全部请求的系数 | 仍保留全部请求系数，继续跨目标共享分解 |
| TF/state 重复名 | pandas/sklearn 参考行为 | 保留参考行为，包括原本存在的重复标签异常 |

源码在 [`adapter.py`](../../../CellOracle-Fast/src/celloraclefast/adapter.py) 与 [`core.py`](../../../CellOracle-Fast/src/celloraclefast/core.py)。`adapter` 先按列名列表分组元数据，随后才切表达数据；表达来源、缩放与细胞行顺序在一次调用中固定。不同列顺序不能共享，因为特征抽样索引的含义随之改变。没有按矩阵内容计算全局哈希。

## API 与内存边界

原有调用不变：

```python
from celloraclefast import fit_genes_fast
report = fit_genes_fast(
    net, backend="cpu", bagging_number=200, alpha=1.0,
    target_batch_size=32, bag_batch_size=16, save_coefs=False,
)
```

- `target_batch_size` 限制一次线性求解的目标数。同一设计组即使超过此大小，也不被拆成相互独立的拟合；不同目标块仍共用该 bag 的分解。元数据、最终统计表，以及调用者要求保存的系数不受此参数限制。
- `bag_batch_size` 现在也限制共享 CPU 路径与 CPU 汇总路径的 bag 工作块；原有 64 MiB 设计抽样预算仍取更小值。保存系数时的独立单目标路径保留已有预算与求解方式。
- `save_coefs=False` 的通常 NumPy 路径只暂存不超过 `target_batch_size × bag_batch_size × predictors` 的带缺失值系数块，另有每目标/特征的统计状态及少量待合并的部分和。输入、响应、抽样索引、Gram、Cholesky、最终统计表仍占内存；没有声称全部工作内存只等于系数块。
- `save_coefs=True` 需要保留完整的请求输出，较大的共享组可使单个系数数组变大。
- 低层 `bagging_ridge_cpu_many(..., summary_only=True, bag_batch_size=16)` 返回 `stats_from_coefficients` 同字段的列表；默认 `summary_only=False` 仍返回系数 DataFrame。低层省略 `bag_batch_size` 时，汇总模式默认 16，保存系数模式保持原预算。
- 低层共享按验证后设计矩阵的对象身份分组；直接调用者应复用同一个连续设计数组，并让设计与响应 dtype 匹配。若验证需要为每目标另做布局或 dtype 拷贝，则可能失去共享机会，但不会合并不同设计或改变结果；适配器会主动准备连续设计。相同形状不代表可共享。`feature_names` 与结果顺序仍对应输入目标。
- 重复特征名或非 Cholesky solver 仍走原 sklearn 参考路径，先构造该目标的系数表再汇总。CUDA 路径也保留完整系数表。这些分支不承诺流式系数内存下降。若有限系数导致流式累积或均值转换溢出，也只对受影响目标重新生成完整系数表并调用原统计函数；该异常分支允许超出流式系数内存界限，其他目标仍保留分块计算。

`n_jobs` 的独立目标线程、ridge 的 `alpha`、bootstrap 的 `random_state=123`、特征与细胞抽样序列都没有改变。拟合成功后才按原目标顺序发布 `fitted_genes`、`stats_dict` 和按需保存的 `coefs_dict`；后续目标失败时不发布此前已经算出的半成品。已有失败目标记录行为保持不变。

## 数值兼容与失败尝试

第一版汇总曾直接相加各块的原 dtype 总和。这个方法在数学上等价，但 float32 的 `0.1` 常数可因分块不同产生 1 ULP 的均值差；对于常数或近常数系数，这可能把 `p=0, -logp=Inf` 变成有限值。因此没有接受简单分块总和，也没有扩大误差阈值。该尝试未用于正式计时。

最终 `_BagMeanSum` 保留 8 条累加道及待合并的部分和，按完整连续系数列的 NumPy 成对求和顺序处理原 dtype 均值。零填充的是缺失项参与的求和，除数仍是非 NaN 数；有限值计数另行保留，与原统计函数一致。方差以第一个有限系数为原点累计偏差与平方偏差，再转换到原 dtype 的报告均值，避免用两个很大的原始二阶矩相减。

**这部分精确均值兼容依赖 NumPy 连续列的成对求和顺序；当前验证版本为 NumPy 2.5.3。** 依赖版本或底层求和实现变化后，必须重跑常数、近常数与 128 值归约边界测试。不能把此测试结论推广为所有 NumPy 版本上的逐位保证。线性求解本身允许原有的浮点微小差异。

首轮真实数据测量之后的交叉审查发现第二个数值问题：有限系数 `[1e154, 1e154, 0, 0]` 以首值为原点累计平方时会先溢出，但原统计函数围绕最终均值的平方和仍有限。错误版本给出 `p=1`，原结果则是 `p=0.18169011381620936, -logp=0.7406687030269978`。因此首轮真实数据通过不能替代这个边界检查。

最终版本检测非有限的偏差/平方偏差累积、转换后的平方和，以及由有限系数产生的原 dtype 总和溢出。仅重新计算受影响目标的完整系数表，并调用原 `stats_from_coefficients`；不把溢出直接当成 `p=1`，也不使用缩放算法改变原统计函数本身的溢出语义。该回退牺牲极端目标的时间和系数内存界限。私有汇总 helper 若没有提供回退方法会明确抛出 `FloatingPointError`，公开 `summary_only` 路径负责处理，不能静默返回错误统计量。

新增端到端测试使用实际有限 X/y 和合法 bootstrap 索引生成上述四个系数；同时验证 `1e155` 下原平方和本身溢出、`1e307` 下原均值本身溢出的旧行为。均使用严格结果对照。普通目标不触发重新计算。全部正式 12 进程在该修复后重测，真实 800 细胞数据的 `summary_overflow_replays` 均为 0。

首轮结果仍保留为 [`celloracle_attempt1_summary.json`](results/celloracle_attempt1_summary.json) 与 [`celloracle_attempt1_saved.json`](results/celloracle_attempt1_saved.json)，原始数组在 `attempt1/`。下文及 canonical JSON 使用修复后的 `attempt2/`，没有删除较早的尝试。

另一项测试最初假定所有重复 TF/state 列都能返回统计表，实测发现参考 pandas 本来就可能报 `cannot reindex on an axis with duplicate labels`。最终分别验证了能正常组装的重复名，以及应保留相同异常且不发布结果的重复标签输入；没有自动改名或合并它们。

## 数据与公平对照

固定输入为已有 `gse131907_seed21_g2000_c800.npz` 的全部 800 个细胞、原顺序和 2,000 个基因。响应使用保存的 expression：`log1p(counts / 全基因文库量 × 10000)` 后除以该切片最大值。预测变量按整张保存切片逐基因减均值、除以总体标准差，零标准差用 1 代替；两边相同。

真实先验来自既有本地 DoRothEA 人类 A/B/C TF-target 表 `work/new-methods/source/dorothea_abc.tsv`。保留表达切片内的 TF 与目标，去除自边并去重后为 **460 条边、32 个 TF、274 个目标、110 种不同设计**，每个设计有 1–10 个 TF。`cellstate=None`。这是通用人类调控先验，不是该肺癌样本的染色质特异先验；没有使用随机图。置信级别用于选择边，`mor` 没有变成回归权重。

两模式各做每边 3 个全新进程，共 12 个串行工作进程。所有数值库线程设为 1；两边将抽样模块和 core 的 `host_thread_count` 同样设为 1，抽样序列不变。`PYTHONHASHSEED=21` 固定原有 set 交集的进程间顺序。基准与其他组的测量没有并发。

计时包含完整 `fit_genes_fast`：切表达、生成/复用索引、拟合及统计。导入、读数据、准备标准化表达和写结果不计时。实际运算计数的轻量观测包含在两边计时中。内存为写结果之前进程的 `ru_maxrss`；macOS 原始单位是 bytes，表中换算 MiB。它包含导入、输入及必要输出，不是仅测系数内核。

## 正式结果

| 模式 | 基线时间 → 本轮时间 | 加速比 | 基线峰值 RSS → 本轮峰值 RSS |
|---|---:|---:|---:|
| 不保存系数 | 0.649103 → 0.617904 s | 1.050× | 312.56 → 269.50 MiB（下降 13.8%） |
| 保存系数 | 0.631520 → 0.530399 s | 1.191× | 317.80 → 310.95 MiB（下降 2.2%） |

均为 3 次中位数。保存模式内存差很小，原始运行有波动，不据此宣称明显内存收益。不保存模式时间收益约 5.0%，其主要价值是减少需要保留的中间结果和工作块；精确均值归约自身需要计算，因此没有声称汇总一定比保存模式更快。

| 实际工作 | 基线 | 本轮不保存 | 本轮保存 |
|---|---:|---:|---:|
| Cholesky 分解的矩阵数 | 39,600 | 22,000 | 22,000 |
| 生成抽样表次数 | 9 | 9 | 9 |
| 极端统计溢出的目标重算次数 | 0 | 0 | 0 |
| 通用线性求解系统数 | 61,600 | 0 | 30,000 |
| 设计抽样块次数 | 198 | 1,430 | 530 |
| 最大单个系数工作数组 | 16,000 B | 4,096 B | 51,200 B |
| 最大单组持久汇总 NumPy 数组 | 无 | 4,096 B | 无 |

分解次数对应设计数 `198 → 110` 乘以 200 bags。抽样块调用次数增加是分块变小，并不意味着抽了新的 bag；全部采样索引相同。系数数组与汇总状态分别统计，不混成峰值 RSS。

`largest_coefficient_working_array_bytes` 统计拟合期间以 NaN 初始化的最大单个 2D/3D 系数工作数组，不包含随后 DataFrame 的拷贝。`largest_summary_state_bytes` 统计一组持久 NumPy 数组的合计：有限计数、非 NaN 计数、原点、偏差和、平方偏差和，以及均值归约的 8 条累加道、部分和树和各目标处理进度。它**不包含**归约步骤的 Python 列表/元组、更新时的有限值掩码与偏差临时数组、最终生成统计表时的临时数组、设计/响应/抽样表或输出表。因此该字段不是完整汇总路径的内存峰值；完整进程峰值用 RSS 单独报告。

真实先验的每目标 TF 很少，因此系数工作数组本身只有 KB 级。这里约 43 MiB 的进程内存下降主要还来自较小的 bootstrap 设计与响应块，不能全部归功于去掉完整系数表。保存模式最大系数数组从 16 KB 增至 51.2 KB，原因是一个共享组的全部请求系数一起保存，已如实保留该权衡。

## 等价检查与测试

- 不保存模式检查 854 个数组；保存模式检查 1,402 个数组。包括目标/失败顺序、两个字典的顺序、统计列与 TF 顺序、CPU/GPU 拟合计数，所有形状的 bootstrap features/samples/seeds，以及各目标的全部统计量；保存模式额外检查完整系数与系数列顺序。
- 同模式的三个基线与三个优化结果都与首个基线对照。文本与整数严格相同；NaN、正/负 Inf 的位置严格相同。系数 `atol=rtol=1e-10`，统计量 `atol=rtol=1e-8`。
- 最大系数绝对误差 `1.28e-15`；最大统计绝对误差 `7.96e-13`；所有对照通过。不保存模式没有为核对而临时生成一份完整系数表，其系数数值由保存模式及单测交叉验证。
- 全包 **87 passed, 5 skipped**；跳过的均需 CUDA。已有测试均保留，批次释放测试中的模拟返回值仅适配新增 `summary_only` 输出类型。
- 新测试覆盖：跨原目标批次的实际分解次数；完整 TF/state 列顺序的共享边界；每 bag/target 工作块上限；float32/64；0/1 次有限观测；常数、1 ULP 近常数、大偏移小方差；NaN/Inf；从未抽到的特征；奇异矩阵的最小二乘回退；非 Cholesky solver；重复名成功与重复标签异常；结果字典顺序及失败不发布结果；有限极大系数导致的统计溢出、公开接口仅重算受影响目标，以及保留旧平方和/均值本身溢出的行为。
- 精确均值测试分别使用 1/3/7/8/9/17/127/128/129/200/257/513 bags 和 1/7/16/64 的分块：均值要求完全相同，p 与 `-logp` 使用 `3e-13` 检查，不用宽容差掩盖近常数退化。

最终正式测量在所有数值修复与低层默认 16 参数生效后进行；此后不再修改计算路径。新增回退次数纳入每次运行的实际工作计数。

## 复现与产物

脚本：[`benchmark_celloracle.py`](benchmark_celloracle.py)。紧凑报告：[`celloracle_summary.json`](results/celloracle_summary.json)、[`celloracle_saved.json`](results/celloracle_saved.json)。逐进程原始 JSON、所有输出数组、实际使用的输入/标准化矩阵、TFdict 与筛选后的真实边保留于：

`outputs/shared-optimization-round3/celloracle/attempt2/{summary,saved}/`（最终）；`attempt1/{summary,saved}/` 保留首轮结果。

在仓库上一级 `Cell/` 运行，使用已有运行环境；没有安装新依赖：

```bash
work/cellchat-optimization/runtime/env/bin/python Fast-algorithms/CellWorkflow/benchmarks/round3/benchmark_celloracle.py --no-save-coefs
work/cellchat-optimization/runtime/env/bin/python Fast-algorithms/CellWorkflow/benchmarks/round3/benchmark_celloracle.py --save-coefs
```

默认输出到 `outputs/shared-optimization-round3/celloracle/{summary,saved}/`，不会覆盖保留的 `attempt1/` 与 `attempt2/` 原始数组。`--baseline-root`、`--input`、`--prior`、`--runtime-extra`、`--output-dir`、`--summary` 可显式指定路径；`--repeats` 默认为 3。脚本从自己的冻结基线路径加载基线，不从当前环境里误导入优化包。

单测命令：

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONHASHSEED=21 work/cellchat-optimization/runtime/env/bin/python - <<'PY'
import sys
sys.path.insert(0, 'Fast-algorithms/CellOracle-Fast/src')
sys.path.append('work/new-methods/runtime')
import pytest
raise SystemExit(pytest.main(['-q', 'Fast-algorithms/CellOracle-Fast/tests']))
PY
```

这些结果只说明固定 800 细胞、2,000 基因切片及该真实先验上的 CPU bagging-ridge 行为。它不包含 CellOracle 的染色质先验构建、扰动模拟等完整生物分析流程，也不能推断更大数据、更多 TF、不同系统或 GPU 上的速度与内存。
