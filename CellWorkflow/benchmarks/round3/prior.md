# scTenifoldNet：稀疏保存真实先验边

本轮把两列先验边表直接保存成边下标和重复次数，省去仅用于筛边的 `基因数 × 基因数` 稠密先验矩阵。PCR 系数和全局分位数仍按原算法计算，没有把完整 GRN 推断改成稀疏算法。

## 基线与改动

基线是 `/Users/xiehongjie/Documents/Cell/work/shared-optimization-round3/baseline`：第三轮开始前冻结的完整第二轮工作树，包含当时尚未提交的第二轮修改。**单独的 Git `adb0d82` 不代表本轮基线。** 该目录旁的 `baseline-provenance.txt`、`baseline-status.txt` 和 `baseline-tracked.patch` 记录冻结状态。

修改集中在 [pcnet.py](../../../scTenifoldNet-Fast/src/sctenifoldfast/pcnet.py) 和 [networks.py](../../../scTenifoldNet-Fast/src/sctenifoldfast/networks.py)：

- 内部 `_PriorEdges` 解析真实边表，只保留输入基因集合中的边，并逐条累加重复边次数。`_IndexedPrior` 按当前表达基因的顺序映射为行、列和次数，空间随保留边数增长。
- 系数先清对角、按原参数对称化及缩放，再保存先验位置的 `次数 × 原值`；沿用同一全局分位数过滤，最后按原公式恢复先验值并再次清对角。原值为零时，不强行增加边；重复边也不简化为布尔标记。
- `make_networks` 只解析先验一次，每次重采样仍按真实保留基因重新映射。尤其不能直接拿完整基因表的最后一处同名位置，替代过滤后基因表的最后一处同名位置。
- 公开 `prior_mask_from_edges` 仍返回原稠密矩阵；公开 `apply_prior_soft_constraint`、显式稠密先验、采样顺序、PCR、阈值、缩放/对称化顺序、并行调度预算均保持原语义。没有新增哈希、缓存失效检查或访问门禁。

稠密先验在没有先验边的位置仍会执行 `0 × 原值`。内部稀疏路径也保留其 `NaN/Inf` 行为，避免只在正常有限数上看似一致。正常 PCR 的有限值结果不因这项处理改变。

## 输入与比较范围

使用已有 `/Users/xiehongjie/Documents/Cell/outputs/cellchat-validation/_slices/gse131907_seed21_g2000_c800.npz`，固定 seed 21 的同一批 **2000 基因、800 细胞**，不重新选细胞、不扩大样本。输入使用原文件的 `counts`，基因和细胞名称、原索引也一起保存比较。

真实先验来自已有 `/Users/xiehongjie/Documents/Cell/work/new-methods/source/dorothea_abc.tsv`，取 A/B/C 置信等级的 TF–target 两列；没有添加随机边、人工重复边或额外权重。表中 13,223 行在这 2000 基因中保留 **460 条不同边、32 个 TF、274 个目标基因**，没有实际重复边或自环；重复边及对角语义另外由单元测试验证。`mor` 和置信等级不作为系数权重，因为当前 scTenifoldNet 接口接收的是边关联次数。DoRothEA 是通用人类先验，不代表该肺癌样本独有的调控关系。

[benchmark_prior.py](benchmark_prior.py) 比较三个范围：

1. **过滤部分**：从基线产生的同一份 2000×2000 PCR 系数开始，计时包括先验解析、缩放、全局阈值及恢复；不包括 PCR 构建。
2. **单次 pcnet**：同一 2000×800 原矩阵，secular 后端，3 个主成分，`q=0.9`、`scale_scores=True`、`symmetric=False`，包含 PCR 和先验过滤。
3. **三次网络重采样**：2000 基因、固定原 800 细胞，seed 21 从其列中有放回抽取 400 列，每次 3 个主成分，其他参数相同；返回 CSR 网络。只有先验解析共享，不共享不同采样的 PCR 结果。

每项每臂 **3 次独立新进程**，交替顺序，所有数值线程及采样任务线程均为 1，没有热身。计时排除导入、读取数据、过滤项系数准备和结果保存。峰值 RSS 包含导入和输入读取，在序列化之前记录，不等于单个计算数组的大小。

## 验证与结果

正式结果来自 [prior.json](results/prior.json)，每格为三次独立进程的中位数；测量期间其他优化任务暂停 CPU 工作。Python 3.12.14、NumPy 2.5.3、SciPy 1.18.1、OpenBLAS 0.3.34，实际记录的 BLAS/OpenMP 线程数均为 1。

| 范围 | 基线时间 → 当前时间 | 时间倍率 | 基线峰值 RSS → 当前峰值 RSS | RSS 降幅 |
| --- | --- | --- | --- | --- |
| 先验解析及系数过滤 | 0.04863 → 0.04164 秒 | 1.168× | 220.61 → 183.00 MiB | 17.0% |
| 完整单次 pcnet | 0.59536 → 0.59817 秒 | 0.995× | 295.61 → 266.73 MiB | 9.8% |
| 三次网络重采样 | 0.78232 → 0.74978 秒 | 1.043× | 321.50 → 286.27 MiB | 11.0% |

完整单次 pcnet 本次慢约 0.5%，应视为速度基本持平，不能借用过滤部分的 1.168× 宣称完整 GRN 同幅加速。三次重采样的收益也较小；本轮最清楚的收益是减少额外先验存储。

全部 **18 次正式运行**的结果与第一份基线逐元素相同，最大绝对差为 **0**。三次重采样还逐项核对 CSR 行指针、列下标、权重及矩阵形状；所有基因名、细胞条码和原索引相同。过滤和单次 pcnet 的稠密先验创建次数为 **1 → 0**；三次网络重采样为 **3 → 0**，先验解析次数为 **3 → 1**。最大单份稠密先验数组为 **32,000,000 字节**，当前行/列/权重数组合计 **11,040 字节**（460×3×8）。这不是整体内存的等比例缩减；共享名称边表还占有 Python 对象和权重数组，RSS 已包括这些开销。

单元测试已通过 **63 passed / 3 skipped**；跳过项不视为通过 R 官方软件验证。[test_sparse_prior.py](../../../scTenifoldNet-Fast/tests/test_sparse_prior.py) 覆盖重复边、重复基因名、零值、对角、过滤关闭、不同缩放/对称化设置、缺失边、非有限值、稠密兼容及重采样只解析一次。

脚本会记录实际稠密先验矩阵数量、解析次数、映射边数及最大下标/权重数组字节，比较每个元素、CSR 行指针/列下标/权重和所有输入标识。边数组字节不包括 Python 名称对象；整体内存以 RSS 为准。

## 尝试记录与复现

首次正式运行三组全部成功，没有失败的性能运行，也没有根据性能结果挑选数据、追加择优测量或改变阈值。实现时否决了“在完整基因表中只映射一次整数下标”的做法：重采样过滤及重复基因名会改变有效映射；因此共享的是解析后的名称边表。公开稠密函数没有被替换，避免改变调用者依赖的返回类型。

这些数字只覆盖指定数据、真实通用先验和上述参数，不代表完整 scTenifoldNet 差异网络流程、scTenifoldKnk 全流程或所有规模。PCR 系数输出、全局分位数与保留的多个网络仍可能占主要内存；稠密先验输入也不会获得本轮边表表示的收益。

在 `Fast-algorithms` 根目录执行：

```sh
/Users/xiehongjie/Documents/Cell/work/cellchat-optimization/runtime/env/bin/python \
  CellWorkflow/benchmarks/round3/benchmark_prior.py \
  --baseline /Users/xiehongjie/Documents/Cell/work/shared-optimization-round3/baseline
```

报告保存到 `CellWorkflow/benchmarks/round3/results/prior.json`；准备系数、每次运行测量及输出数组保存到 `/Users/xiehongjie/Documents/Cell/outputs/shared-optimization-round3/prior`。源码和参数在两臂之间固定，只切换上述冻结基线与当前包。
