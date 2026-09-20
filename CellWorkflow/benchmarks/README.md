# 共享计算验证

基线为当前 Fast 包独立运行；组合路径使用相同输入和算法参数。每项实验按交替顺序运行两种路径，各启用三个新 Python 进程，CPU 线程数固定为 1。不要同时运行这些脚本，以免时间相互干扰。

三个脚本会将本仓库对应 `src` 目录加入 Python 搜索路径，无需逐个安装包。运行环境需要 NumPy、SciPy、threadpoolctl；测试另需 pytest。本次环境没有 Numba，未包含编译或预热。安装了 Numba 的环境可能走不同实现，报告会记录后端。

## 输入

- 原有 seed 21 的 GSE131907 800 细胞切片，保留全部细胞及顺序。NPZ 包含 `expression`、`counts`（genes × cells）、`gene_names`、`cell_barcodes`、`gene_indices`、`cell_indices`。对应 JSON 描述已有选择及归一化。
- Hallmark `h.all.v7.5.symbols.gmt`：与切片精确匹配，保留至少两个重叠基因的集合；各评分方法使用同一匹配子集，不按原集合大小再筛选。
- DoRothEA TSV：`tf/confidence/target/mor`，保留 A/B/C，likelihood 均为 1，aREA minsize 为 20。
- `programs` 还需要旧[工作流脚本](../../benchmarks/gse131907/new_methods/run_workflow.py)生成的 `results.npz`。它包含四个基因/细胞标识数组、`neighbor_indices`、`neighbor_weights`；脚本逐项验证它与表达切片的顺序一致。图是 PCA20、seed 21、Euclidean 28 近邻，排除自身，使用 VISION 距离权重。它是细胞状态图，不是组织空间图。

原始输入、图和输出数组不放进 Git。本目录 `results/` 只保存测量、参数和等价性汇总。以下命令在仓库根目录执行，按实际位置调整变量：

```bash
CELL_WORKSPACE=/Users/xiehongjie/Documents/Cell
CELL_PY="$CELL_WORKSPACE/work/cellchat-optimization/runtime/env/bin/python"
CELL_SLICE="$CELL_WORKSPACE/outputs/cellchat-validation/_slices/gse131907_seed21_g2000_c800.npz"
CELL_GMT="$CELL_WORKSPACE/work/multi-algorithm-optimization/resources/h.all.v7.5.symbols.gmt"
CELL_NETWORK="$CELL_WORKSPACE/work/new-methods/source/dorothea_abc.tsv"
CELL_OUTPUT="$CELL_WORKSPACE/outputs/shared-computation-validation"

"$CELL_PY" CellWorkflow/benchmarks/benchmark_programs.py \
  --slice "$CELL_SLICE" --gmt "$CELL_GMT" \
  --output "$CELL_OUTPUT/moments_g2000" \
  --report CellWorkflow/benchmarks/results/moments_g2000.json

"$CELL_PY" CellWorkflow/benchmarks/benchmark_ranking.py \
  --slice "$CELL_SLICE" --gmt "$CELL_GMT" --network "$CELL_NETWORK" \
  --arrays-dir "$CELL_OUTPUT/ranking" \
  --output CellWorkflow/benchmarks/results/ranking.json

"$CELL_PY" CellWorkflow/benchmarks/benchmark_network.py \
  --input "$CELL_SLICE" --genes 128 \
  --output-dir "$CELL_OUTPUT/network" \
  --summary CellWorkflow/benchmarks/results/network.json

"$CELL_PY" CellWorkflow/benchmarks/benchmark_programs.py --workload programs \
  --slice "$CELL_SLICE" --gmt "$CELL_GMT" --network "$CELL_NETWORK" \
  --graph "$CELL_WORKSPACE/outputs/new-methods-validation/workflow/results.npz" \
  --output "$CELL_OUTPUT/programs_g2000" \
  --report CellWorkflow/benchmarks/results/programs_g2000.json
```

2000/10000 基因是两个已有切片，不重新抽样细胞。复现 10000 基因的统计/排名实验时，将 `--slice` 改为 `gse131907_seed21_g10000_c800.npz`，并改用独立的输出路径和报告名。

## 计时与检查

计时包含每组算法及共享准备本身，不含导入、读取、集合/先验匹配和输出写入。`programs` 包含一次图的稀疏表示准备及全部得分/一致性计算；不包含原始计数归一化、PCA 或近邻搜索。两种路径使用同一张图，不能把避免重复建图算成本次速度收益。

内存为计算完成、输出写入之前的整个进程 `ru_maxrss`，包含 Python、库和输入加载，不是算法单独分配量。macOS 返回字节；Linux 的 KiB 转成字节。报告中同时保留各次运行值，不据单次小幅差别外推大规模内存效果。

排序脚本观测真实 `np.argsort` 调用，统计完整基因轴上的排序向量数。统计脚本观测实际执行均值、方差、标准化的函数调用，数值不代表物理遍历次数。网络脚本观测 CPM、建网、PCR 子网络和张量分解调用。

得分和下游统计逐项比较，并保留原始输出数组。网络使用现有批量多敲除基线；不会在每个 KO 重建野生型网络来放大收益。128 基因及前后各 400 细胞只用于计算验证，不代表生物学分组或全转录组分析。

组合测试可在安装本目录各组合依赖后运行：

```bash
python -m pytest CellWorkflow/tests -q
```

各算法包的测试应分别运行，因为它们各有自己的 `conftest.py` 及可选 R/Numba 测试依赖。
