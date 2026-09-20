# 同一细胞对象上的新方法工作流

`run_workflow.py` 将同一份固定表达矩阵接到三个评分步骤，再把所有得分放到同一张细胞状态图上计算一致性。它用于验证这些步骤能共享对象、细胞顺序、基因顺序及图，而不是仅在同一个项目内独立运行几套软件。

```text
固定 expression（基因 × 细胞），只读取一次
  ├─ 同一 Hallmark 成员映射 → AddModuleScore 得分
  ├─ 同一 Hallmark 成员映射 → VAM 平方距离
  ├─ DoRothEA A/B/C         → VIPER aREA ES/NES
  └─ PCA 20维 + 精确 28近邻 → 一张共享细胞状态图

AddModuleScore / VAM distance / VIPER NES 各列拼接
  → 每列在细胞间平均并列排名
  → 在共享图上计算 VISION 一致性（1 - Geary C）
```

三个评分的生物学含义不同，不能把原始数值放在同一单位下比较，也不会汇总成一个「总活性」。这里只有局部计算步骤：VAM 没有随机背景、Gamma 校准和 p 值；VIPER 是直接作用于已保存表达值的 aREA，没有完整 VIPER 流程；VISION 只有一致性统计量，没有随机基因程序、显著性计算及报告。

图来自表达空间，不是切片空间。原有随机 800 细胞也没有在这里改成同一谱系，程序一致性可能包含细胞类型之间的差异。

## 运行

需要 Python、NumPy、SciPy、scikit-learn；入口直接导入仓库中四个算法包的 `src`，无需重复安装。`--fast-root` 默认定位到当前仓库 `Fast-algorithms`，可显式指定另一份算法目录。输入必须已在本机，脚本不下载或重新抽样。

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python Fast-algorithms/benchmarks/gse131907/new_methods/run_workflow.py \
  --slice outputs/cellchat-validation/_slices/gse131907_seed21_g2000_c800.npz \
  --gmt work/multi-algorithm-optimization/resources/h.all.v7.5.symbols.gmt \
  --network work/new-methods/source/dorothea_abc.tsv \
  --output outputs/new-methods-validation/workflow
```

输入 NPZ 使用 `expression`（基因 × 细胞）、`gene_names`、`cell_barcodes`，并保留可用的 `gene_indices`、`cell_indices`。Hallmark GMT 按精确基因名取交集，每个集合至少保留 2 个基因；两个程序评分共用同一份成员下标。DoRothEA TSV 需要 `tf / confidence / target / mor` 列，选择 A/B/C，每条边 `likelihood=1`，每个 TF 至少 20 个匹配靶基因。

AddModuleScore 使用 `nbin=24, ctrl=50, seed=1`。2000 基因分成 24 箱时不能不放回抽取 100 个对照，因此这里明确使用 50。NumPy 随机数与 Seurat R 不一致；本演示共享的是已经得到的评分和细胞顺序。

VAM 使用未居中的平方距离与样本方差（`n-1`），内部剔除常数及零均值基因。VIPER 按原版规则自动选择 `matrix` 或 `loop` 语义，实际分支记入清单。PCA 使用 `randomized, random_state=21`；精确近邻排除自身，之后使用 VISION 的距离转权重公式。这张图供所有列共用，不声称完全重现 VISION 默认近邻搜索。

## 输出

`results.npz` 不重复保存表达矩阵。主要字段如下：

| 字段 | 含义 |
|---|---|
| `gene_names / gene_indices` | 源输入的基因身份与顺序 |
| `cell_barcodes / cell_indices` | 源输入的细胞身份与顺序 |
| `hallmark_names / hallmark_member_indices / hallmark_member_offsets` | 共享的基因集名称与变长成员列表 |
| `addmodulescore_scores / vam_distances` | 细胞 × Hallmark 集合 |
| `viper_names / viper_es / viper_nes` | TF 名称；得分均为细胞 × TF |
| `score_names / score_methods / method_names / method_offsets` | 一致性向量的名称、方法及分段位置 |
| `consistency` | 每列平均并列排名后的 `1−Geary C` |
| `pca_coordinates / neighbor_indices / neighbor_weights / neighbor_distances` | 一张共用图；近邻下标从 0 开始 |

`consistency.tsv` 提供相同顺序的可读统计量；常数列的一致性为 NaN，与该统计量的零方差定义一致。VIPER ES 与 NES 在每个 TF 内只相差一个正比例因子，细胞排名一致，因此只将 NES 放入一致性计算，两个得分均保留供核查。

`manifest.json` 记录源路径、归一化说明、每个步骤的参数和范围、共同细胞轴及计时。计时仅是本次单次运行各阶段的实际墙钟时间，不能解释为系统加速比；各算法针对原版的性能对照见各自目录。

## 已完成的集成核验

仅运行固定 800 细胞、2000 基因这一档：49 个 AddModuleScore 程序、49 个 VAM 距离、21 个 TF 的 VIPER NES，共 119 列在同图上计算一致性。结果位于 `outputs/new-methods-validation/workflow/`。

`validate_workflow.py` 将该结果与各方法先前的独立运行比较，结果记录在同目录 `validation.json`：

- 源 `cell_barcodes / cell_indices / gene_names / gene_indices` 的值与顺序完全一致。
- Hallmark 名称和顺序一致；AddModuleScore、VAM 距离、VIPER ES/NES 与独立 Fast 结果的最大绝对差均为 0。
- VAM 距离与作者 R 距离阶段的最大绝对差为 `8.08e-12`。
- 图近邻及权重与独立 VISION 试验输入一致；一次拼接计算的一致性与每种评分单独在同图计算的结果差为 0。

这些检查验证共同对象和计算衔接，没有增加整套软件性能结论。

```bash
python Fast-algorithms/benchmarks/gse131907/new_methods/validate_workflow.py \
  --workflow outputs/new-methods-validation/workflow \
  --slice outputs/cellchat-validation/_slices/gse131907_seed21_g2000_c800.npz \
  --vision outputs/new-methods-validation/VISION/gse131907_g2000_inputs.npz \
  --vam outputs/new-methods-validation/VAM/g2000.scores.npz \
  --viper outputs/new-methods-validation/VIPER/g2000/fast_matrix_0/result.npz
```
