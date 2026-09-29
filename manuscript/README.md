# Manuscript 文件与结果来源

主稿为 [draft_zh.md](draft_zh.md)。2026-09-29 根据仓库根 README、各包 README、现有逐图工作簿，以及共享计算三轮的最终 JSON 重写。此次仅改写文稿和整理来源，没有重新运行算法实验，也没有生成新的性能测量。

## 正文结构与比较基线

正文沿用批量计算、按公式保留汇总量、流式与分块、中间结果复用四类优化，将贡献从单个方法扩展到多方法组合。各组实验分别报告：

| 正文内容 | 比较对象 | 当前仓库中的依据 |
|---|---|---|
| 作者主对照、消融、输出差异和规模阶梯 | 指定作者函数与论文改写实现，或明确标注的内部消融 | 下表中的逐图工作簿、各包 README 的 `paper-benchmark` 段落 |
| 表 3：跨方法共享 | 同版本 Fast 独立调用 → 共享调用 | [结果说明](../共享计算验证结果.md)、[复现说明](../CellWorkflow/benchmarks/README.md)、[最终 JSON](../CellWorkflow/benchmarks/results/) |
| 表 4：第二轮 | 冻结旧 Fast → 第二轮实现 | [结果说明](../第二轮优化验证.md)、[复现说明](../CellWorkflow/benchmarks/round2/README.md)、[最终 JSON](../CellWorkflow/benchmarks/round2/results/) |
| 表 5：第三轮 | 完整第二轮工作树 → 第三轮实现 | [结果说明](../第三轮优化记录.md)、[复现说明](../CellWorkflow/benchmarks/round3/README.md)、[最终 JSON](../CellWorkflow/benchmarks/round3/results/) |
| 表 6：单包版本更新 | 各包指定旧 Fast → 新 Fast，每侧单次测量 | [CellChat](../CellChat-Fast/README.md)、[WGCNA](../WGCNA-Fast/README.md)、[Arboreto](../Arboreto-Fast/README.md) |

第三轮采用修复后完整重测的 `cistarget.json`、`celloracle_summary.json`、`celloracle_saved.json` 和 `prior.json`。`attempt1` 文件保留失败尝试，不能与最终测量混合取最优值。第三轮基线须按该轮 README 应用第二轮补丁重建。

## 正文图号与原文件

现有 `fig1_schematic.xlsx` 只有示意图说明，没有对应图像。重写稿以表 1 说明共享对象，现有六张结果图连续编号为图 1–6；为保留文件追溯，图片、PDF、工作簿及原绘图脚本不改名。

| 新正文编号 | 内容 | 原图片 | 原数据 |
|---|---|---|---|
| 图 1 | 作者主对照时间比与内存比 | [fig2_time_memory.png](figures/fig2_time_memory.png) | [fig2_time_memory.xlsx](data/fig2_time_memory.xlsx) |
| 图 2 | 四类优化对应关系 | [fig3_operator_occupancy.png](figures/fig3_operator_occupancy.png) | [fig3_operator_occupancy.xlsx](data/fig3_operator_occupancy.xlsx) |
| 图 3 | 消融 | [fig4_ablation.png](figures/fig4_ablation.png) | [fig4_ablation.xlsx](data/fig4_ablation.xlsx) |
| 图 4 | 输出差异与排序相关 | [fig5_error.png](figures/fig5_error.png) | [fig5_error.xlsx](data/fig5_error.xlsx) |
| 图 5 | 规模阶梯 | [fig6_scale.png](figures/fig6_scale.png) | [fig6_scale.xlsx](data/fig6_scale.xlsx) |
| 图 6 | scTenifold README 历史阶梯 | [fig7_tenifold_readme.png](figures/fig7_tenifold_readme.png) | [fig7_tenifold_readme.xlsx](data/fig7_tenifold_readme.xlsx) |

## 本次修正的解释

- 作者主对照的肺腺癌数据为自测、未发表材料，与公开 GSE131907 的共享实验分开。
- 作者规模阶梯的核时间阈值为 180 秒，Fast 为 900 秒；完成规模差不能解释为相同预算下的能力提升。部分作者运行已写出时间，只因超过阈值记为删失。
- GRNBoost2 的早停评价量不同，不能只归因于随机数。scTenifoldNet 比较的是双方对距离施加相同下限后计算的 Z 分数。
- cisTarget 已有真实数据库全部 motif 轴的旧/新 Fast 比较；VISION 也有真实固定图的上游 C++ 短验证。主基准中的小型或合成测试不代表仓库当前全部证据。
- 当前 NMF 已有固定步数 Brunet 更新；Arboreto 已有单层树桩、GENIE3 和 GRNBoost2 入口。根 README 和部分历史报告中较窄的范围说明不能覆盖各包后续内容。
- 图 4 中 CSOmap 含复制与扰动后的扩展输入，标题改为“已测输入”，不把全部点称为真实独立样本。

## 当前文件与复现限制

当前目录没有原稿引用的 `data/results_source.xlsx`，仓库也没有各包链接的完整 `benchmarks/paper_benchmark/` 驱动。原 [make_result_figures.py](figures/make_result_figures.py) 仍指向原 Linux 实验机上的 `/root/data/outputs/paper-benchmark/`，不能仅凭当前目录直接重建全部原始记录。现有逐图工作簿足以检查已绘入值，但不能替代完整运行日志。

原始细胞矩阵、数据库和大数组按各实验 README 保存在仓库外，本文没有重新下载或重跑。待以统一工作负载开展的跨机型实验也没有写成已完成结果。既有图和工作簿本次未改动。

一个尚需回查原始运行记录的小差异：GENIE3 的工作簿 Fast RSS 为 163.7695 MiB，而包 README 三次 KiB 的中位数换算为 164.3086 MiB；重写稿未将该内存值作为正文结论。两侧其他指标仍按其明确来源分别使用。
