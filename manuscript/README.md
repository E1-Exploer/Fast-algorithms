# Manuscript 文件与结果来源

主稿为 [draft_zh.md](draft_zh.md)。摘要、结果与讨论已按实测范围改过口径；数据与代码可用性按图号指向本目录文件。图 1 为提供的 [fig1_workflow.pptx](figures/fig1_workflow.pptx)，图 2 仍为提供的 [fig2_operators.pptx](figures/fig2_operators.pptx)。

## 正文结构与比较基线

正文沿用批量计算、按公式保留汇总量、流式与分块、中间结果复用四类优化，将贡献从单个方法扩展到多方法组合。各组实验分别报告：

| 正文内容 | 比较对象 | 当前仓库中的依据 |
|---|---|---|
| 作者主对照、消融、输出差异和规模阶梯 | 指定作者函数与论文改写实现，或明确标注的内部消融 | 下表中的逐图工作簿、各包 README 的 `paper-benchmark` 段落 |
| 表 4：跨方法共享 | 同版本 Fast 独立调用 → 共享调用 | [结果说明](../共享计算验证结果.md)、[复现说明](../CellWorkflow/benchmarks/README.md)、[最终 JSON](../CellWorkflow/benchmarks/results/) |
| 扩展数据表 6：第二轮 | 冻结旧 Fast → 第二轮实现 | [结果说明](../第二轮优化验证.md)、[复现说明](../CellWorkflow/benchmarks/round2/README.md)、[最终 JSON](../CellWorkflow/benchmarks/round2/results/) |
| 扩展数据表 7：第三轮 | 完整第二轮工作树 → 第三轮实现 | [结果说明](../第三轮优化记录.md)、[复现说明](../CellWorkflow/benchmarks/round3/README.md)、[最终 JSON](../CellWorkflow/benchmarks/round3/results/) |
| 扩展数据表 8：单包版本更新 | 各包指定旧 Fast → 新 Fast，每侧单次测量 | [CellChat](../CellChat-Fast/README.md)、[WGCNA](../WGCNA-Fast/README.md)、[Arboreto](../Arboreto-Fast/README.md) |

第三轮采用修复后完整重测的 `cistarget.json`、`celloracle_summary.json`、`celloracle_saved.json` 和 `prior.json`。`attempt1` 文件保留失败尝试，不能与最终测量混合取最优值。第三轮基线须按该轮 README 应用第二轮补丁重建。

## 正文图号与文件

来源表已按正文图号命名。图 1 与图 2 是示意图，没有数值来源表。

| 正文编号 | 内容 | 图片 | 数据 |
|---|---|---|---|
| 图 1 | 跨方法共享与四类优化的位置 | [fig1_workflow.png](figures/fig1_workflow.png) | 示意图；可编辑源 [fig1_workflow.pptx](figures/fig1_workflow.pptx) |
| 图 2 | 四个求值优化 | [fig2_operators.png](figures/fig2_operators.png) | 四页源文件 [fig2_operators.pptx](figures/fig2_operators.pptx)；同目录 [fig2_operators.pdf](figures/fig2_operators.pdf) |
| 图 3 | 时间比与内存比 | [fig3_time_memory.png](figures/fig3_time_memory.png) | [fig3_time_memory.xlsx](data/fig3_time_memory.xlsx) |
| 图 4 | 四类优化对应关系 | [fig4_operator_occupancy.png](figures/fig4_operator_occupancy.png) | [fig4_operator_occupancy.xlsx](data/fig4_operator_occupancy.xlsx) |
| 图 5 | 消融 | [fig5_ablation.png](figures/fig5_ablation.png) | [fig5_ablation.xlsx](data/fig5_ablation.xlsx) |
| 补充图 S1 | 官方核窗口六类时间构成 | [figS1_e3_profile.png](figures/figS1_e3_profile.png) | [figS1_e3_profile.xlsx](data/figS1_e3_profile.xlsx)；六类计数为扩展数据表 1–3，[ed_tables1-3_e3_profile.xlsx](data/ed_tables1-3_e3_profile.xlsx) |
| 图 6 | 输出差异与排序相关 | [fig6_error.png](figures/fig6_error.png) | [fig6_error.xlsx](data/fig6_error.xlsx) |
| 图 7 | 规模阶梯 | [fig7_scale.png](figures/fig7_scale.png) | [fig7_scale.xlsx](data/fig7_scale.xlsx) |
| 图 8 | scTenifold README 历史阶梯 | [fig8_tenifold_readme.png](figures/fig8_tenifold_readme.png) | [fig8_tenifold_readme.xlsx](data/fig8_tenifold_readme.xlsx) |
| 图 9 | 智能体端到端核时间与峰值内存 | [fig9_agent_e2e.png](figures/fig9_agent_e2e.png) | [fig9_agent_e2e.xlsx](data/fig9_agent_e2e.xlsx)，即扩展数据表 10。同目录另有 [fig9_agent_e2e.pdf](figures/fig9_agent_e2e.pdf) |
| 表 11 | 同一五个请求的进程墙钟 | 无图 | [table11_agent_process_wall.xlsx](data/table11_agent_process_wall.xlsx)。A/B 为进程 Elapsed，C 沿用原官方运行，不含模型推理 |
| 图 10 | 跨机型大档方向与 Fast 相对用时 | [fig10_cross_machine.png](figures/fig10_cross_machine.png) | [fig10_cross_machine.xlsx](data/fig10_cross_machine.xlsx)，数值取自扩展数据表 4，没有新测量。同目录另有 [fig10_cross_machine.pdf](figures/fig10_cross_machine.pdf) |

扩展数据表 4 为 [ed_table4_cross_machine.xlsx](data/ed_table4_cross_machine.xlsx)。singscore 与 GSVA z-score 的线程上限 1/4/16 为 [supplement_threads_singscore_gsva.xlsx](data/supplement_threads_singscore_gsva.xlsx)，不并入图 3。旧文件名的工作簿仍留在 `data/`，正文引用的是上表中的图号文件名。

## 仓库备注

下列条目是数据来源说明，不是对当前中英对照正文的改写。

- 作者主对照的肺腺癌数据为自测、未发表材料，与公开 GSE131907 的共享实验分开。
- 作者规模阶梯的核时间阈值为 180 秒，Fast 为 900 秒；完成规模差不能解释为相同预算下的能力提升。部分作者运行已写出时间，只因超过阈值记为删失。
- GRNBoost2 的早停评价量不同，不能只归因于随机数。scTenifoldNet 比较的是双方对距离施加相同下限后计算的 Z 分数。
- cisTarget 已有真实数据库全部 motif 轴的旧/新 Fast 比较；VISION 也有真实固定图的上游 C++ 短验证。主基准中的小型或合成测试不代表仓库当前全部证据。
- 当前 NMF 已有固定步数 Brunet 更新；Arboreto 已有单层树桩、GENIE3 和 GRNBoost2 入口。根 README 和部分历史报告中较窄的范围说明不能覆盖各包后续内容。
- 图 6 中 CSOmap 含复制与扰动后的扩展输入，标题为“已测输入”，不把全部点称为真实独立样本。

## 当前文件与复现限制

`data/results_source.xlsx` 在目录中。仓库没有各包链接的完整 `benchmarks/paper_benchmark/` 驱动。原 [make_result_figures.py](figures/make_result_figures.py) 仍指向 `/root/data/outputs/paper-benchmark/`。本次没有运行该脚本做全图重建，以免改写 singscore / GSVA 的 1/4/16 线程行或放宽图 3 对 GRNBoost2 与 scTenifold 的排除。现有逐图工作簿足以核对已绘入值，但不能替代完整运行日志。

原始细胞矩阵、数据库和大数组按各实验 README 保存在仓库外，本文没有重新下载或重跑。跨机型结果写在正文最后一节和扩展数据表 4，协议与图 3、表 9 的线程上限 1 中位数不同，两组数字不横向比较。旧文件名的结果图仍留在 `figures/`，正文引用的是上表中的新文件名。

一个尚需回查原始运行记录的小差异：GENIE3 的工作簿 Fast RSS 为 163.7695 MiB，而包 README 三次 KiB 的中位数换算为 164.3086 MiB；重写稿未将该内存值作为正文结论。两侧其他指标仍按其明确来源分别使用。
