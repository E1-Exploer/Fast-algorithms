# CellWorkflow

在同一批细胞和基因上组合已有 Fast 包，显式复用中间结果。各算法保留自己的排名、归一化和网络后处理规则；不使用全局缓存。

| 模块 | 组合入口 / 独立运行基线 | 复用内容 |
|---|---|---|
| `cellworkflow.moments` | `run_moment_bundle` / `run_moment_separate` | AddModuleScore、VAM、GSVA z-score/PLAGE 的基因均值、方差与标准化表达 |
| `cellworkflow.ranking` | `run_rank_bundle` / `run_rank_separate` | AUCell、ssGSEA、VIPER aREA 的一次表达排序，并分别派生各自的并列排名 |
| `cellworkflow.network` | `run_network_workflow` / `run_network_separate` | scTenifoldNet 的 X 组建网、张量去噪结果供 scTenifoldKnk 多基因敲除复用 |

`cellworkflow.programs.run_program_workflow` 进一步将统计、排名两组得分送入同一个 VISION `GearyGraph`。`shared=False` 使用独立算法基线；两种路径均只准备一张图。

独立运行基线调用当前已优化的算法包。网络基线也使用已有批量敲除接口，避免把逐个敲除重复建网作为比较对象。

## 安装

在仓库根目录执行。先安装组合包，再按所用模块安装同仓库的算法包；这些组合模块不会在顶层自动导入。

```bash
python -m pip install -e ./CellWorkflow

# moments
python -m pip install -e ./AddModuleScore-Fast -e ./VAM-Fast -e ./GSVA-Fast

# ranking
python -m pip install -e ./AUCell-Fast -e ./GSVA-Fast -e ./VIPER-Fast

# network
python -m pip install -e ./scTenifoldNet-Fast -e ./scTenifoldKnk-Fast

# programs：先安装 moments、ranking 的依赖，再安装 VISION
python -m pip install -e ./VISION-Fast
```

## 使用约定

统计和排序组合均接收 **genes × cells** 表达矩阵，基因集使用同一行顺序的整数下标。输入表达层、完整基因背景和细胞顺序必须一致。

```python
from cellworkflow.moments import run_moment_bundle

# expression: genes × cells；gene_sets: 各基因集的行下标数组
scores = run_moment_bundle(expression, gene_sets, seed=21)
```

统计组合返回的得分均为 programs × cells。VAM 要求有限、非负表达；复用方差的求和次序与独立版本可能有浮点差异。PLAGE 分解的符号不唯一。

排序组合还接收 `viperfast.AreaPlan`，其基因顺序须与表达矩阵一致。返回 `auc`（cells × sets）、`ssgsea`（sets × cells）、`viper_es` 和 `viper_nes`（regulators × cells）。`work` 记录共享路径实际执行的排序次数和覆盖细胞数。默认分块大小为 64，`n_jobs=1`。

网络组合接收 X/Y 两组 genes × cells 计数、共同且唯一的基因名和敲除基因列表。必须显式指定 `pcnet_q`、`td_n_decimal`，因为两个原包的默认设置不同。共享的是后处理之前的网络；比较和敲除各自保留对称化、方向和转置规则。

## 验证范围

`tests/` 检查组合结果与独立运行结果的一致性、并列排名和分块规则，以及实际减少的建网调用。网络测试中，CPM、建网、张量分解均由三次降到两次。

已完成 GSE131907 同一批 seed 21、800 细胞的比较：统计和排名覆盖 2000/10000 基因；网络为明确缩小到 128 基因、两组各 400 细胞的计算验证；另有 2000 基因的评分→固定图一致性组合。结果包括逐方法数值误差、真实调用次数、时间和进程峰值内存，详见[共享计算验证结果](../共享计算验证结果.md)和[复现说明](benchmarks/README.md)。减少重复计算并不保证每个规模都降低峰值内存。

完整方法范围及不能共享的计算见[统一计算方法图谱](../统一计算方法图谱.md)。
