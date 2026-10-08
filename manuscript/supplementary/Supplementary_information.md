# 补充信息 / Supplementary information

scLazy: computing only what is read — batching, blocking and reuse of intermediate results in single-cell analysis

本文件只索引补充图和补充表。正文图 1–图 9 及其来源表在 `manuscript/figures/` 与 `manuscript/data/`，文件名与图号一致。

## 补充图 S1

**补充图 S1. 官方实现核窗口的六类时间构成。** 线程上限 1，800×2,000，Hallmark；柱为该次剖面样本的比例，六类之和为 100%，明细见补充表 S1–S3。Rprof 的实际采样间隔为 0.010 秒。

**Figure S1. Composition of kernel-window time in the official implementations.** Thread limit 1, 800×2,000, Hallmark; the bars are the share of that profile's samples and the six classes sum to 100%, with details in Tables S1–S3. The effective Rprof sampling interval was 0.010 s.

图文件：`manuscript/figures/figS1_e3_profile.png`

来源表：`manuscript/data/figS1_e3_profile.xlsx`

| 工作表 | 内容 |
| --- | --- |
| S1_六类构成 | 补充表 S1。800×2,000 上六类时间与占比 |
| S2_插桩 | 补充表 S2。剖面墙钟与已有未插桩中位核时间 |
| S3_基因轴 | 补充表 S3。250、2,000、10,000 基因上的可复用占比 |
| S3_细胞轴 | 同一补充表的细胞轴。10^5 列为冻结 800 列的重复 |

## 补充表 S4

跨机型复现。13 种机型配置，小、中、大三档。不与正文图 3、表 9 的线程上限 1 中位数横向比较。

文件：`manuscript/data/table_S4_cross_machine.xlsx`

| 工作表 | 内容 |
| --- | --- |
| S4汇总 | 各算法各档的方向汇总 |
| S4明细 | 逐机型原始记录 |
| CellOracle逐机 | CellOracle 逐机型 |
| 规模 | 各算法三档的细胞数与基因数 |
| 截断 | 未纳入或低于请求档的记录 |

## 不并入图 3 的线程扫描

singscore 与 GSVA z-score 在两个子集上的线程上限 1、4、16。正文单独报告，不进入图 3。

文件：`manuscript/data/supplement_threads_singscore_gsva.xlsx`
