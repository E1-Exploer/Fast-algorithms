# 补充信息 / Supplementary information

scLazy: computing only what is read — batching, blocking and reuse of intermediate results in single-cell analysis

本文件只索引扩展数据中单独成文件的图和表。扩展数据表 5–10 印在正文中。

## 扩展数据表 1–3

**扩展数据表 1–3。官方实现核窗口的六类时间构成。** 线程上限 1，800×2,000，Hallmark；柱为该次剖面样本的比例，六类之和为 100%。Rprof 的实际采样间隔为 0.010 秒。

**Extended Data Tables 1–3. Composition of kernel-window time in the official implementations.** Thread limit 1, 800×2,000, Hallmark; the bars are the share of that profile's samples and the six classes sum to 100%. The effective Rprof sampling interval was 0.010 s.

图文件：`manuscript/figures/figS1_e3_profile.png`

来源表：`manuscript/data/ed_tables1-3_e3_profile.xlsx`

| 工作表 | 内容 |
| --- | --- |
| S1_六类构成 | 扩展数据表 1。800×2,000 上六类时间与占比 |
| S2_插桩 | 扩展数据表 2。剖面墙钟与已有未插桩中位核时间 |
| S3_基因轴 | 扩展数据表 3。250、2,000、10,000 基因上的可复用占比 |
| S3_细胞轴 | 同一扩展数据表的细胞轴。10^5 列为冻结 800 列的重复 |

## 扩展数据表 4

跨机型复现。14 种机型配置，小、中、大三档。不与正文图 3、表 9 的线程上限 1 中位数横向比较。

文件：`manuscript/data/ed_table4_cross_machine.xlsx`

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
