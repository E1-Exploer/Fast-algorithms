# GSE131907：固定输入的官方、旧版与优化版验证

本目录按项目根目录 `ChatGPT任务提示词_GSE131907.md` 的 CellChat 部分执行。
主数据只有真实 `GSE131907_Lung_Cancer_raw_UMI_matrix.rds`，字节数为
642624916。没有合成数据，也没有借用其它机器的结果。

## 固定条件

- 原始 RDS 实测为 `data.frame`，29634 基因 × 208506 细胞。它是整数列，
  不是 `dgCMatrix`。完整整数载荷约 24.7 GB，超过本次可用物理内存预算。
  `extract_rds.py` 顺序解压 XDR 列，丢弃未选列，只保留一次抽出的 800 列，
  同时读取末尾的基因名、细胞名与 class 属性。没有全表 `readRDS` 或全表 dense。
- 抽细胞：`numpy.random.default_rng(21).choice(..., 800, replace=False)`，只执行一次。
- 基因：在同一批 800 细胞上按原始 UMI 均值降序；相等时保留原始顺序；
  2000 基因档与 10000 基因档嵌套。
- 归一化：按全部 29634 个基因计算每细胞总 UMI，
  `log1p(counts / library_size * 10000)`，再按每个完整切片的最大值缩放。
  必要基因筛选发生在这个缩放之后。官方函数内部再次除以 1，不改变输入值。
- 聚类：同一 2000 基因切片做每基因标准差缩放、截断至 [-10,10]、
  完整 SVD 的 30 主成分、无向 15NN 图、Louvain `seed=21`；两档共用九群标签。
  原始 RDS 只有表达，没有附带群注释。
- `CellChatDB.human` 的配体、受体与切片基因取交集；复合物要求所有亚基存在；
  辅助因子依官方规则与已有基因取交集。保留数据库原顺序。
  2000 基因档 32 对 LR，10000 基因档 430 对 LR。
- 算法置换种子为 `seed.use=1` / `seed=1`，与抽样及聚类的 21 分开记录；
  `nboot=100`、`triMean`、`Kh=0.5`、`n=1`、不启用群比例或空间修正。

## 脚本顺序

1. `extract_rds.py --input SOURCE_RDS --out SLICE_DIR --memory-bytes HW_MEMSIZE`
2. `Rscript --vanilla export_db.R OFFICIAL_DB_RDA SLICE_DIR/CellChatDB.human.json`
3. `prepare_slices.py --slice-dir SLICE_DIR --db-json SLICE_DIR/CellChatDB.human.json`
4. `Rscript --vanilla write_slice_rds.R SLICE_DIR/gse131907_seed21_g2000_c800 SLICE_DIR/gse131907_seed21_g10000_c800`
5. `run_suite.py --python PY --rscript RS --source CURRENT_SOURCE --baseline ARCHIVED_SOURCE --db OFFICIAL_DB_RDA --output-root OUT_ROOT --repeats 1`

抽样与切片脚本拒绝覆盖现有文件，复验应直接复用保存的 NPZ 与 RDS。
RDS 由相同二进制双精度矩阵写出；每档开始前将 RDS 回读输出与 NPZ 逐值核对。
完整概率与 p 值均保存；R 的 `(source,target,LR)` 列主序明确转换为 Python 的
`(LR,source,target)`，并检查细胞群与 LR 顺序。

本次解释器在项目下 `work/cellchat-optimization/runtime/env/bin/`。
官方 R 包加载需在允许读取系统核心数的环境执行；受限沙箱中 NMF 依赖的
`parallel::detectCores()` 会收到 NA。这不是 CellChat 算法错误。

复验时**直接复用现有切片**，只把结果写入新目录。先将下方占位路径替换为
实际位置，再在包根目录执行。切片、旧版快照和 R/Python 环境不随源码上传。该命令
不会再抽样、重新聚类或重选 LR：

```bash
CELLCHAT_PY=/path/to/python
CELLCHAT_RS=/path/to/Rscript
CELLCHAT_SOURCE="$PWD"
CELLCHAT_BASELINE=/path/to/archived/CellChat-Fast-0.3.1
CELLCHAT_DB=/path/to/official/CellChat/data/CellChatDB.human.rda
CELLCHAT_SLICES=/path/to/existing/_slices
CELLCHAT_RESULTS=/path/to/new/cellchat-validation-rerun

"$CELLCHAT_PY" benchmarks/gse131907/run_suite.py \
  --python "$CELLCHAT_PY" \
  --rscript "$CELLCHAT_RS" \
  --source "$CELLCHAT_SOURCE" \
  --baseline "$CELLCHAT_BASELINE" \
  --db "$CELLCHAT_DB" \
  --slice-dir "$CELLCHAT_SLICES" \
  --output-root "$CELLCHAT_RESULTS" \
  --repeats 1
```

若新目录已有对应 arm 结果，程序会拒绝覆盖，应换一个新的结果目录。
统计汇总可用 `summarize.py --output-root NEW_OUT --source CURRENT_SOURCE --slice-dir EXISTING_SLICES`。
环境原始记录与源版本文件应同时复制到新的结果目录。

## 运行与计时

每次只跑一个 arm，每个 arm 启动全新子进程。官方默认单个 future worker；
Fast 使用本机逻辑核心数的 bootstrap 线程。BLAS/OMP 限制为 1 仅设在子进程，
避免额外嵌套线程。未全局设置这些变量。

官方计 `CellChat::computeCommunProb` 的 `proc.time()[["elapsed"]]`；Fast 计
`commun_prob` 的 `time.perf_counter()`。输入/数据库/包加载、构造对象和保存结果
均在计时外。峰值 RSS 来自 macOS `/usr/bin/time -l`，口径为整个新子进程，
包括运行时、载入数据和算法；因此不能称为纯算法额外内存。

`baseline` 是修改前 0.3.1 源码快照；`fast_all` 是 0.3.2。
本轮验证时使用归档源码，没有 Git 仓库，因此原始结果 `commit=null` 并记录归档来源。

规定的两项消融：

- `fast_off_boot_tile`：概率核 `boot_batch_size=100`；群汇总 `_boot_batch_size`
  返回 100；`working_memory_mb=8192` 让本次所需基因全部一次处理。
  该参数是预算，不是预分配内存；bootstrap 线程数仍保持默认。
- `fast_off_cluster_means_pool`：仅将 bootstrap 群汇总 worker 数改成 1。

补充两项消融帮助解释本次优化：

- `fast_off_needed_genes`：保留所有输入基因汇总；表达计划的行下标还原到原矩阵。
- `fast_off_private_quantile`：恢复分位数函数的额外输入副本，其余保留。

主误差为逐元素 max-abs，同时记录 RMSE，分别覆盖 Prob 与 Pval。
参考已有测试的阈值：Prob max-abs < 1e-12，Pval max-abs < 1e-15。
另逐元素记录相对旧版 0.3.1 的误差。
单次运行满足原验证步骤，但时间的细小差异不能视作稳定趋势。
