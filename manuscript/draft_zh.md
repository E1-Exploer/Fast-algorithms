# 用四个算子改写单细胞算法求值以降低时间与内存开销

**英文题目：** Rewriting single-cell algorithm evaluation with four operators to reduce time and memory

**短题：** 四个算子改写单细胞算法求值

（作者、单位与通讯作者待补）

---

## 摘要

**背景。** 在单细胞及相近的组学流程中，步骤编排和函数调用已经可以由面向生物学的智能体完成。流程自动化之后，函数内部的运行时间与内存占用仍是影响分析效率的重要因素。内存与整机价格上涨之后，个人研究者和经费有限的实验室更难按数据规模更换计算机，而单细胞矩阵仍在变大。本文以已发表的估计量为参照，用四个算子改写常用算法的求值路径，并评估其核时间、临时存储与输出一致性。

**方法。** 本文将同一估计量的求值改写归纳为四个算子：把逐对象的双线性运算写成矩阵乘，仅保留求值公式所需的汇总量以减少中间量的构造，在分块上求值同一计算图，以及在多次查询之间复用已经算过的排名、随机计划和对照结构。对照以数据集 × 任务为单元。每个单元对两种实现各启动三个独立子进程，每次重复先运行改写实现，待其退出后再启动作者实现。主对照的核时间为求值区间的墙上经过时间，从表达矩阵已载入内存且软件包已完成导入之后开始，到分数写出之前结束；峰值常驻内存按各子进程从启动到退出的完整运行区间分别采集，包含解释器。主对照将 BLAS、OpenMP 与算法线程上限均设为 1。测量机为 AMD EPYC 7543（16 个逻辑 CPU，MemTotal 96,806,260 kB）。预先规定的数值标准是最大绝对误差小于 1\times10^{-6}；软件包测试若写明了更宽的容差，则沿用该容差。随机数发生器不同的树模型改报 Spearman 相关。

**结果。** 在已计时的公开矩阵上，基因集分数和默认 `viper()` 与作者输出的最大绝对误差为 0，或落在约 1\times10^{-15} 至 1\times10^{-13}。Hallmark singscore 在四个约 800 细胞的子集上，作者中位核时间与改写实现之比为 29.0–31.1。共享初值的 Brunet 更新在 2000 步后，重构矩阵的最大绝对误差为 1.70\times10^{-13}。双方都调用 `irlba` 时，PAGODA2 第一主成分的改写实现更慢（PBMC 上中位数之比 0.28）。GENIE3 重要性的 Spearman 相关为 0.985；GRNBoost2 为 0.618，NicheNet 多配体森林的 Gini 重要性为 0.646。加速比只在单个任务内计算。

**结论。** 在已经完成作者实现对照的矩阵上，多数计算核的核时间缩短；逐元素误差与排序相关分别描述不同任务的输出一致性。性能改善的幅度随任务变化，部分路径更慢。现有结果支持在已测条件下优化求值路径，尚不足以将全部改写实现概括为输出等价，也不构成新的生物学发现。

---

## 引言

在单细胞及相关组学分析中，流程编排和软件函数调用已经可以由面向生物学的智能体完成。化学实验中，Coscientist 与 ChemCrow 先让大语言模型调用仪器和化学工具，并执行多步操作 [1,2]。此后，Virtual Lab 用一组分工的智能体设计纳米抗体，再交由实验检验 [3]；Co-Scientist 用多个智能体提出研究假设并互相评审 [4]。在单细胞和生物信息学流程中，这类工具调用已扩展至领域专用函数：CellAgent 用自然语言组织单细胞分析 [5]，GeneAgent 查询基因集数据库并核对自身注释 [6]，Biomni、BioMaster 与 BioAgents 把文献、数据库和生信软件连成可执行的工具链 [7–9]。2026 年 6 月发布的 Claude Science 把基因组、单细胞、蛋白质组和化学信息学的连接器与分析技能放进同一工作台，由协调智能体调用这些函数，并保存可回溯的运行记录 [10]。这些系统调用的仍是已发表软件里的函数。Scanpy 与 Bioconductor 的分析指南又把这些函数组织为可重复的工作流 [11,12]。智能体按名称调用 GSVA、AUCell、singscore、VAM、模块分数或 VIPER 时，返回的仍是相应论文定义的估计量 [13–18]；配体活性、转录因子扰动、非负分解和基于树的调控网络也是如此 [19–23]。在函数被正确调用之后，分析耗时仍取决于估计量的具体求值方式，例如是否为每个基因集重复排序、为每个目标秩分别执行分解，以及在树的每个节点重新扫描全部样本。随着矩阵规模增大，这些重复计算及其产生的临时张量会增加运行时间与内存需求。

内存与整机成本上升，使个人研究者和经费有限的课题组更难通过硬件升级应对数据规模增长。2026 年的行业预测把第一季度常规 DRAM 合同价上调 90%–95%，个人电脑用 DRAM 至少翻倍，全年个人电脑平均售价上调 17%；主流笔记本若要维持原毛利率，可比配置的售价约需上调 80% [24–27]。单细胞 RNA 测序出现后的十年里，单次实验能够测定的细胞数持续呈指数增长 [28]。到 2020 年，已发表的单细胞转录组研究超过 1000 项，鉴定出的细胞类型数与所分析的细胞数成比例 [29]。高通量转录组方法迄今已分析数亿个单细胞；CZ CELLxGENE Discover 在 2025 年报告，其收录的社区数据超过 9300 万个不重复细胞，并且仍在增加 [30]。2020 年的综述要求这些数据同时做到两件事：计算上高效，统计上可靠；并指出已有方法尚未把可扩展性完全解决，实验规模还会继续增加 [31]。分子结构计算遇到同一类开销。AlphaFold 将残基对的几何更新写成三角运算；AlphaFold 3 与 Boltz-2 仍把主要时间和显存花在随系统大小呈三次方增长的步骤上 [32–34]。2026 年 9 月，Claude 在 Claude Science 中改写了三十余个开源生物分子模型的推理：Exact 模式按逐位复现原输出设计，14 个结构预测模型的前向传播平均加快 1.6 倍；Fast 模式对 13 个模型平均加快 4.1 倍，合并接口基准上可接受预测所占比例的变化不到一个百分点 [35]。低内存模式使超过 10,000 个 token 的复合物能在单个 8 卡节点上预测。这些改写保留原来的模型权重。在单细胞流程中，显式构造最终计算并不需要完整保留的中间量，也会增加时间与内存开销。因此，本研究以原估计量及其输出为参照，考察求值路径改写能否降低计算成本。

本研究将常用算法的求值路径改写归纳为四个算子，评估其在现有硬件上缩短核时间和减少临时存储的效果。四个算子都作用在原估计量的求值上。张量化把共享同一种双线性形式的逐对象乘法写成一次矩阵乘。汇总量约化仅保留求值公式所需的计数、和或矩等信息，不对这些量主张一般的 Fisher 充分性。流式与分块利用整数加法的可结合性，沿自举轴或基因轴累加，避免展开整份高阶张量。结构复用把对称亲和、共享排名和共享对照网络只算一次。线程数和计算设备属于实现，不另算一个算子。性能与输出一致性通过同一批预先固定的公开矩阵上的作者实现对照检验：记录核时间、进程峰值常驻内存和输出差。基因集评分、默认 VIPER、共享初值下的 Brunet 迭代 [21]、CellOracle 的系数 [20] 和 CSOmap 的亲和力 [36] 作逐元素比较。GENIE3、GRNBoost2 和 NicheNet 的多配体随机森林使用不同的随机数发生器，只比较排序。双方同用 `irlba` 时，PAGODA2 更慢，该结果仍予保留 [37]。全文不报告新的细胞类型、通讯关系或调控关系。

---

## 材料与方法

### 四个求值算子

#### 算子 A 张量化处理

张量化适用于对多个对象重复执行同一双线性运算的步骤。对象轴提升为矩阵的一维之后，这些乘法在同一次矩阵乘或同一次批处理中完成。第三级基本线性代数子程序把矩阵–矩阵乘列为基础运算，用来取代一串矩阵–向量乘 [38]。这一改写保留各对象对应的代数乘积，改变运算的组织方式；实际浮点输出的一致性另行检验。CellOracle 的 bagging ridge 把各袋设计矩阵的 Gram 矩阵和 Cholesky 分解放进同一次批计算 [20]。Brunet 的乘法更新把 W^{\mathsf T}(V/WH) 与 (V/WH)H^{\mathsf T} 写成矩阵乘，再用 W 的列和与 H 的行和归一化 [21]。回归树或分类树在提交一次分裂之前，先在当前节点上同时评估本轮抽到的全部候选特征。

#### 算子 B 求值所需的汇总量约化

当目标公式仅依赖输入的特定汇总量时，求值过程可保留这些汇总量，避免构造或存储后续计算不再读取的中间量。本文按具体求值公式界定汇总量，不要求其满足 Fisher 充分性。Fisher 充分性要求给定统计量后，样本的条件分布不再依赖模型参数 [39]；仅能由某个汇总量计算目标公式，并不足以建立这一性质。关系数据中的聚合算子同样通过分组后的汇总量支持后续计算 [40]。

基因集 z 分数、VAM 距离和 AddModuleScore 的相关求值步骤读取列均值与列方差，可复用所需的列矩 [16,17]。分类树的 Gini 下降可由父节点与候选子节点的类别计数计算；回归树的方差下降可由相应节点的样本量、和与平方和计算。这里仅主张这些量足以计算分裂准则，不额外引入参数分布假设。Brunet 的归一化读取 W 的列和与 H 的行和。CellChat 已发表的 P 值读取自举计数，因此仅返回该量时无需保留完整自举概率立方。

排名与低维输出按其在公式中的作用分别处理。singscore、AUCell、ssGSEA 和 VIPER 读取集合内的名次，完整排名作为分数的输入在集合之间只构造一次，这一步归入算子 D 的结构复用。PLAGE 和 PAGODA2 所报告的第一主成分本身是已发表方法定义的分数，其中心化步骤读取列均值；第一主成分不因其低维性质而被称为充分统计量。

#### 算子 C 流式与分块

流式与分块把同一计算图限制在内存能够容纳的块上，再把各块的部分结果合并为原估计量。面向高速缓存的分块算法把同一计算放进缓存能够容纳的块内，以减少对主存的访问 [41]。整数加法可结合，沿自举轴或基因轴分块累加与一次累加相同。浮点矩阵乘的分块只改变累加顺序：Brunet 更新按行分块时，与一次完整矩阵乘在相同初值上的因子最大绝对误差不超过 1\times10^{-10}。树节点保存样本下标的起止位置，分裂时按区间读取配体矩阵或表达矩阵。该策略限制可分块临时量的驻留规模；总峰值内存仍包含输入、输出及其他运行时开销。

#### 算子 D 结构复用

结构复用只计算一次那些在多次查询中保持不变的对象，随后的查询直接读取这份结果。编译器中的公共子表达式消除同样把重复出现的同一计算只保留一次，再在各使用处读取结果 [42]。可复用的对象包括对称亲和、细胞内排名、一轮提升中的残差，以及更新过程中尚未改变的因子。singscore 在全部基因集之间共享同一次细胞内排名 [15]。深度为 1 的树桩在全部靶基因之间共享候选特征和阈值。Boosting 在一轮内部复用残差。Brunet 更新 H 时沿用当前的 W，H 改变后再计算新的 WH。线程数和计算设备决定上述算子如何执行，不另算一个算子。

### 矩阵与基因集

使用的数据为 10x Genomics 外周血单个核细胞 [43]、Kang 等的刺激后外周血单个核细胞 [44]、肺腺癌表达矩阵、卵巢 CD4 T 细胞矩阵、GSE39582 [45] 和 GSE17536 [46]。基因集与调控资源为 MSigDB Hallmark 7.5 [47]、KEGG [48]、DoRothEA [49]、NicheNet 配体–靶矩阵 [19] 和 CSOmap 的 TPM 与配体–受体表 [36]。

肺腺癌矩阵的父对象是自测的未发表数据，来自三名患者的肿瘤与癌旁文库；检测方案为 10x 3' 转录组。六个样本为 `LC_1A`、`LC_1B`、`LC_2A`、`LC_2B`、`LC_3A` 和 `LC_3B`，分别对应患者 `LC_1`、`LC_2` 和 `LC_3` 的肿瘤与癌旁样本。注释表包含 42,227 个细胞，其中 40 个细胞的类型无法对应时钟模型的细胞类型名；格式化后保留 42,187 个细胞，包括肿瘤 22,382 个和癌旁 19,805 个。计时使用 scAgeClock 格式化后的矩阵：前四列依次为检测方案、细胞类型、组织和性别，其余基因名来自模型的 `h5ad_var.tsv`。计时前去掉这四列并保留已存数值；在随机种子 21 下抽取 800 个细胞，再按方差选取 2,000 个基因。该材料没有 GEO 登录号。

卵巢矩阵为 SecActPy 0.2.0 示例中的 `OV_scRNAseq_CD4.h5ad`，数据记录为 `10.5281/zenodo.18520356`。本地文件与记录中的同名对象字节数和 MD5 一致。该矩阵包含 788 个细胞和 27,157 个基因，全部细胞均保留；细胞类型为 `CD4_central_memory` 402 个、`CD4_Th1_like` 358 个和 `CD4_naive` 28 个。计数按文库大小变换为 \log(1+\mathrm{counts}/\mathrm{library}\times10^{4})，再按方差选取 2,000 个基因。记录将其称为卵巢癌 CD4 T 细胞子集，没有另附样本条形码或上游登录号。

### 基准测试设置

每个比较单元由一个预先固定的矩阵子集与一个任务组成。子集在随机种子 21 下抽取。计数矩阵按选定细胞的全部父基因计算文库大小，变换为 \log(1+\mathrm{counts}/\mathrm{library}\times10^{4})，再按方差选取基因；已经标准化的矩阵保留其存储值。

每个比较单元包含三次改写实现子进程运行与三次作者实现子进程运行。在每次重复中，父进程通过 `subprocess.run` 先启动 `python run_suite.py worker`，等待其退出后，再启动 `Rscript --vanilla official.R`。两侧分别在独立的解释器进程中运行，不共享地址空间。各侧保留三次测量并分别报告中位数。

核时间定义为指定求值区间的墙上经过时间。改写实现采用 Python `time.perf_counter()` 的差值，作者实现采用 R `proc.time()[["elapsed"]]` 的差值。主对照中，计时从表达矩阵已读入内存且相应语言包已导入之后开始，到分数写出之前结束。AUCell 的共享排名和 AddModuleScore 的对照下标在该区间内读入，其读取开销计入核时间。包住整个子进程的 `/usr/bin/time -v` 另行记录完整进程墙钟；该指标不代替主对照的核时间，R 的 `user` 或 `system` 分量也不用于核时间比较。

峰值内存取各子进程 `/usr/bin/time -v` 输出的 `Maximum resident set size (kbytes)`。在本研究使用的 Linux 环境中，该字段以 KiB 计，除以 1024 后以 MiB 报告。它表示子进程从启动到退出的最高常驻集，包含解释器及其他进程内存，不限于核时间窗口；两侧分别采集并报告。

主对照将 OpenBLAS、OpenMP、MKL 与算法线程上限设为 1。4 与 16 线程只用于 PBMC 800×2000 和卵巢 CD4 788×2000 上的 singscore 与 GSVA z-score，不与单线程对照合并；16 为本机逻辑 CPU 数。运行超过 180 秒或非零退出的进程记为删失，并保留在补充数据中。加速比取同一单元内作者中位核时间与改写实现中位核时间之比，不跨任务平均。

规模阶梯使用种子 21 的合成矩阵。两侧的每次测量仍分别运行于独立子进程，采集相同的时间与内存字段。作者侧在 `library` 调用及矩阵读入完成后开始记录 `elapsed`；Python 改写侧在矩阵读入后启动 `perf_counter()`，但算法包导入包含在计时区间内。因此，规模阶梯两侧的计时范围在包导入开销上存在差异，应与主对照的统一计时边界区分。两侧核时间都短于 30 秒时取三个新进程的中位数，否则该档只保留一个进程。作者核时间超过 180 秒、进程非零退出或内存不足时只记一次删失；若删失前已经写下核时间，补充数据保留该时间，但不计算比值。改写实现的单进程墙钟上限为 1020 秒，核时间上限为 900 秒，超过则删失。作者臂在某一档删失之后，该算法更高的档不再启动。从 NicheNet 起，此前只留下改写实现的档按同一线程上限补测了作者核时间，补到第一次删失为止。

测量机、作者臂、通过标准和树模型参数见表 1。树模型的改写实现使用线性同余发生器，与作者代码比较排序。

**表 1.** 测量机、作者软件、通过标准与树模型设置。


| 项目                      | 设置                                                        |
| ----------------------- | --------------------------------------------------------- |
| 处理器                     | AMD EPYC 7543，1 路；在线 8 核、16 个逻辑 CPU                       |
| 内存                      | MemTotal 96,806,260 kB                                    |
| 操作系统                    | Linux 5.15.0-113-generic，x86_64                           |
| R / Python              | 4.5.3 / 3.12                                              |
| singscore               | 1.30                                                      |
| GSVA                    | 2.4.4                                                     |
| AUCell                  | 1.32                                                      |
| NMF                     | 0.28，`method="brunet"`，`seed="nndsvd"`                    |
| CellOracle              | 0.18.0，`Net.fit_genes`                                    |
| Arboreto                | `genie3`，`grnboost2`                                      |
| 逐元素通过标准                 | 最大绝对误差 <1\times10^{-6}                                    |
| CellOracle 全部统计量        | 该包测试的绝对容差 2\times10^{-4}                                  |
| PLAGE                   | 比较前对齐符号                                                   |
| PAGODA2                 | Gram 主奇异值与 `irlba` 分开记录                                   |
| 无作者函数的任务                | 只记录改写实现                                                   |
| 局部核                     | 不与完整调用放在同一行                                               |
| GENIE3                  | 1000 棵回归树，每次分裂的特征数为平方根 [22]                               |
| GRNBoost2               | 学习率 0.01，子样本比例 0.9，特征比例 0.1，树深 3，最多 5000 轮，早停窗口 25 轮 [23] |
| NicheNet，`single=FALSE` | 1000 棵分类树，`mtry` 取指数，默认 2 [19]                            |


表注. 图 6 的逐档核时间、状态和删失记在 `data/fig6_scale.xlsx`。删失档不计算时间比。CellChat 与 WGCNA 早先的合成墙钟把改写实现的线程上限设为 16，不是本表的线程上限 1，也不进入图 2。85.7% 的内存削减比较的是两个改写版本，不是与作者 CellChat 的比较。

---

## 结果

各单元两侧各自三次独立子进程的核时间、峰值内存和误差列在补充数据 `data/results_source.xlsx`。各图实际绘入的数另按图号存在 `data/fig2_time_memory.xlsx` 至 `data/fig7_tenifold_readme.xlsx`。图 1 是示意图，`data/fig1_schematic.xlsx` 中没有测量值。下文分别报告性能、算子消融、输出误差、规模扩展和跨机型验证的完成情况。时间比和内存比都只在同一单元内计算：时间比取作者中位核时间除以改写实现中位核时间，内存比取两侧进程峰值常驻内存的中位数之比，不跨任务、也不跨机型平均。

### 时间与内存对比

图 2 按任务合并各数据集的比值，纵轴不标数据集。柱端是同一任务在各数据集上比值的中位数，线段是其中的最小值到最大值；只有一个数据集的任务没有线段。横轴是对数坐标，竖线是 1 倍；竖线右侧表示改写实现更短或更省内存，左侧表示更慢或占用更多。颜色按算法区分，各栏按中位数从高到低排列。这个中位数只在同一任务的数据集之间计算，不把不同任务收成一个加速比。Hallmark singscore 的时间比从 GSE17536 的 14.4 到约 800 细胞子集的 29.0–31.1。同一 PBMC 矩阵换成 154 个 KEGG 集合后，作者中位数由 2.725 秒增至 7.307 秒，改写实现由 0.094 秒增至 0.101 秒，时间比成为 72.6。GSVA z-score 的时间比从 GSE17536 的 13.7 到 GSE39582 的 131。同一 PBMC 矩阵上，ssGSEA 为 18.3，z-score 为 45.0。AUCell 在 PBMC 和肺腺癌上为 226 和 168。这些差异随集合定义和矩阵形状变化，不宜合并为统一的评分加速比。

CellOracle 完整 `Net` 的时间比为 61.2（2.413 秒对 147.623 秒）。NicheNet `single=TRUE` 为 82.9，`single=FALSE` 为 1.27。Brunet 2000 步为 3.63。GENIE3 为 6.00。GRNBoost2 的 1.83 不进入图 2，放在讨论里作为早停改写的反例：曲线交叉之前，改写侧暂时更短。PAGODA2 的 Gram 路径在 PBMC 和卵巢 CD4 上为 11.0 和 13.0。双方都调用 `irlba` 时，时间比落到竖线左侧，为 0.28 和 0.24，改写实现更慢 [37]。scTenifoldNet 与 scTenifoldKnk 不进入图 2。它们各自 README 中的 Historical runtime / Runtime (historical) 细胞×基因阶梯画在图 7：每一档同时给出 Official (published) 与 Local Fast，不收成一个中位数。

图 2B 只画两侧都记录了峰值常驻内存的任务，内存含解释器。PBMC 800×2000 的 singscore 为 162 MiB 对 1060 MiB，内存比 6.54；GSVA z-score 为 68 MiB 对 1005 MiB，内存比 14.8。NicheNet 多配体森林为 241 MiB 对 1618 MiB，内存比 6.71。CellOracle 两侧都约为 290 MiB，内存比 1.00。`single=TRUE` 的 NicheNet 没有成对的峰值内存，因此只出现在时间比一栏。作者进程运行于 R 时，内存差同时包含解释器和数值临时量。

线程上限 1、4、16 只比较两个子集上的 singscore 与 GSVA z-score，记在补充数据里，不并入图 2。singscore 的改写实现保持在 0.093–0.105 秒，作者实现没有随线程上限下降。GSVA z-score 的作者时间随线程上限上升：PBMC 上 1、4、16 线程的中位数为 0.959、2.215 和 2.486 秒。这一组里更大的比值来自作者实现变慢，所以不与图 2 的单线程比值合并。

CellChat 与 WGCNA 不进入图 2。已保存的合成墙钟把改写实现的线程上限设为 16，不是上面的单线程核时间 [54,55]。CellChat 1,000 个细胞、200 个配体–受体、20 次自举为单次运行，墙钟 3.981 秒对 0.351 秒，时间比 11.3，峰值内存 646 MiB 对 152 MiB，内存比 4.24。5,000 个细胞、500 个配体–受体、100 次自举也是单次运行，墙钟 130.043 秒对 6.632 秒，时间比 19.6，峰值内存 958 MiB 对 1343 MiB，内存比 0.71，改写实现占用更多。20,000 个细胞、3,233 个配体–受体取种子 21、22、23 的中位数，作者墙钟 1579.741 秒，改写实现 59.206 秒，时间比 26.7，峰值内存 11,658 MiB 对 33,629 MiB，内存比 0.35。这三档通讯概率的最大绝对误差为 1.67\times10^{-16}，P 值最大绝对误差为 0。这些比值留在补充数据的「先前移除」工作表。只打开算子 A、A+B 或 A+B+C 的三组在约 10 秒时以代码 2 退出，没有可报告的时间。另一次记录只比较两个改写版本，对象不是作者包：100 次自举、500 个配体–受体、20 个簇上，物化整份自举立方的冷启动峰值内存中位数为 683,948 KiB，分块计数后为 98,004 KiB，削减 85.7%；预热后的核中位数由 0.199 秒到 0.110 秒。该组线程设置为 OpenMP 8、OpenBLAS 1。WGCNA 是 2,000 个基因的无符号拓扑重叠，作者包 1.74，种子 21、22、23 的墙钟中位数为 0.556 秒对 0.0878 秒，时间比 6.33。种子 21 保存的拓扑重叠矩阵最大绝对误差为 0，通过线为 1\times10^{-12}。这一组没有成对的峰值内存。UCell、ULM 和 CellPhoneDB 没有与作者实现成对的时间，图 2 里没有对应的行。图 6 中的 CellChat 与 WGCNA 是线程上限为 1 的核时间，含后来补上的作者侧，不把上述 16 线程墙钟当作那些档的作者时间。

![图 2. 单线程时间比与内存比](figures/fig2_time_memory.png)

图 7 把 scTenifoldNet 与 scTenifoldKnk 各自 README 里的细胞×基因阶梯按档画出，不是图 2 那种按任务合并的比值。（A）Net 时间；（B）Knk 时间；（C）Net 内存。橙色方点是 Official (published)，蓝色圆点是 Local Fast。时间纵轴为秒的对数；内存纵轴为 GB，数字取自 README 表，未另测。Knk 的 README 未给出成对内存，故无内存面板。八档均有两侧数值，没有删失点。

![图 7. scTenifold README 历史阶梯](figures/fig7_tenifold_readme.png)

### 算子使用与消融实验

图 3 标出各计算核的改写用到哪些算子。填色表示用到，空白表示未用，蓝、绿、橙、朱红分别对应四个算子，格子不表示时间或内存。深度为 1 的树桩单独成行。scTenifoldNet 对应一次 Gram、secular 秩一更新、不组装稠密流形块，以及缓存的度与共享因子。scTenifoldKnk 只标敲除路径本身：多个敲除共用野生型网络，只返回分数时不再保留每个敲除的稠密矩阵。

![图 3. 各计算核使用的算子](figures/fig3_operator_occupancy.png)

图 4 按算法分栏。深色柱是启用相应算子的路径，同色浅柱是关掉这一步之后的路径，柱从 0 起算。颜色按算法区分。singscore 每集合重新排名为 3.095 秒，共享一次排名为 0.094 秒；共享之后，逐集合循环为 0.088 秒，按细胞分块为 0.121 秒。在该测试规模下，避免重复排名是主要的时间收益来源。PAGODA2 的 Gram 路径为 0.023 秒；去掉共享列均值为 0.0351 秒，不按集合宽度分组为 0.0285 秒，用完整奇异值分解代替主特征值为 0.0930 秒。AddModuleScore、z-score 与 VAM 共用一次矩为 0.0664 秒，三次独立计算为 0.0704 秒，两者非常接近。NNDSVD 对秩 4、8、12 做一次 Gram 为 0.250 秒，三个秩各分解一次为 0.774 秒。深度为 1 的树桩在合成的 80×30 设计、20 棵树上，复用中心化为 0.0118 秒，每个块重新中心化为 0.0079 秒，输出差为 0。这一栏里复用没有缩短时间。scTenifoldKnk 在 128 个基因、3 个敲除上比较保留敲除矩阵和只返回分数，中位时间 0.01093 秒与 0.01089 秒。scTenifoldNet 的 2000 基因是单次运行：secular 路径 13.5 秒，换成直接奇异值分解为 7914 秒；该组测于距离下限加入之前，原始 Z 分数未达到 1\times10^{-8} [52,53]。

![图 4. 算子消融的核时间](figures/fig4_ablation.png)

### 真实数据误差分析

图 5A 是逐元素比较的最大绝对误差，纵轴为对数坐标。空心圆表示误差为 0，画在坐标下限，不表示 1\times10^{-16}。全部 singscore、两条 AUCell，以及 CSOmap 八个规模上的亲和力都是 0。AUCell 两侧使用同一次 R 排名。GSVA 的 z-score、PLAGE 与 ssGSEA，AddModuleScore 和默认 VIPER 落在 3.30\times10^{-15} 至 2.02\times10^{-14}。VAM 为 2.27\times10^{-13} 和 5.68\times10^{-13}。AddModuleScore 使用 Seurat 以 `nbin=24`、`ctrl=50` 抽出的同一组对照基因 [17]。`viper()` 取函数默认值：`method="none"`、`minsize=25`、`pleiotropy=FALSE`、`bootstraps=0`，DoRothEA 筛选后保留 30 个转录因子 [18,49]。多效性和自举次数大于 0 的设置未比较。

NicheNet `single=TRUE` 的 AUROC、AUPR、校正 AUPR 和 Pearson 相关，最大绝对误差为 2.11\times10^{-15} [19]。Brunet 在两侧共用同一个 R 种子时，2000 步后重构矩阵的最大绝对误差为 1.70\times10^{-13} [21]。计时所用的改写实现自行计算 NNDSVD，并把零元填为平均值；R 的种子保留零元。因此图 2 里的 Brunet 时间比的是完整调用，图 5 里的误差比的是更新公式。NNDSVD 一次分解与三次分解在三个秩上的最大绝对误差为 1.31\times10^{-14}、3.03\times10^{-14} 和 0。PAGODA2 的 Gram 主特征值相对作者 `irlba` 为 9.04\times10^{-9} 和 1.41\times10^{-9}，这是两种奇异值程序之间的差 [37]。双方同用 `irlba` 后为 8.70\times10^{-9} 和 2.05\times10^{-8}。

CellOracle 的系数均值为 2.38\times10^{-7}，低于 1\times10^{-6}。3392 个共享统计量的最大绝对误差为 9.94\times10^{-5}，高于 1\times10^{-6}，仍低于该包测试容差 2\times10^{-4} [20]。图中菱形是系数均值，圆点是全部统计量。8 个靶基因、20 个 bag 的局部核不与这次完整 `Net` 合并。

图 5B 是随机数不同的三组排序相关。GENIE3 重要性的 Spearman 相关为 0.985，按靶基因平均为 0.974。GRNBoost2 为 0.618 和 0.708。两侧的早停窗口都为 25 轮，但窗口内读取的量不同：作者侧平均 scikit-learn 相邻两轮、各自袋外样本上的损失差，改写侧平均当前树在自身袋外细胞上的均方误差下降。因此这两侧并未保持同一求值对象；在 PBMC 80×40 上，作者侧平均停在 27.4 棵树，改写侧停在 195 棵，Spearman 相关只有 0.618。图 6 的 12 基因阶梯上，树数也随细胞数分开：40 个细胞时约为 178 对 27 棵，250 个细胞时约为 883 对 25.5 棵。NicheNet 多配体森林的 Spearman 相关为 0.646，前 20 个配体中有 16 个重叠，得分最高配体的 Gini 尺度之比为 1.21 [19]。这三组结果仅量化排序相关程度，并不表明排序完全相同或重要性向量逐元素等价。

scTenifoldNet 的现行 Z 分数在 40 个基因、其中 12 个全零基因上检验：两侧都把低于 1\times10^{-12} 的距离先取为该下限，再做 Box–Cox，取下限后的 Z 分数与作者距离相差约 1\times10^{-13} [52]。scTenifoldKnk 没有与作者包对照的三次中位核时间。在已保存输入的前 128 个基因和 3 个敲除上，只返回分数与保留网络使用同一 ARPACK 初值时调控分数逐位相同；中位时间由 0.01093 秒到 0.01089 秒，峰值内存由 102.36 MiB 到 105.86 MiB [53]。同一 800 个细胞、128 个基因上的默认三次敲除由 0.08827 秒到 0.08868 秒。这两次比较都在改写实现内部。

> [待核对：上述误差的比较对象在原稿中分别写为分数与距离，需确认是否为同一处理阶段的同一输出。保留原始数值，暂不据此扩大等价性结论。]

全量人类 hg38 mc9nr 顺式调控排名库下载超时，文件长度为 0，按删失记录 [50]。五 motif 测试库上恢复曲线 AUC 的最大绝对误差为 0，改写实现中位时间 4.63\times10^{-4} 秒，作者函数 4.762 秒；该库不代表全量排名，未画入图 5。VISION 只在合成的 15 近邻环上比较了 Geary 一致性，没有作者软件对象、经验 P 值和空间图 [51]。PAGODA2 的 `testPathwayOverdispersion` 只有作者臂。

![图 5. 真实数据上的输出差](figures/fig5_error.png)

### 规模扩展测试

图 6 画出线程上限为 1 时，核时间随细胞数或基因数上升的阶梯。横轴名称标在各面板下方，纵轴为核时间的对数。蓝色圆点是改写实现，橙色方点是作者实现，叉号是删失。取每条阶梯两侧都完成的最大一档，22 条中有 16 条改写实现更短，作者核时间与改写核时间之比为 1.03–156。低端是 Brunet 的 1.03 和 WGCNA 的 1.08，高端是 AUCell 的 156。PAGODA2 双方 `irlba`、GENIE3、CellChat、NicheNet `single=FALSE`、CellOracle 和 GRNBoost2 在各自的最大成对档上更慢；GRNBoost2 在 5,000 细胞上为 3.887 秒对 432 秒。

作者实现停止之后，18 条阶梯的改写实现继续完成了更大的一档，完成规模是作者最后完成档的 2–333 倍。2 倍是 WGCNA 的 32,000 对 16,000 个基因，333 倍是 ssGSEA 的 10,000,000 对 30,000 个细胞。PAGODA2 双方 `irlba`、NicheNet `single=FALSE`、CellChat 和 GRNBoost2 没有再完成更大的一档。因此，大部分改写在同等规模上缩短了分析时间，并且能够把分析推进到作者实现尚未完成的更大规模。逐档核时间记在 `data/fig6_scale.xlsx`。PBMC 上 GSVA z-score 的嵌套子集不画进图 6。

![图 6. 各优化算法的规模阶梯](figures/fig6_scale.png)

### 不同机器型号上的时间比与内存比（待补实验）

本节拟比较同一任务在不同处理器和内存配置上的时间比与内存比。比值的定义与图 2 相同：时间比是作者中位核时间除以改写实现中位核时间，内存比是两侧进程峰值常驻内存中位数之比。计划在每个新增机型上沿用基准测试设置中每侧三个独立子进程的重复方案、核时间边界和线程上限 1，不把不同机型的比值平均成一个数。

目前只完成一台机器，AMD EPYC 7543，16 个逻辑 CPU，MemTotal 为 96,806,260 kB。这台机器上的时间比和内存比就是图 2。笔记本、台式机和其他服务器型号尚未按同一协议计时。后补的机型将使用同一批预先固定的矩阵和任务，分别报告时间比与内存比；在那些测量写入之前，这一节不填写其他型号的数字。

---

## 讨论

算子 A 利用批量线性代数组织重复运算，为部分任务提供了降低时间开销的途径：作者代码把乘法留在逐对象循环里时，一次矩阵–矩阵乘取代这一串矩阵–向量乘，每个对象读到的乘积保持不变 [38]。CellOracle 的 bagging ridge 把各袋设计矩阵的 Gram 与 Cholesky 分解放进同一次批计算 [20]。同一恒等也把多个秩上重复的分解收成一次 Gram。双方都调用 `irlba` 时，PAGODA2 两侧已经共享同一种因子分解，仅凭上述代数改写无法解释全部性能差异，实测改写实现更慢 [37]。图 6 里这条双方 `irlba` 的阶梯在已测各档仍然更慢；1,000 细胞的合成 VIPER 也是作者实现更短，0.104 秒对 0.424 秒。这些测试档位不合并为统一的加速比。比值随矩阵形状和基因集定义变化，并按任务保留。

算子 B 的依据是目标公式对汇总量的依赖，不是对所有任务建立 Fisher 充分性。后者涉及给定统计量后样本条件分布是否仍依赖参数 [39]，不能仅由公式的读取范围推出。Gray 等的数据立方以分组计数与合计支持后续聚合计算 [40]，与本文减少不必要中间量的思路相近。树的分裂准则可由节点类别计数或样本量、和与平方和计算；基因集评分中的相关步骤读取列矩。完整排名在集合间共享属于结构复用，而 PLAGE 与 PAGODA2 的第一主成分本身是报告的分数。CellChat 已发表的 P 值读取自举计数 [54]；沿自举轴分块累加这些计数即可完成该公式的求值，无需为该输出物化整份概率立方。

算子 C 与算子 D 分别通过分块执行和结构复用，调整中间量的驻留与重复计算。缓存分块把同一计算放进能够容纳的块，再合并为原来的估计量 [41]，可合并的临时量留在当前块内。公共子表达式消除把重复子式只留一份，使用处改为读取 [42]，对称亲和、共享排名和共享对照网络因此只计算一次。85.7% 的内存削减来自两个改写版本的比较：一版物化整份立方，一版改为分块计数。在相同输入上，恒等变形与按公式保留汇总量的改写保持已发表的估计量，所用参数属于该估计量自己的定义。Lähnemann 等要求单细胞方法同时可扩展、统计上可靠 [31]，求值路径优化有助于改善可扩展性，但不能替代对估计量本身及其应用条件的统计验证。

智能体已被用于单细胞分析中的流程编写与函数调用 [5–10]。AlphaFold、AlphaFold 3 与 Boltz-2 以权重定义模型 [32–34]。在实现层面，可以并列提供精确路径与快速路径：Exact 模式按原输出复现，Fast 模式改写实现并保留权重 [35]。智能体写出或改写一条单细胞分析流程，或在精确路径旁为结构模型交付一条快速路径时，可以检查逐对象循环、重复统计量与临时立方是否构成可优化的开销。此类改写是否加速、是否保持预期输出，需要分别验证。四个算子提供了相应的检查框架：映射成批，只保留估计量读取的统计量，累加分块，共享子式只计算一次。Scanpy 与 Seurat 一类接口可以保持稳定 [11,17]，底层求值路径则可在明确的输出一致性要求下优化。

设计一种新算法时，设计者应先询问过程本身是否含有重复计算，或含有结果并不读取的步骤：对同一对象重复施加的映射，按每个集合重建的统计量，已发表的量只读取计数时仍被物化的整份立方，以及在每次使用处重新计算的共享子式。这些问题可在算法实现阶段按四个算子逐项检查，并通过对照与消融实验评估具体改写。无论方法由研究者还是智能体提出，计算效率都应与输出一致性及生物学有效性分别检验。

我们同时把 GRNBoost2 作为四算子框架中的反例来界定适用条件：改写前必须先确认求值对象没有改变。GRNBoost2 的两侧虽都使用 25 轮早停窗口，但作者侧平均的是 scikit-learn 相邻两轮、各自袋外样本上的损失差，改写侧平均的是当前树在自身袋外细胞上的均方误差下降。早停所读取的序列因此已经改变，改写侧拟合的是另一个树集成；PBMC 80×40 上树数分别为 27.4 棵和 195 棵，Spearman 相关为 0.618，改写侧到 5000 个细胞的核时间为 432 秒。这个反例带来的教训是：早停、交叉验证、袋外评估和随机抽样等控制流程本身也是估计量的一部分，不能只保留一个看似相同的窗口长度，就把窗口内的评价量替换成更容易计算的量。改写获得的经验是，应逐项核对每轮使用的样本、损失定义、更新顺序和停止判据，并同时比较树数、停止轮次、输出排序和随规模的增长曲线；只有这些量保持一致时，时间改善才可以解释为同一估计量的更快求值。

本研究仍有明确的验证边界。主对照仅覆盖已测硬件与选定任务；规模扩展实验包含合成矩阵及仅测改写实现的档位，不能直接替代真实数据上的成对比较。两侧虽运行于独立进程，固定启动顺序仍可能受到系统负载或文件缓存状态的影响，可通过交替运行顺序评估其影响。此外，规模阶梯的 Python 改写侧包含算法包导入开销，而作者侧不包含,所以实际的加速倍速应该更高；该计时范围差异限制了对纯求值开销的直接比较，尤其需谨慎解释耗时较短的档位。随机树模型目前报告排序相关，尚未建立逐元素等价性；初始化处理不同的完整调用，也需与共享初值下的更新公式验证区分。历史测量、不同线程设置及改写实现内部的比较应继续单独报告。跨机型测量及其他未完成验证均保留为待补工作。

---

## 图注

**图 1. 四个求值算子。** 示意图，没有测量数据。四个算子改写求值的组织方式，估计量保持为已发表的那个量。（A）张量化：同一双线性形式沿对象轴收成同一次矩阵乘。（B）汇总量约化：仅保留求值公式所需的计数、和或矩等信息。（C）流式与分块：同一计算图在行块或节点区间上累加，再合并为原来的估计量。（D）结构复用：排名、随机计划或对照网络计算一次，供后续查询读取。图中不编码核时间或进程峰值常驻内存。

**图 2. 按任务合并的加速比与内存比。** 线程上限为 1，机器为 AMD EPYC 7543。加速比 = 作者实现核时间中位数 / 改写实现核时间中位数；内存比 = 作者进程峰值常驻内存中位数 / 改写实现进程峰值常驻内存中位数。峰值常驻内存以 MiB 计，MiB = rss_kb/1024，含解释器。大于 1 表示改写实现更快或峰值更低，小于 1 表示更慢或峰值更高。横轴为比值的对数，竖线为 1 倍基线。每个数据集的比值由该单元两侧各自三个独立子进程的测量中位数相除得到。核时间为求值区间的墙上经过时间；峰值内存覆盖各子进程从启动到退出的完整运行区间。每一行是一个任务。条的端点是该任务各数据集比值的中位数，线段是这些比值的最小到最大，不是置信区间，也不是三个进程的范围，并且不跨任务平均；只有一个数据集的任务不画线段。（A）加速比。（B）内存比。PAGODA2 的 Gram 与双方 irlba、NicheNet 的 single=TRUE 与 single=FALSE、singscore 的 KEGG 各自成行。scTenifoldNet 与 scTenifoldKnk 不进入本图，其 README 历史阶梯见图 7。颜色按算法族：蓝为基因集分数，浅蓝为 VIPER，黄为 PAGODA2，绿为 Brunet，橙为 NicheNet，粉为 CellOracle，酒红为 GENIE3。GRNBoost2 的 1.83 不绘入该加速比图，作为早停量改变的反例在正文、图 5B 和图 6 中单独报告。各面板内按中位数从高到低排列。NicheNet single=TRUE 没有成对的峰值常驻内存，未绘入 B。图中坐标轴与图例为英文。

**图 3. 各计算核的算子占用。** 行是计算核，列是四个算子。（A）张量化，蓝；（B）汇总量（Aggregates），绿；（C）流式与分块，橙；（D）结构复用，朱红。填色表示该核的改写使用该算子，空白表示未使用。格子不表示核时间或内存。线程不是算子。深度为 1 的树桩单独成行。

**图 4. 算子消融的核时间。** 七栏，每栏一个算法，颜色按算法区分。横轴为核时间（秒），柱从 0 起。深色为相应算子开启，同色浅色为关闭该步骤后的路径。有三次进程的栏，线段是这三次核时间的最小到最大，不是置信区间。singscore 与 PAGODA2 为 PBMC 800×2000。Shared moments 一栏是 AddModuleScore、GSVA z-score 与 VAM，深色为共用一次矩，浅色为分别计算。NNDSVD 一栏的秩为 4、8 与 12，深色为三个秩共用一次 Gram，浅色为各秩分别分解。Stumps 一栏为合成的 80×30 设计、20 棵树。scTenifoldKnk 是改写实现内部的 128 个基因、3 个敲除：浅色保留敲除矩阵，深色只返回分数。scTenifoldNet 是 2000 基因的单次运行，深色为 secular 路径，浅色为直接奇异值分解，测于距离下限加入之前，原始 Z 分数未达到 1\times10^{-8}。图中文字为英文。

**图 5. 真实数据上的输出差。** 颜色按算法族：基因集分数为蓝，VIPER 为浅蓝，PAGODA2 为黄，Brunet 为绿，NicheNet 为橙，CellOracle 为粉，CSOmap 为黑。（A）逐元素最大绝对误差，纵轴为对数。实心圆是一次成对比较的最大绝对误差；同一任务上的多个点来自不同比较单元。空心圆表示误差为 0，画在坐标下限，不表示 1\times10^{-16}；CSOmap 八个规模的亲和力都是 0，空心圆叠在下限。灰色虚线为逐元素通过标准 1\times10^{-6}，橙色点线为 CellOracle 全部统计量的容差 2\times10^{-4}。CellOracle 的圆点是共享统计量的最大绝对误差，菱形是系数均值。（B）随机数发生器不同时的 Spearman 相关，横轴从 0 到 1。酒红两条为 GENIE3 的全部条目和按靶基因平均，浅紫两条为 GRNBoost2 的同样两个量，橙色为 NicheNet 多配体森林。图中文字为英文。

**图 6. 各优化算法的规模阶梯。** 小倍数，同一套编码。横轴为细胞数或基因数，名称标在各面板下方，并写明固定的另一维；纵轴为线程上限 1 的核时间（秒），对数坐标。蓝色圆点为改写实现，橙色方点为作者实现，包括从 NicheNet 起补测的线程上限 1 核时间。点是该档各侧保留的独立子进程测量中位数。Python 改写侧计时包含算法包导入，作者侧在 `library` 调用后开始计时；两侧均排除矩阵读入时间。叉号为删失，不与相邻点相连，也不表示时间比。作者核时间超过 180 秒但已经写下时间的，叉号标在该时间上；没有核时间的删失标在该面板对数坐标的顶端。CellChat 与 WGCNA 的蓝色曲线是线程上限 1 的改写实现，不是此前线程上限 16 的墙钟。CSOmap 在 1,000、5,000 和 7,500 细胞上各有两个基因数，故同一横坐标有两个点。图中文字为英文。

**图 7. scTenifoldNet 与 scTenifoldKnk 的 README 历史阶梯。** 数字取自 `scTenifoldNet-Fast/README.md` 的 Historical runtime 与 `scTenifoldKnk-Fast/README.md` 的 Runtime (historical) 细胞×基因表，不是本机公开矩阵三次中位数，也不并入图 2。横轴每一档是 README 中的细胞×基因规模。橙色方点为 Official (published)，蓝色圆点为 Local Fast；时间纵轴为秒的对数，内存纵轴为 GB。（A）scTenifoldNet 时间。（B）scTenifoldKnk 时间。（C）scTenifoldNet 内存，取同表 Official memory 与 Local memory。scTenifoldKnk 的 README 未给出成对内存，故无 Knk 内存面板。八档均有两侧数值，没有删失点，相邻档以实线相连。图中文字为英文。

---

## 参考文献

参考文献 1–9、28–34 的题名、作者、期刊、年份与 DOI 于 2026-09-28 经 Europe PMC 核对；卷页仅在该次检索返回时列出。参考文献 38–42 的题名、作者、年份、页码与 DOI 于 2026-09-28 经 Crossref 核对。参考文献 11–23、36–37 与 43–52 的核对日期为 2026-09-25。参考文献 53 的题名、作者、年份与 DOI 于 2026-09-28 经 Crossref 核对。参考文献 54 与 55 沿用 CellChat 与 WGCNA 的已发表条目。参考文献 10 与 35 是厂商材料，24 是新闻报道，25–27 是产业调查与市场预测，访问日期为 2026-09-28。未在检索中读到的卷期和页码不予列出。

1. Boiko DA, MacKnight R, Kline B, Gomes G. Autonomous chemical research with large language models. Nature. 2023;624:570–578. doi:10.1038/s41586-023-06792-0.
2. M Bran A, Cox S, Schilter O, Baldassari C, White AD, Schwaller P. Augmenting large language models with chemistry tools. Nat Mach Intell. 2024;6:525–535. doi:10.1038/s42256-024-00832-8.
3. Swanson K, Wu W, Bulaong NL, Pak JE, Zou J. The Virtual Lab of AI agents designs new SARS-CoV-2 nanobodies. Nature. 2025;646:716–723. doi:10.1038/s41586-025-09442-9.
4. Gottweis J, Weng WH, Daryin A, Tu T, et al. Accelerating scientific discovery with Co-Scientist. Nature. 2026;655:487–496. doi:10.1038/s41586-026-10644-y.
5. Xiao Y, Liu J, Zheng Y, Jiao S, Hao J, Xie X, et al. CellAgent: LLM-driven multi-agent framework for natural language-based single-cell analysis. bioRxiv. 2024. doi:10.1101/2024.05.13.593861.
6. Wang Z, Jin Q, Wei CH, Tian S, Lai PT, Zhu Q, et al. GeneAgent: self-verification language agent for gene-set analysis using domain databases. Nat Methods. 2025;22:1677–1685. doi:10.1038/s41592-025-02748-6.
7. Huang K, Zhang S, Wang H, Qu Y, Lu Y, Roohani Y, et al. Biomni: a general-purpose biomedical AI agent. bioRxiv. 2025. doi:10.1101/2025.05.30.656746.
8. Su H, Feng J, Lu Y, Xu Y, Yang J, Lu H, et al. BioMaster: multi-agent system for automated bioinformatics analysis workflow. Patterns. 2026;7:101611. doi:10.1016/j.patter.2026.101611.
9. Mehandru N, Hall AK, Melnichenko O, Dubinina Y, Tsirulnikov D, Bamman D, et al. BioAgents: bridging the gap in bioinformatics analysis with multi-agent systems. Sci Rep. 2025;15:39036. doi:10.1038/s41598-025-25919-z.
10. Anthropic. Claude Science, an AI workbench for scientists, is now available. 2026 Jun 30. [https://www.anthropic.com/news/claude-science-ai-workbench](https://www.anthropic.com/news/claude-science-ai-workbench). Accessed 2026 Sep 28.
11. Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. Genome Biol. 2018. doi:10.1186/s13059-017-1382-0.
12. Amezquita RA, Lun ATL, Becht E, Carey VJ, Carpp LN, Geistlinger L, et al. Orchestrating single-cell analysis with Bioconductor. Nat Methods. 2020. doi:10.1038/s41592-019-0654-x.
13. Hänzelmann S, Castelo R, Guinney J. GSVA: gene set variation analysis for microarray and RNA-seq data. BMC Bioinformatics. 2013. doi:10.1186/1471-2105-14-7.
14. Aibar S, González-Blas CB, Moerman T, Huynh-Thu VA, Imrichová H, Hulselmans G, et al. SCENIC: single-cell regulatory network inference and clustering. Nat Methods. 2017. doi:10.1038/nmeth.4463.
15. Foroutan M, Bhuva DD, Lyu R, Horan K, Cursons J, Davis MJ. Single sample scoring of molecular phenotypes. BMC Bioinformatics. 2018. doi:10.1186/s12859-018-2435-4.
16. Frost HR. Variance-adjusted Mahalanobis (VAM): a fast and accurate method for cell-specific gene set scoring. Nucleic Acids Res. 2020. doi:10.1093/nar/gkaa582.
17. Stuart T, Butler A, Hoffman P, Hafemeister C, Papalexi E, Mauck WM, et al. Comprehensive integration of single-cell data. Cell. 2019. doi:10.1016/j.cell.2019.05.031.
18. Alvarez MJ, Shen Y, Giorgi FM, Lachmann A, Ding BB, Ye BH, Califano A. Functional characterization of somatic mutations in cancer using network-based inference of protein activity. Nat Genet. 2016. doi:10.1038/ng.3593.
19. Browaeys R, Saelens W, Saeys Y. NicheNet: modeling intercellular communication by linking ligands to target genes. Nat Methods. 2020. doi:10.1038/s41592-019-0667-5.
20. Kamimoto K, Stringa B, Hoffmann CM, Jindal K, Solnica-Krezel L, Morris SA. Dissecting cell identity via network inference and in silico gene perturbation. Nature. 2023. doi:10.1038/s41586-022-05688-9.
21. Brunet JP, Tamayo P, Golub TR, Mesirov JP. Metagenes and molecular pattern discovery using matrix factorization. Proc Natl Acad Sci U S A. 2004. doi:10.1073/pnas.0308531101.
22. Huynh-Thu VA, Irrthum A, Wehenkel L, Geurts P. Inferring regulatory networks from expression data using tree-based methods. PLoS One. 2010. doi:10.1371/journal.pone.0012776.
23. Moerman T, Aibar Santos S, Bravo González-Blas C, Simm J, Moreau Y, Aerts J, et al. GRNBoost2 and Arboreto: efficient and scalable inference of gene regulatory networks. Bioinformatics. 2019. doi:10.1093/bioinformatics/bty916.
24. Reuters. TrendForce sees chip prices surging 90–95% in Q1 from previous quarter. 2026 Feb 2. [https://www.reuters.com/technology/trendforce-sees-chip-prices-surging-90-95-q1-previous-quarter-2026-02-02/](https://www.reuters.com/technology/trendforce-sees-chip-prices-surging-90-95-q1-previous-quarter-2026-02-02/). Accessed 2026 Sep 28.
25. TrendForce. Memory price outlook for 1Q26 sharply upgraded; QoQ increases of all product categories to hit record highs. 2026 Feb 2. [https://www.trendforce.com/presscenter/news/20260202-12911.html](https://www.trendforce.com/presscenter/news/20260202-12911.html). Accessed 2026 Sep 28.
26. IDC. PC market enters volatile territory as memory shortage persists through 2027. 2026 Jun 2. [https://www.idc.com/resource-center/blog/pc-market-enters-volatile-territory-as-memory-shortage-persists-through-2027/](https://www.idc.com/resource-center/blog/pc-market-enters-volatile-territory-as-memory-shortage-persists-through-2027/). Accessed 2026 Sep 28.
27. TrendForce. Improved CPU supply narrows 2026 global notebook shipment decline to 9.4%, but brands still face heavy cost pressure. 2026 Sep 4. [https://www.trendforce.com/presscenter/news/20260904-13217.html](https://www.trendforce.com/presscenter/news/20260904-13217.html). Accessed 2026 Sep 28.
28. Svensson V, Vento-Tormo R, Teichmann SA. Exponential scaling of single-cell RNA-seq in the past decade. Nat Protoc. 2018;13:599–604. doi:10.1038/nprot.2017.149.
29. Svensson V, da Veiga Beltrame E, Pachter L. A curated database reveals trends in single-cell transcriptomics. Database (Oxford). 2020;2020:baaa073. doi:10.1093/database/baaa073.
30. CZI Cell Science Program, Abdulla S, Aevermann B, et al. CZ CELLxGENE Discover: a single-cell data platform for scalable exploration, analysis and modeling of aggregated data. Nucleic Acids Res. 2025;53(D1):D886–D900. doi:10.1093/nar/gkae1142.
31. Lähnemann D, Köster J, Szczurek E, et al. Eleven grand challenges in single-cell data science. Genome Biol. 2020;21:31. doi:10.1186/s13059-020-1926-6.
32. Jumper J, Evans R, Pritzel A, Green T, Figurnov M, Ronneberger O, et al. Highly accurate protein structure prediction with AlphaFold. Nature. 2021;596:583–589. doi:10.1038/s41586-021-03819-2.
33. Abramson J, Adler J, Dunger J, Evans R, Green T, Pritzel A, et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. Nature. 2024;630:493–500. doi:10.1038/s41586-024-07487-w.
34. Passaro S, Corso G, Wohlwend J, Reveiz M, Thaler S, Somnath VR, et al. Boltz-2: towards accurate and efficient binding affinity prediction. bioRxiv. 2025. doi:10.1101/2025.06.14.659707.
35. Claude Science, Shuai R, Badkundri R, Fan V, Fatras K, Jarosch L, Shanehsazzadeh A. Accelerating open-source biomolecular models with Claude. Anthropic technical report. 2026 Sep 17 (updated 2026 Sep 21). [https://www.anthropic.com/research/claude-uplifts-biomolecular-modeling](https://www.anthropic.com/research/claude-uplifts-biomolecular-modeling). Accessed 2026 Sep 28.
36. Ren X, Zhong G, Zhang Q, Zhang L, Sun Y, Zhang Z. Reconstruction of cell spatial organization from single-cell RNA sequencing data based on ligand-receptor mediated self-assembly. Cell Res. 2020;30:763–778. doi:10.1038/s41422-020-0353-2.
37. Fan J, Salathia N, Liu R, Kaeser GE, Yung YC, Herman JL, et al. Characterizing transcriptional heterogeneity through pathway and gene set overdispersion analysis. Nat Methods. 2016. doi:10.1038/nmeth.3734.
38. Dongarra JJ, Du Croz J, Hammarling S, Duff IS. A set of level 3 basic linear algebra subprograms. ACM Trans Math Softw. 1990;16:1–17. doi:10.1145/77626.79170.
39. Fisher RA. On the mathematical foundations of theoretical statistics. Philos Trans R Soc Lond A. 1922;222:309–368. doi:10.1098/rsta.1922.0009.
40. Gray J, Chaudhuri S, Bosworth A, et al. Data cube: a relational aggregation operator generalizing group-by, cross-tab, and sub-totals. Data Min Knowl Discov. 1997;1:29–53. doi:10.1023/A:1009726021843.
41. Lam MS, Rothberg EE, Wolf ME. The cache performance and optimizations of blocked algorithms. ACM SIGPLAN Notices. 1991;26(4):63–74. doi:10.1145/106973.106981.
42. Cocke J. Global common subexpression elimination. In: Proceedings of a symposium on Compiler optimization. 1970. p. 20–24. doi:10.1145/800028.808480.
43. Zheng GXY, Terry JM, Belgrader P, Ryvkin P, Bent ZW, Wilson R, et al. Massively parallel digital transcriptional profiling of single cells. Nat Commun. 2017. doi:10.1038/ncomms14049.
44. Kang HM, Subramaniam M, Targ S, Nguyen M, Maliskova L, McCarthy E, et al. Multiplexed droplet single-cell RNA-sequencing using natural genetic variation. Nat Biotechnol. 2018. doi:10.1038/nbt.4042.
45. Marisa L, de Reyniès A, Duval A, Selves J, Gaub MP, Vescovo L, et al. Gene expression classification of colon cancer into molecular subtypes. PLoS Med. 2013. doi:10.1371/journal.pmed.1001453.
46. Smith JJ, Deane NG, Wu F, Merchant NB, Zhang B, Jiang A, et al. Experimentally derived metastasis gene expression profile predicts recurrence and death in patients with colon cancer. Gastroenterology. 2010. doi:10.1053/j.gastro.2009.11.005.
47. Liberzon A, Birger C, Thorvaldsdóttir H, Ghandi M, Mesirov JP, Tamayo P. The Molecular Signatures Database (MSigDB) hallmark gene set collection. Cell Syst. 2015. doi:10.1016/j.cels.2015.12.004.
48. Kanehisa M, Furumichi M, Sato Y, Ishiguro-Watanabe M, Tanabe M. KEGG: integrating viruses and cellular organisms. Nucleic Acids Res. 2021;49:D545–D551. doi:10.1093/nar/gkaa970.
49. Garcia-Alonso L, Holland CH, Ibrahim MM, Turei D, Saez-Rodriguez J. Benchmark and integration of resources for the estimation of human transcription factor activities. Genome Res. 2019. doi:10.1101/gr.240663.118.
50. Imrichová H, Hulselmans G, Atak ZK, Potier D, Aerts S. i-cisTarget 2015 update: generalized cis-regulatory enrichment analysis in human, mouse and fly. Nucleic Acids Res. 2015. doi:10.1093/nar/gkv395.
51. DeTomaso D, Jones MG, Subramaniam M, Ashuach T, Ye CJ, Yosef N. Functional interpretation of single cell similarity maps. Nat Commun. 2019;10:4376. doi:10.1038/s41467-019-12235-0.
52. Osorio D, Zhong Y, Li G, Huang JZ, Cai JJ. scTenifoldNet: a machine learning workflow for constructing and comparing transcriptome-wide gene regulatory networks. Patterns. 2020. doi:10.1016/j.patter.2020.100139.
53. Osorio D, Zhong Y, Li G, Xu Q, Yang Y, Tian Y, Chapkin RS, Huang JZ, Cai JJ. scTenifoldKnk: an efficient virtual knockout tool for gene function predictions via single-cell gene regulatory network perturbation. Patterns. 2022;3:100434. doi:10.1016/j.patter.2022.100434.
54. Jin S, Guerrero-Juarez CF, Zhang L, et al. Inference and analysis of cell-cell communication using CellChat. Nat Commun. 2021;12:1088. doi:10.1038/s41467-021-21246-9.
55. Langfelder P, Horvath S. WGCNA: an R package for weighted correlation network analysis. BMC Bioinformatics. 2008;9:559. doi:10.1186/1471-2105-9-559.

