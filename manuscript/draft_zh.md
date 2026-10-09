# scLazy：只计算所读取的量——单细胞分析中的批量计算、分块执行与中间结果复用

**scLazy: computing only what is read — batching, blocking and reuse of intermediate results in single-cell analysis**

> 说明：本文件为逐段对照稿，每个中文段落后紧跟其英文译文；表格先给中文版，再给英文版；参考文献不重复。

## 摘要

单细胞分析常在同一表达矩阵上反复计算基因集分数、调控活性与网络结构，其中存在两类可消除的开销：公式并不读取的中间量，以及按集合重复执行、本可一次完成的运算。本文以现有方法的计算公式为出发点，将优化归纳为批量计算、按公式保留汇总量、流式与分块、中间结果复用四类，并推广到多方法的组合计算，构建了可跨方法共享中间结果的分析工作流。

Single-cell analysis repeatedly computes gene-set scores, regulatory activities and network structures on the same expression matrix. Two classes of cost in the official implementations can be removed: intermediate quantities the formula never reads, and operations repeated per set that can be done once. Starting from the formulas of existing methods, we group these optimizations into four classes: batched computation, retaining only the summary quantities a formula reads, streaming and blocking, and reuse of intermediate results. We then extend them from one algorithm to combined computation across methods, in a workflow that shares intermediate results.

相对官方实现，时间比为 1.27–226：NicheNet `single=FALSE` 为 1.27，AUCell 为 226 与 168，NicheNet `single=TRUE` 为 82.9，154 个 KEGG 集合的 singscore 为 72.6，CellOracle 完整 `Net` 为 61.2。Hallmark 上的 singscore 在测试数据集上为 29.0–31.1。规模阶梯上，改写实现在最大共同完成档达到 1.03–156 倍。10,000 基因上的排名共享把参与完整排序的向量由 2,400 降至 800，峰值内存由 466.20 降至 249.41 MiB，ES/NES 逐元素相同；七类评分接到同一张图后，315 项 VISION 一致性统计量逐元素相同。

Relative to the official implementations, the time ratios are 1.27–226: 1.27 for NicheNet with `single=FALSE`, 226 and 168 for AUCell, 82.9 for NicheNet with `single=TRUE`, 72.6 for singscore on 154 KEGG sets, and 61.2 for the full CellOracle `Net`. Hallmark singscore is 29.0–31.1 on the test datasets. On the scale ladders, the rewrite reaches 1.03–156 times at the largest rung completed on both sides. Ranking shared at 10,000 genes reduces the vectors entering a full sort from 2,400 to 800 and peak memory from 466.20 to 249.41 MiB, with element-wise identical ES/NES. After seven classes of scores are joined to one graph, all 315 VISION consistency statistics are element-wise identical.

在测试数据集上，singscore 的官方 R、Python 转写与 Fast 分别为 2.725、2.6940 与 0.0941 秒，GSVA z-score 为 0.959、0.2982 与 0.0213 秒。分析计划获得共享入口后，五个请求都发生了跨方法共享，其中四个请求的核时间缩短 1.16–9.36 倍。

On the test datasets, official R, the Python transcription and Fast take 2.725, 2.6940 and 0.0941 s for singscore, and 0.959, 0.2982 and 0.0213 s for GSVA z-score. Once the analysis plan has a sharing entry point, cross-method sharing occurs in all five requests, and the kernel time of four of them is shorter by 1.16–9.36 times.

总之，本文通过批量计算、按公式保留汇总量、分块执行与中间结果复用，在保持已发表估计量的前提下加快了单细胞基因集评分、调控活性与网络分析，并使多个方法共享同一次准备结果。由此缩短了单细胞分析的整体用时，也减少了重复计算带来的等待，生物信息学研究者因而可以把时间留给真实的生物学研究。

In summary, by batched computation, retaining only the summary quantities a formula reads, blocked execution and reuse of intermediate results, this study speeds up single-cell gene-set scoring, regulatory-activity and network analysis while preserving the published estimators, and lets several methods share one preparation. The single-cell workflow therefore finishes sooner, with less time spent waiting on repeated computation, so bioinformatics researchers can give that time to the biological work itself.

**关键词：** scLazy；单细胞转录组；基因集评分；批量计算；分块算法；中间结果复用

**Keywords:** scLazy; single-cell transcriptomics; gene-set scoring; batched computation; blocked algorithms; intermediate-result reuse

## 引言

单细胞转录组数据仍在增长，同一份数据上的多方法分析已经是常规工作。单细胞 RNA 测序出现后的十年间，单次实验可测定的细胞数呈指数增长 [1]。到 2020 年，已发表的单细胞转录组研究超过 1000 项，鉴定出的细胞类型数随所分析细胞数增加 [2]。高通量方法迄今已分析数亿个单细胞。CZ CELLxGENE Discover 在 2025 年收录的社区数据超过 9300 万个不重复细胞，并且还在增加 [3]。这些数据需要计算上高效、统计上可靠的分析。现有方法尚未完全解决可扩展性，实验规模仍会继续扩大 [4]。

Single-cell transcriptomic data continue to grow, and multi-method analysis of the same dataset is now routine. In the decade after single-cell RNA sequencing appeared, the number of cells measurable in one experiment grew exponentially [1]. By 2020, more than 1,000 single-cell transcriptomic studies had been published, and the number of cell types identified increased with the number of cells analysed [2]. High-throughput methods have profiled hundreds of millions of single cells. In 2025, CZ CELLxGENE Discover reported more than 93 million unique cells in community-contributed datasets, and that count is still growing [3]. These data need analyses that are computationally efficient and statistically reliable. Existing methods have not fully solved scalability, and experiment sizes will keep increasing [4].

与此同时，内存与整机成本上升，使个人研究者和经费有限的课题组更难依靠硬件升级应对数据增长：2026 年的行业预测显示，个人电脑用 DRAM 价格至少翻倍，整机平均售价亦明显上调 [39,40,41,42]。

At the same time, rising memory and system costs make it harder for individual researchers and under-funded groups to respond to data growth by upgrading hardware: industry forecasts for 2026 indicate that DRAM prices for personal computers at least doubled and that average system selling prices rose markedly [39,40,41,42].

研究者往往先评价基因程序，再估计转录因子或配体活性，然后比较调控网络或模拟基因敲除。Scanpy、Bioconductor 与 Seurat 提供了这些任务的软件基础 [5,6,7]。语言智能体已经在这些步骤上写代码并执行。scBench 把 394 道来自真实流程的单细胞题目交给智能体：每题给出数据快照和自然语言任务，智能体在 shell 中执行代码，再交回可自动评分的答案。在同一测试框架下，Claude Opus 4.6 的准确率为 52.8%（95% 区间 48.3–57.2%），Claude Opus 4.5 为 49.9%，Claude Sonnet 4.5 为 44.2% [8]。另一项基准把 Claude 3.7 Sonnet 放进 ReAct、LangGraph 与 AutoGen，让它规划并运行 50 个单细胞组学任务 [9]。在更长的流程上，scBench-Long 要求智能体从接近原始的数据恢复已发表结论；Claude Opus 4.8 配 Claude Code 在 63 次运行中通过 16 次（25.4%），同一记录也包含 GPT-5.5 配 OpenAI Codex 的运行 [10]。这些系统把自然语言转成对已有函数的调用。函数被正确调用之后，计算成本仍取决于它在内部怎样处理数据。

Researchers often score gene programs first, then estimate transcription-factor or ligand activity, and then compare regulatory networks or simulate gene knockouts. Scanpy, Bioconductor and Seurat supply the software for these tasks [5,6,7]. Language agents already write and run code for these steps. scBench gives an agent 394 single-cell problems taken from real workflows: each problem supplies a data snapshot and a natural-language task, the agent executes code in a shell, and a grader scores the returned answer. Under one harness, Claude Opus 4.6 reaches 52.8% accuracy (95% interval 48.3–57.2%), Claude Opus 4.5 reaches 49.9%, and Claude Sonnet 4.5 reaches 44.2% [8]. A second benchmark places Claude 3.7 Sonnet in ReAct, LangGraph and AutoGen and has it plan and run 50 single-cell omics tasks [9]. On longer workflows, scBench-Long asks agents to recover published conclusions from near-raw data; Claude Opus 4.8 with Claude Code passes 16 of 63 runs (25.4%), and the same record includes runs of GPT-5.5 with OpenAI Codex [10]. These systems turn natural language into calls to existing functions. After a function has been called correctly, the cost still depends on how it handles data internally.

许多分析使用相同输入，却各自做相似的准备。多个基因集在同一细胞中读取相同的表达排名，多个评分方法使用相同的基因均值或方差，多个回归目标可能共享预测变量和抽样下标。另有一些实现为了得到计数、均值或方差，先生成并保存完整中间数组。这些重复准备和不再被读取的中间量可以只计算一次。

Many analyses use the same inputs and still repeat similar preparation. Several gene sets read the same expression ranking in the same cell, several scoring methods use the same gene means or variances, and several regression targets may share predictors and sampling indices. Other implementations build and store a full intermediate array in order to obtain a count, a mean or a variance. This repeated preparation and these unread intermediates can be computed once.

AUCell、ssGSEA、aREA、cisTarget 与 VISION 都会用到排名或程序得分 [11,12,13,14,15]。定义相同的准备只做一次，各方法仍按自己的公式汇总结果。

AUCell, ssGSEA, aREA, cisTarget and VISION all use a ranking or a program score [11,12,13,14,15]. Preparation with the same definition is done once, and each method still summarises the result with its own formula.

本文从两个层面减少这些开销。方法内部用批量计算、汇总量、分块执行和中间结果复用改写已有计算。方法之间由 CellWorkflow 共享兼容的统计、排序和网络结果，并把不同尺度的评分交到同一张细胞状态图。智能体调用这些函数时，共享可以前移到制定分析计划的阶段：技能或插件把可跨方法使用的算法放进同一次流程，后面的方法直接读取已经算好的准备结果。这些改动分别对照官方版本、同一 Fast 版本的独立调用与共享调用，以及冻结的旧 Fast 版本，并记录实际减少的计算次数。本文讨论计算实现和输出一致性。各方法的生物学解释仍由原方法和它的适用条件决定。

This paper reduces these costs at two levels. Inside a method, existing computations are rewritten with batched computation, summary quantities, blocked execution and reuse of intermediate results. Across methods, CellWorkflow shares compatible statistics, rankings and networks, and sends scores of different scales to the same cell-state graph. When an agent calls these functions, sharing can move forward to the planning stage: a skill or plugin places algorithms that can be used across methods in one pipeline, and later methods read preparation that has already been computed. The changes are compared with the official implementations, with independent and shared calls of the same Fast version, and with a frozen earlier Fast version. We record how many computations are actually removed. The paper is about the implementation and output consistency. Biological interpretation stays with the original method and its conditions of use.

## 材料与方法

图 1 给出优化的整体结构。上层是跨方法共享的准备层：一个准备结果只计算一次，供多个下游方法读取。下层是单个方法内部的四类求值优化，原理见图 2。

Figure 1 shows the structure of the optimizations. The upper band is the cross-method sharing layer: one prepared result is computed once and read by several downstream methods. The lower band is the four evaluation optimizations inside a single method. Figure 2 shows how they work.

![图 1 / Figure 1. 跨方法共享的整体结构与四类优化的作用位置 / Overall structure of cross-method sharing and where the four optimizations act](figures/fig1_workflow.png)

### 四类计算优化

四类优化改的是计算怎样组织，以及中间结果怎样保留。每一类都先固定目标公式、输入顺序、参数和随机过程，再核对改写后的输出。

The four classes change how a computation is organised and which intermediate results are kept. For each class, the target formula, input order, parameters and random process are fixed first, and the rewritten output is then checked.

**批量计算（A）。** 官方实现常在对象循环里重复同一种乘法或分解。对象之间的运算相同时，这些步骤可以收成一次矩阵乘法或一次批量求解，每个对象读到的乘积保持不变 [16]。目的是去掉循环中的重复调用，同时保持原来的代数关系。CellOracle 的多个回归目标可以共用设计矩阵及其分解。Brunet 更新直接计算矩阵乘积，并用因子矩阵的行和与列和做归一化 [17,18]。浮点求和的次序可能改变，改写后用数值比较核对。

**Batched computation (A).** Official implementations often repeat the same multiplication or factorisation inside a loop over objects. When the operation is the same across objects, those steps can be gathered into one matrix multiplication or one batched solve, and each object still reads the same product [16]. The aim is to remove the repeated calls inside the loop while keeping the original algebraic relation. The regression targets in CellOracle can share one design matrix and its factorisation. The Brunet update computes the matrix product directly and normalises with the row and column sums of the factor matrices [17,18]. The order of floating-point summation can change, so the rewrite is checked by numerical comparison.

**按公式保留汇总量（B）。** 有些输出只读取计数、和、平方和或方差，实现却先生成并保存完整中间数组。原理是只保留目标公式真正读取的量。这些汇总量只服务该公式，不是一般意义上的充分统计量 [43]。CellChat 的置换检验读取超过观测概率的计数，因此该输出不必保存全部置换概率 [19]。CellOracle 在不返回抽样系数时，在计算过程中累加统计量。

**Retaining only the summary quantities a formula reads (B).** Some outputs read only a count, a sum, a sum of squares or a variance, yet the implementation first builds and stores the full intermediate array. The principle is to keep only the quantities the target formula actually reads. These summaries serve that formula only. They are not sufficient statistics in the general sense [43]. The CellChat permutation test reads how many permutations exceed the observed probability, so that output does not need every permutation probability [19]. When CellOracle does not return the sampled coefficients, it accumulates the statistics during the computation.

**流式与分块（C）。** 整份中间结果可能超过可用内存。原理是把同一次计算放进能够放下的块，再合并成原来的估计量 [20]。可释放的中间数组只留在当前块内。整数计数直接累加。浮点归约要检查舍入和极值。分块限制的是临时数组。输入、输出和不能分块的部分仍占内存。例如 CSOmap 若返回完整细胞亲和矩阵，输出空间仍随细胞数的平方增长 [21]。

**Streaming and blocking (C).** A full intermediate result may not fit in the available memory. The principle is to place the same computation in blocks that do fit, then merge the blocks back into the original estimator [20]. A releasable intermediate array stays inside the current block. Integer counts are accumulated directly. Floating-point reductions are checked for rounding and extremes. Blocking limits temporary arrays. The input, the output and any part that cannot be blocked still occupy memory. If CSOmap returns the full cell-affinity matrix, the output still grows with the square of the cell count [21].

**中间结果复用（D）。** 多个集合或多次调用会在相同输入上重复计算排序、矩、分解或网络。原理与消除公共子表达式相同：子式只算一次，后面的使用改为读取 [22]。前提是输入和参数相同。共享对象在一次组合调用中显式传入。细胞集合、基因顺序、表达层或参数改变后，需要重新准备。

**Reuse of intermediate results (D).** Several sets or several calls may recompute a ranking, a moment, a factorisation or a network on the same inputs. The principle is the same as common-subexpression elimination: the subexpression is computed once, and later uses read that copy [22]. This requires the inputs and parameters to be the same. Shared objects are passed explicitly in one combined call. If the cell set, gene order, expression layer or parameters change, they are prepared again.

![图 2 / Figure 2. 四个求值优化 / The four evaluation optimizations](figures/fig2_operators.png)

**表 1. 典型共享对象及其使用条件。**

| 共享对象                | 使用方法                                  | 必须保留的条件                        |
| ------------------- | ------------------------------------- | ------------------------------ |
| 基因均值、方差与标准化表达       | AddModuleScore、VAM、GSVA z-score/PLAGE | 相同细胞、表达层和基因顺序；各方法保留常数基因与对照抽样规则 |
| 一次表达排序              | AUCell、ssGSEA、aREA                    | 相同基因背景；分别派生随机并列秩、整数平均秩和浮点平均秩   |
| 网络构建与张量去噪结果         | scTenifoldNet 与多个 scTenifoldKnk 敲除    | 在各自对称化、方向与转置处理之前共享，参数显式一致      |
| 回归设计矩阵及 Cholesky 分解 | CellOracle 多目标回归                      | 有序预测变量、抽样下标和回归参数相同             |
| 固定先验的排序及截断准备        | NicheNet、cisTarget 各自的重复查询            | 各自保持原基因背景与先验含义；两种先验不互相替代       |
| 固定图的权重、度与稀疏表示       | VISION 多列得分的一致性计算                     | 细胞顺序与图权重相同；得分在细胞轴上另行排名         |

**Table 1. Typical shared objects and the conditions for their use.**

| Shared object                                   | Used by                                            | Conditions that must be preserved                                                                     |
| ----------------------------------------------- | -------------------------------------------------- | ----------------------------------------------------------------------------------------------------- |
| Gene means, variances and standardised expression | AddModuleScore, VAM, GSVA z-score/PLAGE            | Same cells, expression layer and gene order; each method keeps its own constant-gene and control-sampling rules |
| A single expression ranking                     | AUCell, ssGSEA, aREA                               | Same gene background; random tie ranks, integer average ranks and float average ranks are derived separately |
| Network construction and tensor-denoising results | scTenifoldNet and several scTenifoldKnk knockouts  | Shared before their respective symmetrisation, orientation and transpose handling; parameters explicitly identical |
| Regression design matrix and Cholesky factorisation | CellOracle multi-target regression                 | Identical ordered predictors, sampling indices and regression parameters                                |
| Ranking and truncation preparation for fixed priors | Repeated queries within NicheNet and within cisTarget respectively | Each keeps its original gene background and prior meaning; the two priors are not interchangeable        |
| Weights, degrees and sparse representation of a fixed graph | Consistency computation over several VISION score columns | Same cell order and graph weights; scores are ranked separately along the cell axis                     |

一次改写可以同时涉及多类操作，例如共享排序并按细胞分块消费排名。

A single rewrite can involve several classes at once, for example sharing a ranking and consuming it in cell blocks.

### 实现范围与对照设计

基因集评分对照包括 singscore、AUCell、AddModuleScore，以及 GSVA 的 z-score、PLAGE 与 ssGSEA [7,11,12,23,24]。VAM 只比较对角平方距离，不含 Gamma 拟合、CDF 转换和显著性检验 [24]。VIPER-Fast 实现 aREA 内核。官方对照是过滤后基因背景上的 `viper()`（`method="none"`、`minsize=25`、`pleiotropy=FALSE`、`bootstraps=0`），不含 VIPER 的其他流程 [13]。

The gene-set scoring comparisons include singscore, AUCell, AddModuleScore, and the GSVA z-score, PLAGE and ssGSEA [7,11,12,23,24]. VAM is compared only on the diagonal squared distance, without Gamma fitting, CDF transformation or significance testing [24]. VIPER-Fast implements the aREA kernel. The official comparison is a `viper()` call on the filtered gene background (`method="none"`, `minsize=25`, `pleiotropy=FALSE`, `bootstraps=0`) and does not include the other VIPER pipelines [13].

NMF-Fast 包括 NNDSVD 初始化和固定步数的 Brunet KL 更新，不含 R `nmf()` 的其他算法和对象流程 [18]。PAGODA2 对照各基因集的领先奇异值、相应缩放量和同宽随机对照，不输出每个细胞的 PC1 得分。Gram 路径和双方都使用 `irlba` 的路径分开记录 [25]。Arboreto-Fast 的单层树桩、GENIE3 随机森林和 GRNBoost2 分开报告。后两者的随机数发生器与官方版本不同，GRNBoost2 的早停评价量也不同 [26,27]。

NMF-Fast includes NNDSVD initialisation and a fixed number of Brunet KL updates, and not the other algorithms or object workflows of R `nmf()` [18]. The PAGODA2 comparison uses the leading singular value of each gene set, the corresponding scaling quantity and random controls of the same width. It does not return a PC1 score per cell. The Gram path and the path on which both sides use `irlba` are recorded separately [25]. Arboreto-Fast reports single-layer stumps, GENIE3 random forests and GRNBoost2 separately. The latter two use a random-number generator different from the official one, and GRNBoost2 also uses a different early-stopping quantity [26,27].

CellChat 对照通讯概率和置换 P 值，WGCNA 对照指定类型的拓扑重叠矩阵 [19,28]。CellOracle 把完整 `Net` 调用和回归适配层分开界定。scTenifoldNet 把单次网络构建和完整网络比较分开界定。CSOmap 把亲和矩阵和空间嵌入分开界定 [17,21,29]。scTenifoldKnk 的网络准备、固定网络后的虚拟敲除和批量复用分开记录 [30]。cisTarget 评价 recovery AUC 和 NES，VISION 评价给定图上的 Geary 一致性。两者都不包括随机程序、经验 P 值或完整分析对象 [14,15]。

CellChat is compared on communication probabilities and permutation P-values, and WGCNA on the topological overlap matrix of the specified type [19,28]. For CellOracle, the full `Net` call and the regression adapter are recorded separately. For scTenifoldNet, one network construction and the full network comparison are recorded separately. For CSOmap, the affinity matrix and the spatial embedding are recorded separately [17,21,29]. For scTenifoldKnk, network preparation, virtual knockout on a fixed network and batched reuse are recorded separately [30]. cisTarget is assessed on recovery AUC and NES, and VISION on Geary consistency over a given graph. Neither comparison includes random programs, empirical P-values or the complete analysis object [14,15].

### 数据与输入准备

数据包括 10x Genomics 外周血单个核细胞 [31]、Kang 等的刺激后外周血单个核细胞 [32]、肺腺癌表达矩阵、卵巢 CD4 T 细胞矩阵、GSE39582 [33] 和 GSE17536 [34]。基因集与调控资源包括 MSigDB Hallmark 7.5 [36]、KEGG [37]、DoRothEA [38]、NicheNet 配体–靶矩阵 [35]，以及 CSOmap 的 TPM 与配体–受体表 [21]。每个比较单元是一个预先固定的矩阵子集加一个任务。子集在随机种子 21 下抽取。计数矩阵用选定细胞的全部父基因计算文库大小，变换为 $\log(1+\mathrm{counts}/\mathrm{library}\times10^{4})$，再按方差选取基因。已经标准化的矩阵保留其存储值。

The data are 10x Genomics peripheral blood mononuclear cells [31], the stimulated peripheral blood mononuclear cells of Kang et al. [32], a lung adenocarcinoma expression matrix, an ovarian CD4 T-cell matrix, GSE39582 [33] and GSE17536 [34]. The gene-set and regulatory resources are MSigDB Hallmark 7.5 [36], KEGG [37], DoRothEA [38], the NicheNet ligand–target matrix [35], and the CSOmap TPM and ligand–receptor tables [21]. Each comparison unit is one pre-fixed matrix subset plus one task. Subsets were drawn with random seed 21. For count matrices, library size was computed from all parent genes of the selected cells, values were transformed to $\log(1+\mathrm{counts}/\mathrm{library}\times10^{4})$, and genes were then selected by variance. Matrices that were already standardised kept their stored values.

肺腺癌矩阵是自测数据，来自三名患者的肿瘤与癌旁文库，检测方案为 10x 3' 转录组。六个样本 `LC_1A`、`LC_1B`、`LC_2A`、`LC_2B`、`LC_3A` 和 `LC_3B` 分别是患者 `LC_1`、`LC_2` 和 `LC_3` 的肿瘤与癌旁。注释表有 42,227 个细胞。其中 40 个细胞的类型对不上时钟模型的细胞类型名。格式化后保留 42,187 个细胞，肿瘤 22,382 个，癌旁 19,805 个。计时使用 scAgeClock 格式化后的矩阵。前四列是检测方案、细胞类型、组织和性别，其余基因名来自模型的 `h5ad_var.tsv`。计时前去掉这四列，保留已存数值，在种子 21 下抽取 800 个细胞，再按方差选取 2,000 个基因。该数据还没有 GEO 登录号，与下面的公开数据 GSE131907 分开记录，将在后续文章中公开。

The lung adenocarcinoma matrix is in-house data from the tumour and adjacent-normal libraries of three patients, assayed with the 10x 3' transcriptome protocol. The six samples `LC_1A`, `LC_1B`, `LC_2A`, `LC_2B`, `LC_3A` and `LC_3B` are the tumour and adjacent-normal samples of patients `LC_1`, `LC_2` and `LC_3`. The annotation table has 42,227 cells. Forty of them cannot be matched to a cell-type name in the clock model. After formatting, 42,187 cells remain: 22,382 tumour and 19,805 adjacent normal. Timing uses the matrix formatted by scAgeClock. The first four columns are assay, cell type, tissue and sex. The remaining gene names come from the model's `h5ad_var.tsv`. Before timing, those four columns are removed and the stored values are kept. Under seed 21, 800 cells are drawn and 2,000 genes are then selected by variance. This dataset has no GEO accession yet. It is recorded separately from the public GSE131907 data below and will be released in a later article.

卵巢矩阵是 SecActPy 0.2.0 示例中的 `OV_scRNAseq_CD4.h5ad`，数据记录为 10.5281/zenodo.18520356。本地文件与记录中同名对象的字节数和 MD5 一致。该矩阵有 788 个细胞和 27,157 个基因，全部细胞保留。细胞类型为 `CD4_central_memory` 402 个、`CD4_Th1_like` 358 个和 `CD4_naive` 28 个。计数按文库大小变换为 $\log(1+\mathrm{counts}/\mathrm{library}\times10^{4})$，再按方差选取 2,000 个基因。原始记录称它是卵巢癌 CD4 T 细胞子集，没有样本条形码或上游登录号。

The ovarian matrix is `OV_scRNAseq_CD4.h5ad` from the SecActPy 0.2.0 examples. The data record is 10.5281/zenodo.18520356. The local file matches the object of the same name in byte count and MD5. The matrix has 788 cells and 27,157 genes, and all cells are kept. The cell types are `CD4_central_memory` (402), `CD4_Th1_like` (358) and `CD4_naive` (28). Counts were transformed by library size to $\log(1+\mathrm{counts}/\mathrm{library}\times10^{4})$, and 2,000 genes were then selected by variance. The original record calls it an ovarian-cancer CD4 T-cell subset and gives no sample barcodes or upstream accession.

跨方法共享以及第二、第三轮优化沿用 GSE131907 在种子 21 下抽取的原来 800 个细胞，细胞顺序保持不变。2,000 基因和 10,000 基因切片按选定细胞的原始 UMI 均值选取，与官方对照的高方差选基因分开记录。表达先计算 `log1p(counts / library_size × 10000)`。文库大小来自全部 29,634 个父基因，再除以各完整切片的最大值。需要计数的方法读取保存的 counts。Hallmark 匹配后分别保留 49 个和 50 个集合。aREA 的共享实验使用 DoRothEA A/B/C、`likelihood=1`、`minsize=20`，分别留下 21 个和 156 个调控子。这些参数与前面的 `viper()` 对照不同。

Cross-method sharing and the second and third optimization rounds reuse the original 800 cells drawn from GSE131907 under seed 21, in the stored cell order. The 2,000-gene and 10,000-gene slices were selected by mean raw UMI in the chosen cells and are recorded separately from the high-variance gene selection of the official comparison. Expression is computed as `log1p(counts / library_size × 10000)`. Library sizes come from all 29,634 parent genes and are then divided by the maximum of each complete slice. Methods that need counts read the stored counts. Hallmark matching retains 49 and 50 sets. The aREA sharing experiment uses DoRothEA A/B/C with `likelihood=1` and `minsize=20`, leaving 21 and 156 regulons. These parameters differ from the `viper()` comparison above.

评分到图的组合使用同一张细胞状态图：PCA 20 维，28 个近邻，排除自身，权重用 VISION 的距离公式。网络组合使用保存切片的前 128 个基因，把 800 个细胞按顺序分成两组，每组 400 个，并对 MALAT1、FTL 和 TMSB4X 各做一次虚拟敲除。这些分组用来核对计算。真实 cisTarget 实验保留 hg38/refseq-r80/mc9nr 数据库的全部 24,453 个 motif 和原来的 27,015 个基因背景，并载入 49 个 Hallmark 集合涉及的 897 个成员基因列。原始排名和截断阈值的背景不变。这里的 800 是用来定义集合成员来源的细胞数，排名矩阵的行是 motif。

The score-to-graph combination uses one cell-state graph: 20 PCA dimensions, 28 neighbours excluding self, and the VISION distance weights. The network combination uses the first 128 genes of the stored slice, splits the 800 cells in order into two groups of 400, and performs one virtual knockout each of MALAT1, FTL and TMSB4X. These groupings check the computation. The real cisTarget experiment keeps all 24,453 motifs and the original 27,015-gene background of the hg38/refseq-r80/mc9nr database, and loads the 897 member-gene columns from the 49 Hallmark sets. The background of the original ranking and truncation threshold is unchanged. Here, 800 is the number of cells used to define set membership, and the rows of the ranking matrix are motifs.

### 测量协议与基线

实验按四种基线分别组织（表 2），各自报告结果。

The experiments are organised under four baselines (Table 2), each reported separately.

**表 2. 实验系列、比较对象与计时范围。**

| 实验系列    | 比较对象               | 环境与重复                                               | 核时间范围                                   |
| ------- | ------------------ | --------------------------------------------------- | --------------------------------------- |
| 官方版本主对照 | 指定官方函数与改写实现        | Linux、AMD EPYC 7543、16 个逻辑 CPU；每侧三个新进程，每次先 Fast 后官方版本 | 外层导入和表达读入后至最终写出前；区间内的排名/对照读取及 R 子进程适配计入 |
| 跨方法共享   | 同版本 Fast 独立调用与共享调用 | macOS arm64；每侧三个新进程，交替顺序                            | 组合准备与计算；排除导入、公共输入读取、公共集合/先验匹配及写出        |
| 第二轮优化   | 冻结旧 Fast 与第二轮实现    | macOS arm64；每侧三个新进程，交替顺序                            | 新增准备与计算；公共读取和写出排除                       |
| 第三轮优化   | 完整第二轮工作树与第三轮实现     | macOS arm64；每侧三个新进程，交替顺序                            | 新增准备与计算；公共读取、导入和写出排除；motif 下载另记         |

**Table 2. Experiment series, compared objects and timing scope.**

| Experiment series                        | Compared objects                                    | Environment and replicates                                                                                   | Kernel-time range                                                                                                          |
| ---------------------------------------- | --------------------------------------------------- | ------------------------------------------------------------------------------------------------------------ | -------------------------------------------------------------------------------------------------------------------------- |
| Official-implementation comparison (main) | Specified official functions vs. rewritten implementation | Linux, AMD EPYC 7543, 16 logical CPUs; three fresh processes per side, Fast first and official afterwards each time | From after the outer imports and expression reading to just before the final write-out; ranking/control reads and R-subprocess adaptation within this interval are included            |
| Cross-method sharing                     | Independent vs. shared calls of the same Fast version | macOS arm64; three fresh processes per side, alternating order                                                | Combined preparation and computation; imports, common input reading, common set/prior matching and write-out excluded      |
| Second-round optimization                | Frozen earlier Fast vs. second-round implementation  | macOS arm64; three fresh processes per side, alternating order                                                | New preparation and computation; common reading and write-out excluded                                                     |
| Third-round optimization                 | Complete second-round work tree vs. third-round implementation | macOS arm64; three fresh processes per side, alternating order                                                | New preparation and computation; common reading, imports and write-out excluded; motif download recorded separately        |

上述对照把 BLAS、OpenMP 和算法线程上限设为 1。性能取三次测量的中位数。官方主对照机器是 Linux 5.15.0-113-generic、AMD EPYC 7543（16 个逻辑 CPU），MemTotal 为 96,806,260 kB。R 与 Python 版本为 4.5.3 和 3.12。主要官方版本为 singscore 1.30、GSVA 2.4.4、AUCell 1.32、NMF 0.28 和 CellOracle 0.18.0。跨方法共享以及第二、第三轮优化在 macOS arm64 上测量，与官方主对照分开报告。第三轮记录的环境是 Python 3.12.14、NumPy 2.5.3、SciPy 1.18.1 和 OpenBLAS 0.3.34。CellOracle 另外使用 pandas 3.0.6 和 scikit-learn 1.9.1。环境和每次测量都保存在各实验记录中。作为顺序敏感性补充，在 pbmc3k 切片上对 singscore、GSVA z-score 和 AUCell 各做 5 对新进程，并用种子 21 随机化“先 Fast / 先官方”的顺序。这一组单独报告，不替换主对照。已发表仓库含结果表和部分计时记录。完整的 `paper_benchmark` 驱动、`naive-py` 脚本和智能体案例驱动不在该树中，结果表本身不能重新核定计时边界、参数和输出范围。

In these comparisons the BLAS, OpenMP and algorithm thread limits were set to 1. Performance is the median of three measurements. The official main comparison ran on Linux 5.15.0-113-generic and an AMD EPYC 7543 (16 logical CPUs), with MemTotal 96,806,260 kB. The R and Python versions were 4.5.3 and 3.12. The main official package versions were singscore 1.30, GSVA 2.4.4, AUCell 1.32, NMF 0.28 and CellOracle 0.18.0. Cross-method sharing and the second and third optimization rounds were measured on macOS arm64 and are reported separately from the official main comparison. The third-round environment was Python 3.12.14, NumPy 2.5.3, SciPy 1.18.1 and OpenBLAS 0.3.34. CellOracle also used pandas 3.0.6 and scikit-learn 1.9.1. Environments and every measurement are stored with the experiment records. As an order-sensitivity supplement, singscore, GSVA z-score and AUCell were each run as five fresh process pairs on the pbmc3k slice, with the Fast-first or official-first order randomised under seed 21. That group is reported on its own and does not replace the main comparison. The published repository contains the result tables and some timing records. The full `paper_benchmark` driver, the `naive-py` script and the agent-case driver are not in that tree, so the tables alone do not re-establish the timing boundaries, parameters or output ranges.

时间比是同一比较单元的基线中位核时间除以优化后的中位核时间。主对照的峰值常驻内存（RSS）用 `/usr/bin/time -v` 采集整个子进程的生命周期。共享实验的 Python RSS 在计算结束、结果序列化之前读取，包含解释器、依赖、输入和结果数组。Linux 的 KiB 除以 1,024，macOS 的字节除以 $2^{20}$，统一记为 MiB。表 7 为了和源表核对，仍用源表的十进制 GB。

The time ratio is the baseline median kernel time of one comparison unit divided by the optimized median kernel time. Peak resident set size (RSS) in the main comparison is collected over the whole subprocess with `/usr/bin/time -v`. In the sharing experiments, Python RSS is read after the computation and before the results are serialized. It includes the interpreter, dependencies, inputs and result arrays. Linux KiB is divided by 1,024 and macOS bytes by $2^{20}$, and both are reported in MiB. Table 7 keeps the decimal GB of its source table so the two can be checked against each other.

### 输出一致性与规模测试

官方主对照的一般逐元素标准是最大绝对误差小于 $10^{-6}$。CellOracle 的全部统计量另外使用该包测试中的 $2\times10^{-4}$ 绝对容差。PLAGE 在比较前对齐符号。AUCell 使用同一次预先生成的 R 排名，计时不含排名生成。AddModuleScore 使用 Seurat 以 `nbin=24`、`ctrl=50` 生成的同一组对照基因。这样核对的是相同随机输入下的评分计算。Brunet 的计时包括各自的初始化和 2,000 步更新。数值核对另用一份共享的 R 初值。GENIE3 和 NicheNet 多配体森林比较的是重要性排序的相关性，不要求逐元素相同。相关计算前，官方的转录因子×靶基因矩阵与改写的靶基因×转录因子矩阵先转置对齐。GENIE3 使用 1,000 棵树。GRNBoost2 使用学习率 0.01、子样本比例 0.9、特征比例 0.1、树深 3、最多 5,000 轮和 25 轮早停窗口。早停评价量的差异另行分析。

The usual element-wise criterion in the official main comparison is a maximum absolute error below $10^{-6}$. All CellOracle statistics also use the $2\times10^{-4}$ absolute tolerance from that package's tests. Signs are aligned before PLAGE is compared. AUCell uses one pre-generated R ranking, and the timing excludes ranking generation. AddModuleScore uses the same control genes generated by Seurat with `nbin=24` and `ctrl=50`. This checks the scoring computation under the same random inputs. The Brunet timing includes each side's own initialisation and 2,000 updates. The numerical check uses a shared R initial value. GENIE3 and the NicheNet multi-ligand forest are compared by the correlation of importance ranks, not element by element. Before that correlation, the official transcription-factor by target-gene matrix and the rewritten target-gene by transcription-factor matrix are aligned by transposition. GENIE3 uses 1,000 trees. GRNBoost2 uses a learning rate of 0.01, a subsample fraction of 0.9, a feature fraction of 0.1, a tree depth of 3, at most 5,000 rounds and a 25-round early-stopping window. The difference in the early-stopping quantity is analysed separately.

共享实验逐项检查输出、基因与细胞身份、随机抽样及实际调用次数。第三轮 cisTarget 的绝对与相对容差均为 $10^{-12}$，CellOracle 系数与统计表分别为 $10^{-10}$、$10^{-8}$；各实验采用其预设判定标准。

The sharing experiments check outputs, gene and cell identities, random sampling and the actual number of calls item by item. In the third round, the absolute and relative tolerances for cisTarget are both $10^{-12}$, and those for the CellOracle coefficients and statistics tables are $10^{-10}$ and $10^{-8}$, respectively; each experiment uses its own pre-set criterion.

合成规模阶梯使用种子 21。每一档每侧保留一次或三次独立进程，取中位数。具体重复次数见逐档工作簿。官方侧超过 180 秒、非零退出或内存不足，记为删失。Fast 的核时间上限是 900 秒，完整进程墙钟上限是 1,020 秒。官方侧第一次删失后，不再启动更高档。Python 阶梯的计时包含算法包导入。官方侧在 `library` 之后计时。停止阈值和计时范围不同，所以各阶梯的完成情况只适用于本文的计时协议。CSOmap 阶梯包含对示例细胞的复制和微小扰动，按扩展后的输入报告。

The synthetic scale ladders use seed 21. Each rung keeps one or three independent processes per side and reports the median. The exact replicate count is in the per-rung workbook. On the official side, a run longer than 180 s, a non-zero exit or an out-of-memory stop is censored. The Fast limits are 900 s of kernel time and 1,020 s of wall-clock time for the full process. After the first official censoring, no higher rung is started. Python ladder timing includes importing the algorithm package. The official side is timed after `library`. Because the stopping thresholds and the timed intervals differ, whether a ladder finishes applies only to this timing protocol. The CSOmap ladder replicates the example cells and adds a small perturbation, and is reported on that extended input.

## 结果

本节按图 1 的两层结构组织：时间与内存对比、算子消融与单包版本更新考察方法内部（第一层）的改写，跨方法共享考察方法之间（第二层）的复用，第二、第三轮优化则分别在这两层上继续推进。

In this section, the time and memory comparison, the operator ablation and the single-package version updates examine rewrites internal to a method (the first level), cross-method sharing examines reuse between methods (the second level), and the second and third rounds of optimization advance each of these two levels further.

### 时间与内存对比

图 3 汇总各任务在全部数据集上的时间比与内存比。柱端为同一任务跨数据集的中位数，线段为该任务的最小值与最大值；仅有单一数据集的任务不显示线段，此时柱端即该数据集的比值。横轴为对数坐标，竖线为 1 倍，右侧表示改写实现更短或峰值内存更低。

Figure 3 summarises the time and memory ratios of each task across all datasets. The end of each bar is the median of that task's ratios across datasets and the line segment spans its minimum and maximum; tasks with a single dataset show no line segment, in which case the end of the bar is the ratio of that dataset. The horizontal axis is logarithmic, the vertical line marks 1×, and the right-hand side indicates that the rewritten implementation is faster or uses less memory.

图 3 先排除两类不按“改写更快”读的结果：GRNBoost2 因早停评价量与官方版本不同而不计入该图；PAGODA2 的 `irlba` 路径计入该图，但中位时间比为 0.26（0.24–0.28），官方更短。其余任务的核时间均短于官方版本，比值从 NicheNet `single=FALSE` 的 1.27 与 Brunet 的 3.63，到 AUCell 在两个数据集上的 226 与 168、NicheNet `single=TRUE` 的 82.9 与 CellOracle 完整 `Net` 的 61.2。AUCell 的这两个比值不能写成可复用准备占比高：补充图 S1 中该占比为 0，主对照的计时又不含排名生成，其核窗口的 70.70% 是 recovery AUC 公式内部的集合内排序。规模效应在同一矩阵上可直接观察到：把 PBMC 的集合由 Hallmark 换成 154 个 KEGG 集合后，官方中位时间由 2.725 秒增至 7.307 秒，改写实现仅由 0.094 秒增至 0.101 秒，时间比由 29.0 升至 72.6——这一条的准备成本基本不随集合数增长。GRNBoost2 在 PBMC 80×40 上的时间比是 1.83，在 5,000 细胞的规模阶梯上是 0.0090（作者 3.8868 秒，改写 432.245 秒）；1.83 只描述前一个子集。

Figure 3 first sets aside two results that are not read as “rewrite faster”: GRNBoost2 is excluded because its early-stopping criterion differs from the official version, and the PAGODA2 `irlba` path is included but has a median time ratio of 0.26 (0.24–0.28), so the official side is shorter. On every remaining task the kernel time is shorter than the official version, from NicheNet with `single=FALSE` at 1.27 and Brunet at 3.63 up to AUCell at 226 and 168 on the two datasets, NicheNet with `single=TRUE` at 82.9 and the full CellOracle `Net` at 61.2. The two AUCell ratios cannot be described as a high share of reusable preparation: that share is 0 in Figure S1, the main-comparison timing excludes ranking generation, and 70.70% of the kernel window is within-set sorting inside the recovery-AUC formula. The scale effect is directly visible on one matrix: replacing the Hallmark sets of the PBMC slice with 154 KEGG sets raises the official median from 2.725 s to 7.307 s while the rewrite moves only from 0.094 s to 0.101 s, lifting the ratio from 29.0 to 72.6; on this task the preparation cost barely grows with the number of sets. GRNBoost2 has a time ratio of 1.83 on PBMC 80×40 and 0.0090 on the 5,000-cell scale ladder (official 3.8868 s, rewrite 432.245 s); 1.83 describes only the former subset.

图 3B 仅包含两侧均记录峰值常驻内存（RSS）的任务，内存数值包含解释器。内存比的分布与时间比并不重合：物化整份中间数组的任务内存比在 6.5–14.8（singscore 6.54、GSVA z-score 14.8、NicheNet 多配体森林 6.71），而本身不物化大数组的 CellOracle 两侧约 1.00。内存收益来自不再保留中间数组，而不是求值本身变快。`single=TRUE` 的 NicheNet 缺少成对峰值内存，因此仅进入时间比。

主对照固定了“先 Fast 后官方版本”的顺序。另做一组交替顺序的敏感性实验（pbmc3k 切片，三个任务各 5 对全新子进程，顺序按种子 21 随机化）：时间比为 36.25、63.88 与 168.71，自助 95% 置信区间下界均远大于 1，结论不随运行顺序改变。按顺序分层后，官方臂在“先官方”与“先 Fast”配对中各有更短的情形，方向并不一致，未出现“先跑 Fast 系统性使官方变慢”的模式，散度主要来自官方臂。本组与主对照存在会话间偏移，主对照记录与图 3 保持不变。

The main comparison fixed the order “Fast first, then the official version”. A sensitivity experiment with alternating order (pbmc3k slice, five fresh subprocess pairs per task, order randomised with seed 21) gives ratios of 36.25, 63.88 and 168.71 with bootstrap 95% confidence intervals whose lower bounds are all far above 1, so the conclusion does not depend on the running order. Stratified by order, the official side is shorter in some “official first” pairs and in some “Fast first” pairs, with no consistent direction and no pattern in which running Fast first systematically slows the official side; the dispersion comes mainly from the official side. This group shows a session-to-session offset against the main comparison, and the main comparison records and Figure 3 are left unchanged.

Figure 3B includes only tasks for which both sides recorded peak RSS. The memory ratios do not coincide with the time ratios: the memory ratio is 6.5–14.8 for tasks that materialise whole intermediate arrays (singscore 6.54, GSVA z-score 14.8, the NicheNet multi-ligand forest 6.71), whereas CellOracle, which does not materialise a large array, is about 1.00 on both sides. The memory gain comes from no longer retaining intermediate arrays rather than from faster evaluation. NicheNet with `single=TRUE` lacks a paired peak memory and therefore enters the time ratio only.

另有几组对照单独报告，不并入图 3。线程上限 1、4、16 的比较只覆盖两个子集上的 singscore 与 GSVA z-score：改写实现的耗时基本不随线程上限变化，而 GSVA z-score 的官方时间随线程上限上升。CellChat 与 WGCNA 的早期合成墙钟把改写侧线程上限设为 16 [19,28]，两者的优势均随规模扩大而增加，输出与官方一致（CellChat 的通讯概率最大绝对差 $1.67\times10^{-16}$，WGCNA 的拓扑重叠矩阵最大绝对误差为 0）。在改写版本之间的另一次比较中，改用分块计数后冷启动峰值内存削减 85.7%。

Several further groups are reported separately and are not merged into Figure 3. The thread-limit 1, 4 and 16 comparison covers singscore and GSVA z-score on two subsets only: the rewrite's time is essentially unchanged by the thread limit while the official GSVA z-score time rises with it. The earlier synthetic wall-clock experiments for CellChat and WGCNA set the rewrite's thread limit to 16 [19,28]; in both, the advantage grows with scale and the output agrees with the official side (CellChat's maximum absolute difference in communication probability is $1.67\times10^{-16}$, and WGCNA's stored topological overlap matrix has a maximum absolute error of 0). In a separate comparison between rewrite versions, switching to blocked counting cuts cold-start peak memory by 85.7%.

![图 3 / Figure 3. 单线程时间比与内存比 / Single-threaded time and memory ratios](figures/fig3_time_memory.png)

### 语言与运行时对照

主对照以 R 官方实现为基线、Python 改写实现为对照，比值里同时有语言和运行时的差异。同一 PBMC 切片（800 细胞 × 2,000 基因，Hallmark，线程上限 1）上另有一条纯 Python 转写（`naive-py`）。它不调用 Fast 的共享或复用，每个基因集各自重新排序或重新做标准化，并保留完整中间数组。它的输出与 Fast 逐元素相同（最大绝对差为 0）。官方 GSVA z-score 在集合循环之前做一次 `t(scale(t(X)))`。这条转写按集合重复标准化，比官方实现多做了重复计算，脚本也未随仓库提供。

The main comparison uses the official R implementations as the baseline and the Python rewrites as the comparator, so the ratios mix language and runtime. On the same PBMC slice (800 cells × 2,000 genes, Hallmark, thread limit 1) there is also a pure-Python transcription (`naive-py`). It does not call the Fast sharing or reuse paths. Each gene set is re-sorted or re-standardised, and the full intermediate arrays are kept. Its output matches Fast element by element (maximum absolute difference 0). Official GSVA z-score standardises once, with `t(scale(t(X)))` before the set loop. The transcription re-standardises per set, so it repeats work the official implementation does once. Its script is not in the repository.

**表 3. 同语言时间比。** 官方与 Fast 的中位时间取自主对照，`naive-py` 为 3 个新进程的中位数。`R_naive` = 官方 R / `naive-py`，`R_algo` = `naive-py` / Fast，`R_total` = 官方 R / Fast。按定义，`R_naive` × `R_algo` = `R_total`。这两列仍是相邻时间比，语言和算法还混在一起。


| 任务 | 官方 R（秒） | naive-py（秒） | Fast（秒） | R_naive | R_algo | R_total | 乘积相对误差 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| singscore | 2.725 | 2.6940 | 0.0941 | 1.01 | 28.6 | 29.0 | $1.2\times10^{-16}$ |
| GSVA z-score | 0.959 | 0.2982 | 0.0213 | 3.22 | 14.0 | 45.0 | 0 |


**Table 3. Same-language time ratios.** The official and Fast median times come from the main comparison, and `naive-py` is the median of three fresh processes. `R_naive` = official R / `naive-py`, `R_algo` = `naive-py` / Fast and `R_total` = official R / Fast. By definition `R_naive` × `R_algo` = `R_total`. The two columns remain adjacent time ratios, with language and algorithm still mixed.

| Task | Official R (s) | naive-py (s) | Fast (s) | R_naive | R_algo | R_total | Product relative error |
| --- | --- | --- | --- | --- | --- | --- | --- |
| singscore | 2.725 | 2.6940 | 0.0941 | 1.01 | 28.6 | 29.0 | $1.2\times10^{-16}$ |
| GSVA z-score | 0.959 | 0.2982 | 0.0213 | 3.22 | 14.0 | 45.0 | 0 |


singscore 的 `R_naive` 为 1.01：这次 Python 转写和官方 R 用时接近。28.6 仍是转写与 Fast 的时间比，还没有把算法贡献单独拆出来。GSVA z-score 的 14.0 里含有转写按集合重复、官方只做一次的标准化，这些重复工作不在官方实现里。图 3 的比值因此不能一律读成算法收益。AUCell 没有做这条对照。它的官方臂读取预先生成的排名，计时不含排名生成，226 与 168 是评分步骤的核时间比。完整 AUCell 流程的加速没有在这里测量。

For singscore, `R_naive` is 1.01: this Python transcription and official R took similar time. The value 28.6 is still the ratio of that transcription to Fast, and the algorithmic share has not been split out. For GSVA z-score, 14.0 includes standardisation that the transcription repeats per set and the official implementation performs once. That repeated work is absent from the official implementation. The ratios in Figure 3 therefore cannot all be read as algorithmic gains. AUCell was not run in this control. Its official arm reads a pre-generated ranking, the timing excludes ranking generation, and 226 and 168 are kernel-time ratios of the scoring step. A speed-up of the full AUCell workflow was not measured here.

### 算子使用与消融实验

图 4 标出各计算步骤用到的优化类型，填色表示采用、空白表示未用（四列依次为批量计算、按公式保留汇总量、流式与分块、中间结果复用）；格子只表示是否采用，不表示时间或内存。

Figure 4 marks which optimisations each computational step uses, with filled cells denoting use and blank cells non-use (the four columns are batched computation, retaining only the summary quantities a formula reads, streaming and blocking, and reuse of intermediate results); the cells indicate use only and do not encode time or memory.

![图 4 / Figure 4. 各计算步骤使用的四类优化 / The four optimization classes used by each computational step](figures/fig4_operator_occupancy.png)

图 5 按算法分栏，深色柱为启用相应优化的路径，同色浅柱为关闭该步之后的路径。消融比较的是 Fast 内部打开或关闭某一步。它没有把官方调用栈和 Fast 调用栈逐步对齐。singscore 在 `share_ranks=False` 时为 3.095 秒，共享排序时为 0.094 秒，这条 Fast 路径上重复排序更慢。相对官方的 29 倍是否主要来自消除重复排序，这个比较没有回答。同一子式在多个对象上共用一次可以少做很多计算（NNDSVD 由三个秩各分解一次改为一次 Gram）。步骤本身很便宜时，共享只带来很小的差别。scTenifoldNet 的 2,000 基因结果为单次运行：secular 路径 13.5 秒，直接奇异值分解为 7,914 秒 [29,30]。这里替换的是求特征值的估计量，等价性在 40 基因的小例上验证。

Figure 5 is divided by algorithm. Dark bars are the path with the optimisation on, and light bars of the same colour are the path with that step off. The ablations compare Fast with one step on or off. They do not line up the official call stack with the Fast call stack. singscore takes 3.095 s with `share_ranks=False` and 0.094 s with the shared ranking, so repeated ranking is slower on this Fast path. Whether the 29-fold gap against the official implementation comes mainly from removing repeated ranking is not answered by this comparison. Reusing one subexpression across several objects can remove a large amount of work (NNDSVD drops from one factorisation per rank to a single Gram). When the step is already cheap, sharing changes the time only a little. The 2,000-gene scTenifoldNet result is a single run: 13.5 s on the secular path and 7,914 s for direct singular value decomposition [29,30]. The estimator used for the eigenvalues is what changes, and its equivalence was checked on a 40-gene example.

![图 5 / Figure 5. 算子消融的核时间 / Kernel time of the operator ablations](figures/fig5_ablation.png)

为确认时间实际花在哪里，本文进一步对官方实现做了剖面（补充图 S1，明细见补充表 S1–S3）。在线程上限 1、800×2,000 的核窗口内，singscore、GSVA z-score 与 AUCell 的可复用准备占比分别为 96.97%、4.96% 与 0，中位数为 4.96%。三者机制不同：singscore 的 95.45% 落在逐集合的离散度估计（`dispersionFun = mad`）上，官方评分公式不读取这个返回值。当前 Fast 仍计算 MAD 并返回 dispersion。29 倍是否来自省掉该量，这份剖面没有说明。GSVA z-score 的 95.04% 是集合循环之前的一次 `t(scale(t(X)))`；AUCell 的 70.70% 是 `.auc` 对集合内秩的排序，属于 recovery AUC 公式本身，共享一次全排名也无法去除。该占比随基因数下降。沿细胞轴放到 10^5 细胞后仍未上升。这一组是插桩墙钟，未插桩核时间没有测。剖面用来定位可以去掉的计算，收益大小随任务和规模变化。AUCell 在图 3 中的 226 与 168，以及后文 CellOracle 与 CellChat 的方向反转，都不在这份剖面的解释范围内。

To establish where the time actually goes, we profiled the official implementations (Figure S1; details in Tables S1–S3). Inside the kernel window at a thread limit of 1 on 800×2,000, the reusable-preparation share is 96.97% for singscore, 4.96% for GSVA z-score and 0 for AUCell, and the median is 4.96%. The three mechanisms differ. For singscore, 95.45% falls on a per-set dispersion estimate (`dispersionFun = mad`) that the official score formula does not read. The current Fast code still computes the MAD and returns dispersion. Whether the 29-fold ratio comes from dropping that quantity is not shown by this profile. 95.04% of the GSVA z-score time is a single `t(scale(t(X)))` before the set loop; and 70.70% of the AUCell window is `.auc` sorting within-set ranks, which is the recovery-AUC formula itself and cannot be removed by sharing one global ranking. The share falls as the gene count rises. It also stays flat when the cell axis is scaled to 10^5 cells. That group is instrumented wall clock; uninstrumented kernel time was not measured. Profiling locates computation that can be removed, and the size of the gain depends on the task and the scale. AUCell's 226 and 168 in Figure 3, and the later direction reversals of CellOracle and CellChat, lie outside what this profile explains.

![补充图 S1 / Figure S1. 官方实现核窗口的六类时间构成 / Composition of kernel-window time in the official implementations](figures/figS1_e3_profile.png)

**补充图 S1. 官方实现核窗口的六类时间构成。** 线程上限 1，800×2,000，Hallmark；柱为该次剖面样本的比例，六类之和为 100%，明细见补充表 S1–S3。Rprof 的实际采样间隔为 0.010 秒。

**Figure S1. Composition of kernel-window time in the official implementations.** Thread limit 1, 800×2,000, Hallmark; the bars are the share of that profile's samples and the six classes sum to 100%, with details in Tables S1–S3. The effective Rprof sampling interval was 0.010 s.

### 跨方法共享进一步减少排序与网络构建

在同版本 Fast 独立调用的基础上，CellWorkflow 进一步省去方法之间的重复准备（表 4）：统计组合把均值、方差与标准化的调用各降至 1 次，排名组合把参与完整排序的向量由 2,400 个降至 800 个，并恢复各方法自己的并列秩规则。

Building on independent calls of the same Fast version, CellWorkflow further removes duplicated preparation between methods (Table 4): the statistics combination reduces the calls to the mean, variance and standardisation to one each, and the ranking combination reduces the vectors participating in a full sort from 2,400 to 800, restoring each method's own tie-rank rules.

**表 4. GSE131907 同一批 800 细胞上的独立与共享调用。** 时间和 RSS 为每侧三个新进程的中位数；箭头表示独立 Fast → 共享 Fast。

| 工作负载                    | 实际规模              | 时间（秒）             | 时间比  | RSS（MiB）        |
| ----------------------- | ----------------- | ----------------- | ---- | --------------- |
| 基因统计共享                  | 2,000 基因          | 0.07308 → 0.06626 | 1.10 | 142.45 → 140.14 |
| 基因统计共享                  | 10,000 基因         | 0.35210 → 0.30435 | 1.16 | 523.16 → 521.50 |
| AUCell、ssGSEA、aREA 排序共享 | 2,000 基因          | 0.16423 → 0.11905 | 1.38 | 185.36 → 163.52 |
| AUCell、ssGSEA、aREA 排序共享 | 10,000 基因         | 0.66253 → 0.43337 | 1.53 | 466.20 → 249.41 |
| 网络比较与三个虚拟敲除             | 128 基因；两组各 400 细胞 | 0.12098 → 0.09232 | 1.31 | 116.58 → 114.81 |
| 七类评分到固定 VISION 图        | 2,000 基因；315 列得分  | 0.25063 → 0.19904 | 1.26 | 211.72 → 202.91 |

**Table 4. Independent and shared calls on the same 800 cells of GSE131907.** Times and RSS are medians over three fresh processes per side; arrows denote independent Fast → shared Fast.

| Workload                                        | Actual scale                  | Time (s)          | Ratio | RSS (MiB)       |
| ----------------------------------------------- | ----------------------------- | ----------------- | ----- | --------------- |
| Shared gene statistics                          | 2,000 genes                   | 0.07308 → 0.06626 | 1.10  | 142.45 → 140.14 |
| Shared gene statistics                          | 10,000 genes                  | 0.35210 → 0.30435 | 1.16  | 523.16 → 521.50 |
| Ranking shared by AUCell, ssGSEA and aREA       | 2,000 genes                   | 0.16423 → 0.11905 | 1.38  | 185.36 → 163.52 |
| Ranking shared by AUCell, ssGSEA and aREA       | 10,000 genes                  | 0.66253 → 0.43337 | 1.53  | 466.20 → 249.41 |
| Network comparison and three virtual knockouts  | 128 genes; two groups of 400 cells each | 0.12098 → 0.09232 | 1.31  | 116.58 → 114.81 |
| Seven classes of scores onto a fixed VISION graph | 2,000 genes; 315 score columns | 0.25063 → 0.19904 | 1.26  | 211.72 → 202.91 |

该层次的收益量级明显小于方法内部改写：六项组合的核时间比为 1.10–1.53。10,000 基因排名组合的核时间为 0.66253 → 0.43337 秒（1.53），同一记录的子进程墙钟中位数为 1.277 → 1.047 秒（1.22）；加入进程内其余开销后，加速小于核时间比。峰值内存的下降更突出——该组合由 466.20 降至 249.41 MiB（46.5%），来自共享排序与按块派生、消费排名。

The gains at this level are markedly smaller than those from rewriting inside a method: the six combinations give kernel-time ratios of 1.10–1.53. For the 10,000-gene ranking combination the kernel time is 0.66253 → 0.43337 s (1.53), while the median subprocess wall clock in the same record is 1.277 → 1.047 s (1.22); once the other costs inside the process are included, the speed-up is smaller than the kernel-time ratio. The fall in peak memory is more pronounced — that combination drops from 466.20 to 249.41 MiB (46.5%), arising from sharing the ranking and deriving and consuming it in blocks.

输出一致性方面，排名组合的 ES/NES、统计组合中除 VAM 以外的全部评分、以及连接同一张图后的 315 项 VISION 一致性结果均逐元素相同（VAM 的最大绝对差为 $2.27\times10^{-13}$ 与 $4.55\times10^{-13}$）。

On output consistency, the ES/NES of the ranking combination, every statistic-combination score except VAM, and all 315 VISION consistency results after joining the same graph are element-wise identical (VAM's maximum absolute differences are $2.27\times10^{-13}$ and $4.55\times10^{-13}$).

### 重复查询的准备成本仍可继续减少

第二轮在已共享表达排序的旧 Fast 版本上，继续减少集合成员准备、对照抽样准备与固定先验处理（表 5）。

On the earlier Fast version that already shared the expression ranking, the second round further reduces set-member preparation, control-sampling preparation and fixed-prior handling (Table 5).

**表 5. 第二轮优化相对冻结旧 Fast 版本的结果。** 输入均来源于原 800 个细胞；RSS 为进程峰值，箭头表示旧 → 新。

| 工作负载                                  | 时间（秒）             | 时间比  | RSS（MiB）        |
| ------------------------------------- | ----------------- | ---- | --------------- |
| AMS 与已共享的 AUCell/ssGSEA/aREA，2,000 基因 | 0.16617 → 0.11498 | 1.45 | 194.52 → 126.39 |
| CellOracle，274 目标、200 次抽样             | 0.93370 → 0.64760 | 1.44 | 302.81 → 308.88 |
| NicheNet，800 细胞一次评分                   | 2.44119 → 1.33561 | 1.83 | 199.59 → 142.69 |
| NicheNet，同一先验、49 个观测响应集合              | 1.31376 → 0.17562 | 7.48 | 167.02 → 120.36 |
| scTenifoldNet PCR，2,000 基因            | 0.52358 → 0.56136 | 0.93 | 284.09 → 227.94 |

**Table 5. Results of the second-round optimization relative to the frozen earlier Fast version.** All inputs come from the original 800 cells; RSS is the process peak and arrows denote old → new.

| Workload                                             | Time (s)          | Ratio | RSS (MiB)       |
| ---------------------------------------------------- | ----------------- | ----- | --------------- |
| AMS and the already shared AUCell/ssGSEA/aREA, 2,000 genes | 0.16617 → 0.11498 | 1.45  | 194.52 → 126.39 |
| CellOracle, 274 targets, 200 samplings               | 0.93370 → 0.64760 | 1.44  | 302.81 → 308.88 |
| NicheNet, one scoring pass over 800 cells            | 2.44119 → 1.33561 | 1.83  | 199.59 → 142.69 |
| NicheNet, same prior, 49 observed response sets      | 1.31376 → 0.17562 | 7.48  | 167.02 → 120.36 |
| scTenifoldNet PCR, 2,000 genes                       | 0.52358 → 0.56136 | 0.93  | 284.09 → 227.94 |

这一轮的时间比为 0.93–7.48，收益集中在准备可被真正去除的路径上：同一先验下的 49 个观测响应集合由 1.31376 秒降至 0.17562 秒（7.48 倍），而 scTenifoldNet 的分块 PCR 略慢（0.93 倍）——分块本身有开销，只有当省下的中间数组足够大时才划算。时间缩短也不等于内存下降：CellOracle 的峰值 RSS 由 302.81 升至 308.88 MiB，时间比仍为 1.44。数值上，各工作负载的评分、系数与网络输出与旧版相同或在一阶容差内一致（CellOracle 系数与统计量的最大绝对差为 $1.53\times10^{-15}$ 与 $6.54\times10^{-13}$）。CSOmap 亲和阶段按 R 累计分配量由 31.92 降至 10.22 MiB（该指标为过程累计分配量，与峰值 RSS 不是同一度量）。

This round gives time ratios of 0.93–7.48, with the gains concentrated on paths where the preparation can genuinely be removed: 49 observed response sets under a single prior fall from 1.31376 s to 0.17562 s (7.48-fold), whereas the blocked PCR in scTenifoldNet is slightly slower (0.93-fold) — blocking has its own overhead and pays off only when the intermediate array it saves is large enough. A shorter time is not the same as lower memory: CellOracle's peak RSS rises from 302.81 to 308.88 MiB while its time ratio remains 1.44. Numerically, the scores, coefficients and networks of each workload are identical to the earlier version or agree within first-order tolerance (CellOracle's maximum absolute differences for coefficients and statistics are $1.53\times10^{-15}$ and $6.54\times10^{-13}$). The cumulative R allocation of the CSOmap affinity stage falls from 31.92 to 10.22 MiB (a cumulative allocation over the process, not the same measure as peak RSS).

### 真实排名库与跨批次共享扩展了优化范围

第三轮以完整第二轮实现为基线，评价 cisTarget 集合批处理、CellOracle 跨目标批次共享以及 scTenifoldNet 稀疏先验（表 6）。

Using the complete second-round implementation as the baseline, the third round evaluates cisTarget set batching, CellOracle cross-target batch sharing and the scTenifoldNet sparse prior (Table 6).

**表 6. 第三轮相对完整第二轮 Fast 基线的结果。** 每侧三个新进程的中位数；箭头表示旧 → 新。

| 工作负载                                     | 时间（秒）             | 时间比  | RSS（MiB）        |
| ---------------------------------------- | ----------------- | ---- | --------------- |
| cisTarget，49 集合、24,453 motif             | 0.21386 → 0.12167 | 1.76 | 323.61 → 156.31 |
| CellOracle，274 目标×200 抽样，不保存完整系数         | 0.64910 → 0.61790 | 1.05 | 312.56 → 269.50 |
| CellOracle，相同输入，保存完整系数                   | 0.63152 → 0.53040 | 1.19 | 317.80 → 310.95 |
| scTenifoldNet，2,000 基因×800 细胞，完整单次 pcnet | 0.59536 → 0.59817 | 1.00 | 295.61 → 266.73 |
| scTenifoldNet，2,000 基因，三次各抽 400 细胞的网络重采样 | 0.78232 → 0.74978 | 1.04 | 321.50 → 286.27 |

**Table 6. Results of the third round relative to the complete second-round Fast baseline.** Medians over three fresh processes per side; arrows denote old → new.

| Workload                                                                 | Time (s)          | Ratio | RSS (MiB)       |
| ------------------------------------------------------------------------ | ----------------- | ----- | --------------- |
| cisTarget, 49 sets, 24,453 motifs                                        | 0.21386 → 0.12167 | 1.76  | 323.61 → 156.31 |
| CellOracle, 274 targets × 200 samplings, full coefficients not stored     | 0.64910 → 0.61790 | 1.05  | 312.56 → 269.50 |
| CellOracle, same input, full coefficients stored                          | 0.63152 → 0.53040 | 1.19  | 317.80 → 310.95 |
| scTenifoldNet, 2,000 genes × 800 cells, complete single pcnet             | 0.59536 → 0.59817 | 1.00  | 295.61 → 266.73 |
| scTenifoldNet, 2,000 genes, networks resampled three times over 400 cells each | 0.78232 → 0.74978 | 1.04  | 321.50 → 286.27 |

第三轮的时间比为 1.00–1.76，收益仍集中在可复用的准备上：cisTarget 对重叠集合的成员并集分块截断，实际参与截断的排名值由 44,088,759 降至 21,934,341，AUC 与 NES 的最大绝对差均为 0；CellOracle 跨目标批次继续共享相同设计矩阵，Cholesky 分解由 39,600 次降至 22,000 次；scTenifoldNet 把 460 条先验边保存为行、列与重复次数，单份先验数值数组由 32,000,000 字节降至 11,040 字节，输出逐元素相同。当被替换的量本身不大时收益会消失：完整单次 pcnet 的中位时间由 0.59536 秒到 0.59817 秒，比值记为 1.00，时间上没有缩短，下降的是峰值内存（295.61 → 266.73 MiB）。

The third round gives time ratios of 1.00–1.76, with the gains still concentrated on reusable preparation: cisTarget truncates the union of the members of overlapping sets in blocks, reducing the ranking values actually involved in truncation from 44,088,759 to 21,934,341 with maximum absolute differences of 0 for AUC and NES; CellOracle continues to share the same design matrix across target batches, reducing Cholesky factorisations from 39,600 to 22,000; and scTenifoldNet stores the 460 prior edges as rows, columns and repeat counts, reducing a single prior numerical array from 32,000,000 bytes to 11,040 bytes, with element-wise identical output. When the quantity being replaced is itself small, the gain disappears: the complete single pcnet moves from a median of 0.59536 s to 0.59817 s, recorded as a ratio of 1.00, so the time is not shorter and the decrease is in peak memory (295.61 → 266.73 MiB).

### 单包版本更新

各包 README 还记录了同一 GSE131907 切片上的版本更新（表 7）。该组对照每侧测一次，与三次单线程中位数分开列出。

The READMEs of the individual packages also record version updates on the same GSE131907 slice (Table 7). This group was measured once per side and is listed separately from the three-run single-threaded medians.

**表 7. GSE131907 单包版本更新的单次测量。** 均为 800 细胞，箭头表示旧 Fast → 新 Fast；内存沿用源表十进制 GB。

| 计算步骤与版本                              | 基因/目标数    | 核时间（秒）              | 进程峰值 RSS（GB）    |
| ------------------------------------ | --------- | ------------------- | --------------- |
| CellChat 0.3.1 → 0.3.2，100 次置换       | 2,000 基因  | 2.756 → 0.191       | 0.955 → 0.080   |
| CellChat 0.3.1 → 0.3.2，100 次置换       | 10,000 基因 | 136.872 → 0.314     | 1.223 → 0.337   |
| WGCNA 0.2.1 → 0.2.2，unsigned/min TOM | 10,000 基因 | 18.73273 → 18.51287 | 2.3949 → 2.1649 |
| Arboreto 单层树桩 0.2.1 → 0.2.2          | 10,000 目标 | 1.05377 → 0.46674   | 0.3054 → 0.2576 |

**Table 7. Single measurements of version updates within individual packages on GSE131907.** All are 800 cells and arrows denote earlier Fast → new Fast; memory follows the decimal GB of the source tables.

| Computational step and version                          | Genes/targets | Kernel time (s)     | Process peak RSS (GB) |
| ------------------------------------------------------- | ------------- | ------------------- | --------------------- |
| CellChat 0.3.1 → 0.3.2, 100 permutations                | 2,000 genes   | 2.756 → 0.191       | 0.955 → 0.080         |
| CellChat 0.3.1 → 0.3.2, 100 permutations                | 10,000 genes  | 136.872 → 0.314     | 1.223 → 0.337         |
| WGCNA 0.2.1 → 0.2.2, unsigned/min TOM                   | 10,000 genes  | 18.73273 → 18.51287 | 2.3949 → 2.1649       |
| Arboreto single-layer stumps 0.2.1 → 0.2.2              | 10,000 targets | 1.05377 → 0.46674   | 0.3054 → 0.2576       |

四组中三组有明显收益，一组几乎没有：CellChat 只汇总实际需要的 35/364 个基因而保留全部配体–受体对，两档相对旧 Fast 的时间比分别为 14.44 与 435.71；单层树桩的核时间由 1.05377 秒降至 0.46674 秒；WGCNA 的时间几乎不变，收益只体现在峰值内存（2.3949 降至 2.1649 GB）。三组的输出与旧版相同或在一阶容差内一致。

Three of the four groups show clear gains and one shows almost none: CellChat aggregates only the 35/364 genes actually needed while retaining all ligand–receptor pairs, giving time ratios of 14.44 and 435.71 against the earlier Fast version; the single-layer stumps fall from 1.05377 s to 0.46674 s; and WGCNA's time is almost unchanged, with the gain visible only in peak memory (2.3949 to 2.1649 GB). All three agree with the earlier version exactly or within first-order tolerance.

### 真实数据误差分析

图 6A 为逐元素比较的最大绝对误差，空心圆表示误差为 0。误差分为两档：一批任务逐位相同（全部 singscore、两条 AUCell 与 CSOmap 八个规模上的亲和力均为 0），其余多数落在 $10^{-15}$ 至 $10^{-14}$ 量级（GSVA 各路径、AddModuleScore 与默认 VIPER），最大的两项是 VAM 的 $10^{-13}$ 量级。AddModuleScore 使用 Seurat 抽出的同一组对照基因 [7]，`viper()` 的参数与 DoRothEA 筛选见材料与方法 [13,38]。

Figure 6A shows the maximum absolute error of the element-wise comparisons, with open circles denoting an error of 0. The errors fall into two bands: a set of tasks is bit-identical (all singscore values, both AUCell values and the CSOmap affinities at eight scales are 0), and most of the rest lie between $10^{-15}$ and $10^{-14}$ (the GSVA paths, AddModuleScore and default VIPER), with the two largest at the $10^{-13}$ level for VAM. AddModuleScore uses the same control genes drawn by Seurat [7], and the `viper()` parameters and DoRothEA filtering are given in the Methods [13,38].

同一量级的还有 NicheNet `single=TRUE` 的四项评分指标 [35]、Brunet 在共用种子下 2,000 步后的重构矩阵 [18] 与 NNDSVD 一次分解对三次分解 [29]。唯一的例外是 PAGODA2 的 Gram 主特征值，相对官方 `irlba` 落在 $10^{-9}$ 至 $10^{-8}$ 量级 [25]——这是不同特征值估计量之间的差异，而不是同一求值内部的舍入误差。图 3 中的 Brunet 时间比对应完整调用，图 6 中的误差对应共享初值下的更新公式。

At the same level are NicheNet `single=TRUE`'s four scoring metrics [35], the reconstructed Brunet matrix after 2,000 steps under a shared seed [18] and the NNDSVD single-versus-triple factorisation [29]. The one exception is the PAGODA2 Gram leading eigenvalue, which lies at the $10^{-9}$ to $10^{-8}$ level relative to the official `irlba` [25] — a difference between two eigenvalue estimators rather than rounding inside one evaluation. The Brunet time ratio in Figure 3 corresponds to the full call, whereas the error in Figure 6 corresponds to the update formula under a shared initial value.

CellOracle 的系数均值为 $2.38\times10^{-7}$，3,392 个共享统计量的最大绝对误差为 $9.94\times10^{-5}$，低于该包的测试容差 $2\times10^{-4}$ [17]；图中菱形为系数均值，圆点为全部统计量。

The mean CellOracle coefficient is $2.38\times10^{-7}$, and the maximum absolute error over 3,392 shared statistics is $9.94\times10^{-5}$, below the package's test tolerance of $2\times10^{-4}$ [17]; in the figure, diamonds are coefficient means and circles are all statistics.

图 6B 为随机数不同时的排序相关：GENIE3 为 0.985（按靶基因平均 0.974），NicheNet 多配体森林为 0.646（前 20 个配体有 16 个重叠）[35]，GRNBoost2 为 0.618。这些数值需要与官方实现自身的跨种子波动比较才有意义。

Figure 6B shows the ranking correlations when the random numbers differ: 0.985 for GENIE3 (0.974 averaged per target gene), 0.646 for the NicheNet multi-ligand forest (16 of the top 20 ligands overlap) [35] and 0.618 for GRNBoost2. These values need to be read against the official implementation's own cross-seed variability.

为给出判读基准，我们用官方实现各跑 5 个种子（21–25）并两两比较（10 对，表 8）。GENIE3 与 NicheNet 的改写相关落在官方跨种子区间内或紧邻其下沿，同一种子重复运行的相关均为 1.0000，说明官方实现本身确定，差异来自种子而非运行噪声，因而这两条可由随机种子的固有波动解释。GRNBoost2 的相关虽也落在官方区间内，却因两侧早停评价量不同而不能视为同一估计量的更快求值。

To provide that reference we ran each official method with five seeds (21–25) and compared all pairs (10 pairs, Table 8). The rewrite correlations for GENIE3 and NicheNet fall inside the official cross-seed range or just below its lower bound, and repeating the same seed gives a correlation of 1.0000 in every case, showing that the official implementations are themselves deterministic and that the differences come from the seed rather than from run-to-run noise; both can therefore be explained by the intrinsic variability of the random seed. GRNBoost2's correlation also falls inside the official range, but because the two sides differ in their early-stopping criterion it still cannot be regarded as a faster evaluation of the same estimator.

**表 8. 官方实现的跨种子相关与改写相关性。** 每方法用 5 个种子（21–25）两两比较（10 对）；“同种子重复”为同一随机种子运行两次的相关；“官方 vs 改写”为图 6B 的数值。


| 方法 | 官方跨种子 Spearman（最小/中位/最大） | 同种子重复 | 官方 vs 改写 | 判读 |
| --- | --- | --- | --- | --- |
| GENIE3 | 0.9848 / 0.9856 / 0.9872 | 1.0000 | 0.9847 | 位于官方区间下沿 |
| NicheNet 多配体森林 | 0.6593 / 0.6761 / 0.6884 | 1.0000 | 0.6464 | 略低于官方下沿；top-20 重叠 16/20 落在官方 13–17 内 |
| GRNBoost2 | 0.5559 / 0.5924 / 0.6316 | 1.0000 | 0.6182 | 落在官方区间内，但仍属早停评价量不同的反例 |


**Table 8. Official cross-seed correlation and the rewrite correlation.** Each method was run with five seeds (21–25) and compared pairwise (10 pairs); "same-seed repeat" is the correlation between two runs at the same random seed, and "official vs rewrite" is the value in Figure 6B.

| Method | Official cross-seed Spearman (min/median/max) | Same-seed repeat | Official vs rewrite | Reading |
| --- | --- | --- | --- | --- |
| GENIE3 | 0.9848 / 0.9856 / 0.9872 | 1.0000 | 0.9847 | at the lower edge of the official range |
| NicheNet multi-ligand forest | 0.6593 / 0.6761 / 0.6884 | 1.0000 | 0.6464 | slightly below the official lower bound; top-20 overlap 16/20 lies inside the official 13–17 |
| GRNBoost2 | 0.5559 / 0.5924 / 0.6316 | 1.0000 | 0.6182 | inside the official range, but still a counterexample because the early-stopping criterion differs |


数值容差是否改变下游判断，另用已保存的官方与 Fast 输出直接检验：CellOracle 的 157 个目标上，按目标聚合的调控子排序 Spearman 与 top-50、top-100 集合的 Jaccard 指数均为 1.000000，按该包默认阈值判定的显著边为 474 对 474，无任何目标出现显著性翻转（0/157）；GSVA z-score 与 AUCell 的逐细胞相关分别为 1.000000 与 1.0，Leiden 聚类标签的调整兰德指数为 1.0。$2\times10^{-4}$ 的容差与实测的 $10^{-5}$ 量级误差都没有改变上述任务的下游结果。

Whether the numerical tolerances change downstream decisions was tested directly on the stored official and Fast outputs: on the 157 CellOracle targets, the per-target Spearman correlation of the aggregated regulator ranking and the Jaccard index of the top-50 and top-100 sets are all 1.000000, the number of significant edges at the package's default threshold is 474 versus 474, and no target shows a significance flip (0/157); the per-cell correlations for GSVA z-score and AUCell are 1.000000 and 1.0, and the adjusted Rand index of the Leiden labels is 1.0. The $2\times10^{-4}$ tolerance and the observed $10^{-5}$-level errors therefore changed none of the downstream results examined here.

其余为短基准或小例，两侧差异都在 $10^{-13}$ 量级或为 0：scTenifoldNet 在 40 个基因上取下限后的 Z 分数 [29]、scTenifoldKnk 只返回分数时的调控分数 [30]、cisTarget 在五个 motif 测试库上的恢复曲线 AUC [14]，以及 GSE131907 固定图上与原版 C++ 的排名加 Geary 计算（最大差 $6.33\times10^{-15}$）[15]。

The remaining comparisons are short benchmarks or small examples, all with differences at the $10^{-13}$ level or 0: scTenifoldNet's floored Z-scores on 40 genes [29], scTenifoldKnk's regulatory scores when only scores are returned [30], cisTarget's recovery-curve AUC on a five-motif test library [14], and ranking plus Geary computation against the original C++ on the fixed GSE131907 graph (maximum difference $6.33\times10^{-15}$) [15].

![图 6 / Figure 6. 已测输入上的输出差 / Output differences on the measured inputs](figures/fig6_error.png)

### 规模扩展测试

图 7 画出线程上限为 1 时核时间随细胞数或基因数上升的阶梯（横轴名称标在各面板下方，纵轴为核时间的对数，蓝圆点为改写实现、橙方点为官方版本）。两侧均随规模增长。多数阶梯上改写侧增长更慢，NicheNet `single=TRUE` 不是这样：跨机型中位由小到大为 141.7、82.7 与 48.8，表 9 的最大共同完成档为 31.2，比值随规模下降。取每条阶梯两侧都完成的最大一档，22 条中有 16 条改写实现更快，比值跨 1.03 至 156 两个数量级：高端是集合评分与 scTenifold 家族（AUCell 156，scTenifoldNet 71.6 倍，scTenifoldKnk 59.9 倍），低端是两侧求值几乎相同的任务（Brunet 1.03、WGCNA 1.08）。

Figure 7 plots the ladders of kernel time against the number of cells or genes at a thread limit of 1 (axis names below each panel, vertical axis the logarithm of kernel time, blue circles the rewrite and orange squares the official version). Both sides grow with scale. On most ladders the rewritten side grows more slowly; NicheNet with `single=TRUE` does not: its cross-machine medians are 141.7, 82.7 and 48.8 from small to large, and its largest paired rung in Table 9 is 31.2, so the ratio falls as the scale grows. Taking the largest rung completed on both sides of each ladder, the rewrite is faster on 16 of the 22 ladders, with ratios spanning two orders of magnitude from 1.03 to 156: the high end is set scoring and the scTenifold family (AUCell 156, scTenifoldNet 71.6-fold, scTenifoldKnk 59.9-fold) and the low end is tasks whose two sides evaluate almost the same thing (Brunet 1.03, WGCNA 1.08).

这 22 条的方向汇总为改写更快 16 条、官方更快 6 条，双侧二项检验给出 $p=0.0525$；剔除两条近似平手（WGCNA 1.08、Brunet 1.03）后余下 20 条中 14 条改写更快，$p=0.1153$。这些阶梯共用同一硬件与计时协议，彼此并不独立。官方更快的 6 条不能用一条统一规律概括：其中 1 条属于估计量改变，单独看待；其余 5 条按“是否从大于 1 穿过到小于 1”分成两类，PAGODA2 的 `irlba` 路径与 NicheNet `single=FALSE` 在全部完成档上都是作者更快，GENIE3、CellChat 与 CellOracle 则从大于 1 穿过到小于 1。

- **估计量改变（1 条）：GRNBoost2。** 两侧并非同一个估计量（成因见误差分析）。其时间比不能写成树数比：在 PBMC 80×40 上树数比是 0.14，而同一子集的时间比是 1.83（改写仍更快）。1.83 只属于这个 80×40 子集；表 9 在 5,000 细胞上为 0.0090（作者 3.8868 秒，改写 432.245 秒）。
- **全程作者更快（2 条）。** PAGODA2 的 `irlba` 路径七档均小于 1：两侧用的是同一个 `irlba`，改写侧的临时文件、R 子进程与读回构成固定开销，差距虽随细胞数增长但慢于作者时间，比值从下方趋近 1。NicheNet `single=FALSE` 是多配体森林而非单配体评分，五档均小于 1，末两档停在约 2.1 倍。
- **穿过 1（3 条）。** GENIE3 的树数固定为 1,000，作者/改写比在 700 细胞为 1.037、2,000 细胞为 0.755，穿过之后两侧按相近倍数增长，改写仅比作者慢约 1.33–1.38 倍——六条中唯一倍数停住的一条。CellChat 与 CellOracle 穿过之后继续变宽：前者在 3 万细胞为 3.30，后者在 1 万细胞为 1.97（改写侧末步增长约为作者的两倍），到 10^6 改写分别比作者慢 1.72 与 3.46 倍。

因此能留下的较窄说法只覆盖 GENIE3、CellChat 与 CellOracle 这 3 条：它们在小档大于 1，到最大共同完成档小于 1。表 9 中改写更快的 16 条在该档全部仍大于 1，不能由这 3 条推出。这 3 条里，CellOracle 的穿过 1 是单机、线程上限 1 下的观察，跨机型会翻向。穿过之后，只有两侧按相近倍数增长时倍数才会停住；3 条中只有 GENIE3 满足这一点，CellChat 与 CellOracle 穿过之后改写仍比作者涨得快。GRNBoost2 因估计量改变而不适用。剖面不解释 AUCell 的 226 与 168，也不解释这里的 CellOracle 与 CellChat。

Across the 22 ladders the direction is 16 rewritten-faster and 6 official-faster, and the two-sided binomial test gives $p=0.0525$; after removing the two near-ties (WGCNA 1.08, Brunet 1.03), 14 of the remaining 20 are rewritten-faster, with $p=0.1153$. These ladders share one machine and one timing protocol and are not independent. The six official-faster ladders cannot be covered by a single rule: one involves a changed estimator and is treated separately, and the other five split by whether the ratio crosses from above 1 to below 1 — the PAGODA2 `irlba` path and NicheNet with `single=FALSE` are official-faster at every completed rung, whereas GENIE3, CellChat and CellOracle cross from above 1 to below 1.

- **Changed estimator (1): GRNBoost2.** The two sides are not the same estimator (see the error analysis). Its time ratio must not be written as a tree-count ratio: on PBMC 80×40 the tree ratio is 0.14, yet the time ratio on the same subset is 1.83, with the rewrite still faster. The 1.83 belongs only to that 80×40 subset; Table 9 gives 0.0090 at 5,000 cells (official 3.8868 s, rewrite 432.245 s).
- **Official-faster throughout (2).** The PAGODA2 `irlba` path is below 1 at all seven rungs: both sides call the same `irlba`, and the rewrite's temporary file, R subprocess and read-back form a fixed overhead; the gap grows with the cell count but more slowly than the official time, so the ratio approaches 1 from below. NicheNet with `single=FALSE` is a multi-ligand forest rather than single-ligand scoring; all five rungs are below 1, and the last two stall at about 2.1×.
- **Crossing 1 (3).** GENIE3 has a fixed tree count of 1,000; its official-to-rewritten ratio is 1.037 at 700 cells and 0.755 at 2,000 cells, and after crossing, both sides grow at similar rates so the rewrite is only about 1.33–1.38 times slower — the only one of the six that stabilises. CellChat and CellOracle keep widening after crossing: CellChat is 3.30 at 30,000 cells and CellOracle 1.97 at 10,000 cells (its rewrite grows about twice as fast as the official side at the last step), reaching 1.72 and 3.46 times slower respectively at 10^6 cells.

The narrower statement that survives therefore covers only GENIE3, CellChat and CellOracle: they are above 1 at small rungs and below 1 at the largest paired rung. All 16 rewritten-faster ladders in Table 9 are still above 1 at that rung, so the statement does not follow for them. Of the three, CellOracle's crossing of 1 is an observation on one machine at a thread limit of 1, and the direction flips across machines. After crossing, the ratio stabilises only if both sides grow at similar rates; only GENIE3 among the three satisfies that, while CellChat and CellOracle still grow faster on the rewritten side after crossing. GRNBoost2 is not covered because its estimator changed. The profile explains neither AUCell's 226 and 168 nor the CellOracle and CellChat reversals here.

**表 9. 各优化算法规模阶梯的最大共同完成档。** 取每条阶梯两侧都完成的最大一档；核时间为该档各侧的中位数，线程上限 1；比值 = 作者核时间 / 改写核时间，大于 1 表示改写更快。


| 阶梯名 | 横轴与基因数 | 最大共同完成档 | 作者核时间（秒） | 改写核时间（秒） | 比值 | 方向 |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| AUCell | 细胞（250 基因） | 300000 | 126.099 | 0.808367 | 156 | 改写更快 |
| GSVA ssGSEA | 细胞（250 基因） | 30000 | 53.3410 | 0.713888 | 74.72 | 改写更快 |
| scTenifoldNet | 基因 | 320 | 150.353 | 2.0997 | 71.61 | 改写更快 |
| VAM | 细胞（250 基因） | 300000 | 57.8900 | 0.844528 | 68.55 | 改写更快 |
| scTenifoldKnk | 基因 | 320 | 75.4620 | 1.2591 | 59.93 | 改写更快 |
| NicheNet single=TRUE | 基因 | 1000000 | 174.213 | 5.5830 | 31.2 | 改写更快 |
| GSVA z-score | 细胞（250 基因） | 3000000 | 109.943 | 4.7581 | 23.11 | 改写更快 |
| GSVA PLAGE | 细胞（250 基因） | 3000000 | 172.141 | 8.2853 | 20.78 | 改写更快 |
| AddModuleScore | 细胞（2000 基因） | 300000 | 142.921 | 7.1118 | 20.1 | 改写更快 |
| singscore | 细胞（250 基因） | 300000 | 116.969 | 6.6276 | 17.65 | 改写更快 |
| NNDSVD | 细胞（2000 基因） | 100000 | 96.3290 | 8.9432 | 10.77 | 改写更快 |
| CSOmap | 细胞 | 7500 | 114.029 | 23.5410 | 4.8438 | 改写更快 |
| VIPER | 细胞（250 基因） | 1000000 | 72.8050 | 18.6297 | 3.9080 | 改写更快 |
| PAGODA2 Gram | 细胞（400 基因） | 3000000 | 111.917 | 60.4998 | 1.8499 | 改写更快 |
| WGCNA | 基因 | 16000 | 85.0460 | 78.4627 | 1.0839 | 改写更快 |
| Brunet | 细胞（2000 基因） | 2000 | 58.9940 | 57.2034 | 1.0313 | 改写更快 |
| PAGODA2 irlba | 细胞（400 基因） | 1000000 | 49.4360 | 57.7234 | 0.8564 | 作者更快 |
| GENIE3 | 细胞（12 基因） | 2000 | 67.1415 | 88.9401 | 0.7549 | 作者更快 |
| CellChat | 细胞（80 基因） | 1000000 | 177.182 | 305.282 | 0.5804 | 作者更快 |
| NicheNet single=FALSE | 基因 | 20000 | 169.458 | 370.707 | 0.4571 | 作者更快 |
| CellOracle | 细胞（40 基因） | 1000000 | 50.4025 | 174.181 | 0.2894 | 作者更快 |
| GRNBoost2 | 细胞（12 基因） | 5000 | 3.8868 | 432.245 | 0.0090 | 作者更快 |


**Table 9. Largest commonly completed rung of each scaling ladder.** The largest rung completed on both sides is taken; kernel times are the medians of that rung per side at a thread limit of 1, and the ratio is official kernel time / rewritten kernel time, with values above 1 indicating that the rewritten implementation is faster.

| Ladder | Axis and genes | Largest common rung | Official kernel time (s) | Rewritten kernel time (s) | Ratio | Direction |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| AUCell | cells (250 genes) | 300000 | 126.099 | 0.808367 | 156 | rewritten faster |
| GSVA ssGSEA | cells (250 genes) | 30000 | 53.3410 | 0.713888 | 74.72 | rewritten faster |
| scTenifoldNet | genes | 320 | 150.353 | 2.0997 | 71.61 | rewritten faster |
| VAM | cells (250 genes) | 300000 | 57.8900 | 0.844528 | 68.55 | rewritten faster |
| scTenifoldKnk | genes | 320 | 75.4620 | 1.2591 | 59.93 | rewritten faster |
| NicheNet single=TRUE | genes | 1000000 | 174.213 | 5.5830 | 31.2 | rewritten faster |
| GSVA z-score | cells (250 genes) | 3000000 | 109.943 | 4.7581 | 23.11 | rewritten faster |
| GSVA PLAGE | cells (250 genes) | 3000000 | 172.141 | 8.2853 | 20.78 | rewritten faster |
| AddModuleScore | cells (2000 genes) | 300000 | 142.921 | 7.1118 | 20.1 | rewritten faster |
| singscore | cells (250 genes) | 300000 | 116.969 | 6.6276 | 17.65 | rewritten faster |
| NNDSVD | cells (2000 genes) | 100000 | 96.3290 | 8.9432 | 10.77 | rewritten faster |
| CSOmap | cells | 7500 | 114.029 | 23.5410 | 4.8438 | rewritten faster |
| VIPER | cells (250 genes) | 1000000 | 72.8050 | 18.6297 | 3.9080 | rewritten faster |
| PAGODA2 Gram | cells (400 genes) | 3000000 | 111.917 | 60.4998 | 1.8499 | rewritten faster |
| WGCNA | genes | 16000 | 85.0460 | 78.4627 | 1.0839 | rewritten faster |
| Brunet | cells (2000 genes) | 2000 | 58.9940 | 57.2034 | 1.0313 | rewritten faster |
| PAGODA2 irlba | cells (400 genes) | 1000000 | 49.4360 | 57.7234 | 0.8564 | official faster |
| GENIE3 | cells (12 genes) | 2000 | 67.1415 | 88.9401 | 0.7549 | official faster |
| CellChat | cells (80 genes) | 1000000 | 177.182 | 305.282 | 0.5804 | official faster |
| NicheNet single=FALSE | genes | 20000 | 169.458 | 370.707 | 0.4571 | official faster |
| CellOracle | cells (40 genes) | 1000000 | 50.4025 | 174.181 | 0.2894 | official faster |
| GRNBoost2 | cells (12 genes) | 5000 | 3.8868 | 432.245 | 0.0090 | official faster |


官方版本停止之后，18 条阶梯的改写实现继续完成了更大的一档，其规模达到官方最后完成档的 2 至 333 倍；scTenifoldNet 与 scTenifoldKnk 的官方侧自 640 个基因起删失后，改写侧均完成到 5,120 个基因。这些更高档是在官方侧已经碰到 180 秒上限、Fast 仍可使用 900 秒上限时测得的。相同时间预算下的规模优势没有在这里测到。速度比较用两侧都完成的同一档上的时间比。大部分改写在同等规模上更短。上面六条在该档以官方更快。逐档核时间见 `data/fig7_scale.xlsx`。

After the official implementations stop, the rewrites of 18 ladders complete one further, larger rung, reaching 2 to 333 times the last scale the official side completed; after the official side of scTenifoldNet and scTenifoldKnk was censored from 640 genes onwards, the rewritten side completed up to 5,120 genes in both cases. Those higher rungs were measured after the official side had already hit its 180 s limit, while Fast could still use a 900 s limit. A scale advantage under the same time budget was not measured. The speed comparison is the time ratio on a rung that both sides completed. Most rewrites are shorter at the same scale. The six ladders above are faster on the official side at that rung. The per-rung kernel times are given in `data/fig7_scale.xlsx`.

![图 7 / Figure 7. 各优化算法的规模阶梯 / Scaling ladders of the optimized algorithms](figures/fig7_scale.png)

图 8 按档给出 scTenifoldNet 与 scTenifoldKnk 各自 README 中的细胞×基因阶梯：（A）Net 时间，（B）Knk 时间，（C）Net 内存。橙色方点为官方版本，蓝色圆点为本地 Fast 实现，八档均有两侧数值；在 7500×5000 一档，Net 由 36,960 秒降至 122.1 秒，Knk 由 36,927 秒降至 18.65 秒。

Figure 8 gives the cell × gene ladders from the READMEs of scTenifoldNet and scTenifoldKnk rung by rung: (A) Net time, (B) Knk time, (C) Net memory. Orange squares denote the official version and blue circles the local Fast implementation, and all eight rungs have values on both sides; at 7500×5000, Net falls from 36,960 s to 122.1 s and Knk from 36,927 s to 18.65 s.

![图 8 / Figure 8. scTenifold README 历史阶梯 / Historical ladders from the scTenifold READMEs](figures/fig8_tenifold_readme.png)

### 智能体规划下的评分核时间

为检验“共享可前移到分析计划阶段”这一设想，我们设计了一组案例（表 10、图 9）。输入沿用前述自测肺腺癌切片（800 细胞 × 2,000 基因，种子 21），线程上限为 1，每格为 3 个新进程的中位数并给出 IQR。所报时间是评分调用的核时间，不含模型推理、工具调度和数据准备。三个条件为：（A）只提供逐方法的 Fast 接口，计划不使用跨方法共享；（B）在同样接口之外提供共享感知的技能，计划可直接调用 CellWorkflow 的共享入口；（C）按智能体调用官方包的方式顺序执行作者的 R 实现。驱动脚本未随仓库提供。

To test the idea that sharing can be moved forward to the planning stage, we designed a set of cases (Table 10, Figure 9). The input is the self-measured LUAD slice described above (800 cells × 2,000 genes, seed 21), with a thread limit of 1 and the median of three fresh processes per cell together with the IQR. The reported times are kernel times of the scoring calls and do not include model inference, tool dispatch or data preparation. The three conditions are: (A) only per-method Fast interfaces, with cross-method sharing disallowed in the plan; (B) the same interfaces plus a shared-aware skill, so the plan can call the shared CellWorkflow entry points directly; and (C) the authors' R implementations executed sequentially in the way an agent would call the official packages. The driver script is not included in the repository.

**表 10. 自测肺腺癌 800×2,000 切片上的评分核时间。** 核时间为 3 个新进程的中位数（秒），不含模型推理与工具调度；RSS 为进程峰值，含解释器；A 为逐方法独立调用，B 为共享感知计划，C 为官方 R 包顺序调用；A/B 为核时间比。


| 请求 | 内容 | A | B | A/B | A RSS | B RSS | C | C RSS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| R1 | 矩类评分：AMS、z-score、PLAGE、VAM | 0.1121 | 0.0963 | 1.16 | 95.80 | 91.53 | 2.483 | 1275.18 |
| R2 | 排名类评分：AUCell、ssGSEA、aREA | 0.4717 | 0.3070 | 1.54 | 241.32 | 229.80 | 7.966 | 1346.68 |
| R3 | 程序评分与 VISION 一致性 | 0.6285 | 0.3847 | 1.63 | 356.35 | 332.81 | 12.614 | 1727.98 |
| R4 | singscore、z-score、AUCell | 3.1694 | 0.3387 | 9.36 | 262.96 | 258.44 | 7.170 | 1246.35 |
| R5 | 轻量矩子集：z-score、PLAGE、AMS | 0.0956 | 0.1082 | 0.88 | 96.27 | 91.75 | 3.026 | 1294.08 |

**Table 10. Scoring kernel times on the self-measured LUAD 800×2,000 slice.** Kernel times are medians over three fresh processes (s) and exclude model inference and tool dispatch; RSS is the process peak including the interpreter; A denotes independent per-method calls, B the shared-aware plan and C sequential calls of the official R packages; A/B is the kernel-time ratio.

| Request | Content | A | B | A/B | A RSS | B RSS | C | C RSS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| R1 | Moment-family scores: AMS, z-score, PLAGE, VAM | 0.1121 | 0.0963 | 1.16 | 95.80 | 91.53 | 2.483 | 1275.18 |
| R2 | Rank-family scores: AUCell, ssGSEA, aREA | 0.4717 | 0.3070 | 1.54 | 241.32 | 229.80 | 7.966 | 1346.68 |
| R3 | Program scores and VISION consistency | 0.6285 | 0.3847 | 1.63 | 356.35 | 332.81 | 12.614 | 1727.98 |
| R4 | singscore, z-score, AUCell | 3.1694 | 0.3387 | 9.36 | 262.96 | 258.44 | 7.170 | 1246.35 |
| R5 | Light moment subset: z-score, PLAGE, AMS | 0.0956 | 0.1082 | 0.88 | 96.27 | 91.75 | 3.026 | 1294.08 |

插桩计数确认 B 组的共享确实发生（各请求中重复的均值、方差、标准化与排序调用均被合并），A 与 B 的得分输出逐元素相同（除 VAM 为 $1.14\times10^{-13}$ 外，最大绝对差均为 0）。收益并不一致：涉及共享排名的三个请求明显更短（1.54、1.63 与 9.36 倍），只涉及共同矩子集的 R1 略短（1.16 倍），而 R5 没有收益（0.88 倍）——R5 的共享同样经插桩确认，说明共享本身并不保证在该规模下缩短时间。

Instrumented counts confirm that sharing did occur in condition B (the repeated mean, variance, standardisation and sort calls are merged in every request), and the score outputs of A and B are element-wise identical (apart from VAM at $1.14\times10^{-13}$, the maximum absolute difference is 0). The gains are uneven: the three requests that share a ranking are markedly shorter (1.54, 1.63 and 9.36 times), R1, which shares only a moment subset, is slightly shorter (1.16 times), and R5 shows no gain (0.88 times) — sharing in R5 is likewise confirmed by instrumentation, showing that sharing alone does not guarantee a shorter time at this scale.

需要区分两类比较。A 与 B 使用同一智能体、同一语言与同一组底层接口，差别仅在于计划是否可获得共享入口（A 被明确禁止调用 CellWorkflow），因此 A/B 反映的是计划采用共享之后的效果，而不是智能体能否自主发现共享；B 组计划确实选择了共享入口，这一点由插桩计数而非计划自述确认。C 组为 R 实现，其数值（A/C 为 0.032–0.442）与主对照一样混杂了语言开销，故只作为同批请求的官方基线描述。R4 只在 singscore 家族内共享，R3 的 VISION 一致性未能与 C 组逐元素比较。

Two kinds of comparison must be distinguished. Conditions A and B use the same agent, the same language and the same underlying interfaces, and differ only in whether the plan is given a sharing entry point (A is explicitly forbidden to call CellWorkflow); A/B therefore reflects the effect of the plan adopting sharing, not whether the agent can discover sharing on its own. That the condition B plan did choose the shared entry points is confirmed by instrumented counts rather than by the plan's own account. Condition C is an R implementation, and its values (A/C of 0.032–0.442) conflate language overhead exactly as the main comparison does, so it serves only as an official baseline for the same requests. R4 shares only within the singscore family, and the VISION consistency in R3 could not be compared element-wise with condition C.

![图 9 / Figure 9. 智能体规划下的核时间与峰值内存 / Kernel time and peak memory under agent planning](figures/fig9_agent_e2e.png)

### 跨机型复现

为检验方向是否只在测量机上成立，本文把测试包分发到 13 种机型配置（Intel 11 至 14 代、AMD Ryzen 7 7800X3D、Core Ultra 5 与 7、x86_64 mac；内存 8–32 GB；物理核 4–16），按小、中、大三档各测一次并回收原始秒数。回收到的记录是 300 条，其中 273 条可用。13×10×3 的满格没有收齐（补充表 S4）。Fast 使用该机全部逻辑核。除 scTenifoldNet 与 scTenifoldKnk 外，官方臂的 `nCores` 为 1。这两条的两侧线程上限都等于该机逻辑核数。本节报告的是这一配置下的方向。图 3 的线程上限是 1，两节的秒数不能并列比较。

三档的规模由测试包的 `sizes.json` 逐算法给定，不是一套跨算法通用的档位：AUCell 为 100×200、800×1,000 与 2,000×2,000（细胞×基因），GSVA 为 20×100、200×800 与 400×1,500，scTenifoldKnk 为 100×40、200×200 与 400×400，其余算法各有其档（完整清单见补充表 S4）。因此本节只在同一算法同一格内比较各机型的方向，不跨算法比较倍数。

方向表有 10 个算法。scTenifoldNet 的中档与大档在全部机型上不可用，所以是 28 个（算法，档）格，而不是 10×3 = 30。其中 22 格在所有机型上方向一致。中档与大档的 10 个算法里，除 CellOracle 外全部一致：NicheNet 在 9 台机上为 141.7、82.7 与 48.8 倍（小、中、大），AUCell、Arboreto、GSVA、WGCNA 与 CellChat 在两档上均同向。scTenifoldKnk 的中档与大档两侧线程上限相同，11 与 10 台机全部一致，中位分别为 162.2 与 682.0 倍、最高 1180 倍，是全表最稳的一组。

CellOracle 是唯一在中档与大档跨机型翻向的算法：9 台有数据的机器中 6 台三档都是作者更快（比值中位 0.60–0.83），3 台翻向，而翻向处的官方秒本身异常——i5-10300H 的中档官方为 1050.8 秒，是同档其他机器的 6–19 倍。最直接的一例是同一颗 Core Ultra 7 155H、同为 16 物理核的两台机器：Windows 10 给出 1.66 与 1.81（改写更快），Windows 11 给出 0.44 与 0.42（作者更快），差别全部来自官方侧（185.9 秒对 73.1 秒），Fast 侧几乎相同。因此“规模扩展测试”一节的穿过 1 是单机、线程上限 1 口径下的观察，跨机型下 CellOracle 的方向随计算环境改变。

小档另有三处方向不稳，共同点是绝对时间与官方同量级：AUCell（10 台机中 8 台改写更快、2 台作者更快）、NMF（8 台比值可计，5 比 2，另 1 台恰为 1.00）与 scTenifoldKnk（11 台机中 8 比 3）。其中 AUCell 的两条反向是首次运行的常数开销：这两台机的 Fast 侧小档为 2.0384 与 1.7564 秒，而同格其他机器为 0.0014–0.0037 秒，相差约三个数量级，同一台机的中档与大档则仍大于 1。AUCell 共有 30 个可计比值的格子，其余 28 个均不小于 1；这两条暂予保留。

共 27 条记录未纳入：超时 10、数值未过 11、进程崩溃 3、无官方臂 1，以及官方秒为 0 而无法定义比值的 2。此外 30 条记录的实际档低于请求档，触发规则是 1800 秒的时间预算而非内存上限（补充表 S4）。

To test whether the direction holds only on the measurement machine, the test package was distributed to 13 machine configurations (Intel 11th to 14th generation, AMD Ryzen 7 7800X3D, Core Ultra 5 and 7, x86_64 mac; 8–32 GB of memory; 4–16 physical cores) and measured once per small, medium and large tier, with the raw seconds returned. The returned set is 300 records, of which 273 are usable; it is not a complete 13×10×3 grid (Table S4). Fast uses every logical core of the machine; except for scTenifoldNet and scTenifoldKnk, the official arm has `nCores` of 1. Those two set the thread cap on both sides to the machine's logical-core count. This section is therefore the direction under that asymmetric configuration, not a same-resource check of the thread-limit-1 ratios in Figure 3.

The scale of each tier is set per algorithm by the test package's `sizes.json` and is not one scale shared across algorithms: AUCell uses 100×200, 800×1,000 and 2,000×2,000 (cells × genes), GSVA uses 20×100, 200×800 and 400×1,500, and scTenifoldKnk uses 100×40, 200×200 and 400×400, with each other algorithm having its own tiers (full list in Table S4). This section therefore compares direction across machines only within one algorithm and one cell, and does not compare ratios across algorithms.

The direction table has 10 algorithms. scTenifoldNet has no usable medium or large tier on any machine, so there are 28 (algorithm, tier) cells rather than 10×3 = 30. Of these, 22 have the same direction on every machine. Among the ten algorithms at the medium and large tiers, all agree except CellOracle: NicheNet gives 141.7, 82.7 and 48.8 times on 9 machines (small, medium, large), and AUCell, Arboreto, GSVA, WGCNA and CellChat are one-directional at both tiers. For scTenifoldKnk the medium and large tiers have the same thread cap on both sides, and all 11 and 10 machines agree, with medians of 162.2 and 682.0 times and a maximum of 1180 times, the most stable group in the table.

CellOracle is the only algorithm whose direction flips across machines at the medium and large tiers: of the 9 machines with data, 6 have the official side faster at all three tiers (median ratio 0.60–0.83) and 3 flip, and at the flip the official seconds are themselves anomalous — on the i5-10300H the official medium tier takes 1050.8 s, 6–19 times the other machines at the same tier. The most direct case is two machines with the same Core Ultra 7 155H and the same 16 physical cores: Windows 10 gives 1.66 and 1.81 (rewrite faster) while Windows 11 gives 0.44 and 0.42 (official faster), the difference lying entirely on the official side (185.9 s against 73.1 s), with the Fast side nearly identical. The crossing of 1 in the scaling-test section is therefore an observation under the single-machine, thread-limit-1 protocol; across machines the direction of CellOracle changes with the computational environment.

Three further cells are unstable at the small tier, all with absolute times on the same order as the official side: AUCell (8 machines rewrite faster, 2 official faster out of 10), NMF (5 to 2 out of 8 with a defined ratio, plus 1 at exactly 1.00) and scTenifoldKnk (8 to 3 out of 11). The two AUCell reversals are a first-run constant overhead: on these two machines the Fast side of the small tier takes 2.0384 and 1.7564 s, whereas the same cell on the other machines takes 0.0014–0.0037 s, about three orders of magnitude apart, while the medium and large tiers of the same machines remain above 1. AUCell has 30 cells with a defined ratio, and the remaining 28 are all at least 1; both records are retained for the time being.

In total 27 records are not included: 10 timeouts, 11 numerical failures, 3 process crashes, 1 machine without an official arm, and 2 whose official seconds are 0 so that no ratio can be defined. In addition, 30 records ran below their requested tier, and the trigger is an 1800 s time budget rather than a memory cap (Table S4).

## 讨论

批量计算把留在逐对象循环里的乘法收成一次矩阵乘，每个对象读到的乘积保持不变 [16]。CellOracle 的 bagging ridge 将各袋设计矩阵的 Gram 与 Cholesky 分解放进同一次批计算 [17]，同一关系也把多个秩上重复的分解收成一次 Gram。当双方都调用 `irlba` 时，PAGODA2 两侧已经共享同一种因子分解，图 7 中这条阶梯在已测各档仍以官方版本更短 [25]，例如 1,000 个细胞的合成 VIPER 为 0.104 秒对 0.424 秒；这些档位按任务保留，不合并为单一加速比，因为比值随矩阵形状与基因集定义变化。

Batched computation collects the multiplications left inside a per-object loop into a single matrix multiplication, and the product read by each object is unchanged [16]. The bagging ridge in CellOracle puts the Gram and Cholesky factorisations of the per-bag design matrices into a single batched computation [17], and the same relation collapses the factorisations repeated across several ranks into one Gram. When both sides call `irlba`, PAGODA2 already shares the same factorisation, and this ladder in Figure 7 is still shorter on the official side at every measured rung [25], for example 0.104 s versus 0.424 s for synthetic VIPER with 1,000 cells; these rungs are kept per task and are not merged into a single speed-up, because the ratio varies with matrix shape and gene-set definition.

按公式保留汇总量依据的是目标公式只读取计数、和或矩。汇总量只覆盖目标公式需要的这些量。它们不是一般意义上的充分统计量。Fisher 充分性要求：给定统计量后，样本的条件分布不再依赖参数 [43]。singscore 的剖面标出官方时间的位置：95.45% 的核时间花在逐集合的 `mad` 上，评分公式不读取该返回值（补充图 S1）。当前 Fast 仍计算 MAD 并返回 dispersion。这份剖面没有证明改写已经省掉该量。Gray 等的数据立方以分组计数与合计支持后续聚合 [44]，与减少不再读取的中间量这一做法相近；树的分裂准则可由节点类别计数或样本量、和与平方和计算，基因集评分的相关步骤读取列矩，完整排名在集合之间共享则属于中间结果复用。PLAGE 与 PAGODA2 的第一主成分本身就是所报告的分数；CellChat 已发表的 P 值读取自举计数 [19]，沿自举轴分块累加这些计数即可完成该公式，无需保存整份概率立方。

Retaining only the summary quantities a formula reads rests on the fact that the target formula reads only counts, sums or moments. The summary quantities cover only what the target formula requires. They are not sufficient statistics in the general sense. Fisher sufficiency requires that, given the statistic, the conditional distribution of the sample no longer depends on the parameter [43]. The singscore profile locates the official time: 95.45% of its kernel time is spent on a per-set `mad` that the score formula does not read (Figure S1). The current Fast code still computes the MAD and returns dispersion. The profile does not show that the rewrite has dropped that quantity. The data cube of Gray et al. supports later aggregation through grouped counts and totals [44], which is close to the practice of discarding intermediates that are never read; a tree split criterion can be computed from node class counts or from the sample size, sum and sum of squares, the relevant step of gene-set scoring reads column moments, and sharing a full ranking across sets belongs to reuse of intermediate results. The first principal components of PLAGE and PAGODA2 are themselves the reported scores; the published P-value of CellChat reads bootstrap counts [19], and accumulating those counts in blocks along the bootstrap axis completes that formula without storing the full probability cube.

流式与分块把同一计算放进能够容纳的块，再合并为原来的估计量 [20]；中间结果复用则把重复子式只留一份，使用处改为读取 [22]，对称亲和、共享排名与共享对照网络因此只计算一次。85.7% 的内存削减比较的是两个改写版本，一版保存整份立方，一版改为分块计数；在相同输入上，这些改写保持已发表的估计量。Lähnemann 等要求单细胞方法同时可扩展、统计上可靠 [4]。求值路径优化针对的是可扩展性。

Streaming and blocking places the same computation into blocks that fit and then merges them into the original estimator [20]; reuse of intermediate results keeps only one copy of a repeated subexpression and turns its uses into reads [22], so that symmetric affinities, shared rankings and shared control networks are computed only once. The 85.7% memory reduction compares two rewritten versions, one storing the full cube and one switching to blocked counting; on identical inputs these rewrites preserve the published estimator. Lähnemann et al. require single-cell methods to be both scalable and statistically reliable [4]. Optimizing the evaluation path addresses scalability.

这些组织方式也可以跨过单个函数。复用的单位是定义相同的中间结果：AUCell、ssGSEA 与 aREA 共享同一次排序，再各自恢复并列秩；cisTarget 保留完整 motif 轴与原基因背景 [14]；CellOracle 只在有序预测变量及抽样一致时共享分解 [17]。在 GSE131907 上，排名组合把完整基因向量的排序由 2,400 次降至 800 次，10,000 基因时核时间相对独立调用为 1.53 倍，同一记录的子进程墙钟为 1.22 倍，峰值内存由 466.20 降至 249.41 MiB；连接到固定图后，315 项 VISION 一致性结果相同 [15]。表达图、调控先验、配体先验与空间亲和各自保持原定义，输出范围进一步决定可以释放的量：稀疏先验把单份数值数组由 32,000,000 字节降至 11,040 字节，分块 PCR 在系数与阈值后网络相同的条件下把峰值内存由 284.09 降至 227.94 MiB。时间、进程峰值与单个数组大小在结果中分别列出。

These organisational changes can also cut across individual functions. The unit of reuse is an intermediate result with an identical definition: AUCell, ssGSEA and aREA share the same ranking and then restore their own tie ranks; cisTarget retains the full motif axis and the original gene background [14]; CellOracle shares a factorisation only when the ordered predictors and the sampling are identical [17]. On GSE131907, the ranking combination reduces the sorting of full gene vectors from 2,400 to 800 times; at 10,000 genes the kernel time is 1.53 times the independent calls and the subprocess wall clock in the same record is 1.22 times, with peak memory falling from 466.20 to 249.41 MiB; after joining a fixed graph, the 315 VISION consistency results are identical [15]. The expression graph, regulatory prior, ligand prior and spatial affinity each keep their original definition, and the output scope further determines what can be released: the sparse prior reduces a single numerical array from 32,000,000 bytes to 11,040 bytes, and blocked PCR reduces peak memory from 284.09 to 227.94 MiB while the coefficients and the thresholded network remain identical. Time, process peak and individual array size are reported separately in the results.

智能体已被用于单细胞分析中的流程编写与函数调用 [8,9,10]。在自测肺腺癌切片上，表 10 与图 9 记录计划阶段的共享。计划获得共享入口后，五个请求都发生了跨方法共享。其中四个的评分核时间缩短（A/B 为 1.16–9.36）。只涉及共同矩子集的一个请求在该规模下为 0.88。计时不含模型推理和工具调度，也不含完整等待。这些记录说明：给出共享入口后，共享被采用，评分核时间可以更短。智能体是否自行发现共享，这里没有检验。把共享写入技能或插件，会使它在计划阶段成为默认调用。AlphaFold、AlphaFold 3 与 Boltz-2 以权重定义模型 [45,46,47]；实现上可以并列提供精确路径与快速路径，Exact 模式按原输出复现，Fast 模式改写实现并保留权重 [48]。四个算子给出相应的检查框架：映射成批，只保留估计量读取的统计量，累加分块，共享子式只计算一次。Scanpy 与 Seurat 一类接口可以保持稳定 [5,7]，底层求值路径则在明确的输出一致性要求下优化。

Agents have been used for pipeline authoring and function calling in single-cell analysis [8,9,10]. On the self-measured LUAD slice, Table 10 and Figure 9 record sharing at the planning stage. After the plan is given a sharing entry point, cross-method sharing occurs in all five requests. Four of them have shorter scoring kernel times (A/B of 1.16–9.36). The request that covers only a shared moment subset is 0.88 at this scale. The timing excludes model inference, tool dispatch and the full wait. The records show that sharing is used once an entry point is provided, and that scoring kernel time can be shorter. Whether the agent found the sharing on its own was not tested. Writing the sharing into a skill or plugin makes it the default call at the planning stage. AlphaFold, AlphaFold 3 and Boltz-2 define models by their weights [45,46,47]; an implementation can offer an exact path and a fast path side by side, with an Exact mode reproducing the original output and a Fast mode rewriting the implementation while preserving the weights [48]. The four operators provide the corresponding check framework: map into batches, keep only the statistics the estimator reads, accumulate in blocks, and compute a shared subexpression only once. Interfaces such as Scanpy and Seurat can remain stable [5,7], while the underlying evaluation path is optimized under explicit output-consistency requirements.

设计新算法时，应先识别结果真正依赖的计算，再检查过程中是否存在重复步骤或结果并不读取的步骤：对同一对象重复施加的映射，按每个集合重建的统计量，已发表的量只读取计数时仍被保存的整份立方，以及在每次使用处重新计算的共享子式。相同准备只执行一次，并按输出需求控制中间数组的保留范围。这些项目可在实现阶段逐项检查，再通过对照与消融评估具体改写；无论方法由研究者还是智能体提出，计算效率都与输出一致性及生物学有效性分别检验。

When designing a new algorithm, one should first identify the computations the result truly depends on and then check whether the process contains duplicated steps or steps whose results are never read: mappings applied repeatedly to the same object, statistics rebuilt for each set, a full cube still stored although the published quantity reads only counts, and a shared subexpression recomputed at every use. Identical preparation should be performed once, and the retention of intermediate arrays should be controlled by the output requirements. These items can be checked one by one at the implementation stage and then assessed through comparisons and ablations; whether a method is proposed by a researcher or by an agent, computational efficiency is examined separately from output consistency and biological validity.

GRNBoost2 可作为界定适用条件的反例。两侧虽都使用 25 轮早停窗口，但官方侧平均的是 scikit-learn 相邻两轮在各自袋外样本上的损失差，改写侧平均的是当前树在自身袋外细胞上的均方误差下降，早停所读取的序列因此已经改变，改写侧拟合的是另一个树集成；在 PBMC 80×40 上，两侧树数分别为 27.4 与 195 棵，Spearman 相关为 0.618，改写侧到 5,000 个细胞的核时间为 432 秒。这说明早停、交叉验证、袋外评估与随机抽样等控制流程本身也是估计量的一部分，不能只保留一个看似相同的窗口长度，而把窗口内的评价量替换为更易计算的量。相应的检查方式是逐项核对每轮使用的样本、损失定义、更新顺序与停止判据，并同时比较树数、停止轮次、输出排序及随规模的增长曲线；只有这些量保持一致，时间改善才可以解释为同一估计量的更快求值。CellOracle 在流式汇总系数统计时也遇到同类边界：常数系数与极大有限系数会因求和顺序或平方和溢出而改变统计量，最终实现保留原均值次序，并对受影响目标回退到原统计路径。

GRNBoost2 is a counterexample that marks where the conditions stop applying. Although both sides use a 25-round early-stopping window, the official side averages the loss difference of two adjacent scikit-learn rounds on their respective out-of-bag samples, whereas the rewritten side averages the decrease in mean squared error of the current tree on its own out-of-bag cells; the sequence read by early stopping has therefore changed, and the rewritten side fits a different tree ensemble. On PBMC 80×40 the numbers of trees are 27.4 and 195, the Spearman correlation is 0.618, and the kernel time of the rewritten side up to 5,000 cells is 432 s. This shows that control procedures such as early stopping, cross-validation, out-of-bag evaluation and random sampling are themselves part of the estimator, and that one cannot keep a seemingly identical window length while replacing the quantity evaluated inside the window with one that is easier to compute. The corresponding check is to verify, item by item, the samples, loss definition, update order and stopping criterion used in each round, and to compare at the same time the number of trees, the stopping round, the output ranking and the growth curve with scale; only when these quantities agree can a time improvement be interpreted as faster evaluation of the same estimator. CellOracle encountered a boundary of the same kind when summarising coefficient statistics in a streaming fashion: constant coefficients and very large finite coefficients can change the statistics through summation order or overflow in the sum of squares, and the final implementation preserves the original mean order and falls back to the original statistics path for affected targets.

上述对照在不同计算环境上完成：官方版本主对照与图 3 的比值来自 AMD EPYC 7543，跨方法共享及第二、第三轮优化在 macOS arm64 上测量，两者分别报告；13 种机型配置上的补充是不对称线程下的方向，不是图 3 的同等资源时间比或内存比，见“跨机型复现”一节与补充表 S4。官方版本主对照固定采用先 Fast 后官方版本的顺序，该顺序可能引入缓存热机偏置，共享实验已改用交替顺序；本文报告各侧三次测量的中位数，离散度保存在实验记录中。

The comparisons above were carried out in different computational environments: the official-implementation main comparison and the ratios in Figure 3 come from the AMD EPYC 7543, whereas cross-method sharing and the second and third rounds of optimization were measured on macOS arm64, and the two are reported separately; the supplement on 13 machine configurations is the direction under asymmetric threading, not a same-resource time or memory ratio for Figure 3 (the cross-machine reproduction section and Table S4). In addition, the official-implementation main comparison always ran Fast before the official version, an order that may introduce a warm-cache bias, whereas the sharing experiments alternate the order; this paper reports the median of three measurements per side, and the dispersion is kept in the experiment records.

## 数据与代码可用性

代码、图件与工作簿见 [https://github.com/E1-Exploer/Fast-algorithms](https://github.com/E1-Exploer/Fast-algorithms)。下面按正文中图的出现顺序列出投稿所需数据：每条给出图号、数据对象和获取途径。正文没有写出的登录号此处不补充。GSE131907 从 GEO 获取，本机没有这份矩阵。自测肺腺癌没有 GEO 登录号，在后续文章发表后提供。

**图 1.** 数据对象：跨方法共享与四类优化位置的示意图，不含表达矩阵。获取：代码库 `manuscript/figures/fig1_workflow.png` 与 `manuscript/figures/fig1_workflow.pptx`。

**图 2.** 数据对象：四页算子图。获取：代码库 `manuscript/figures/fig2_operators.pptx`，同目录有 `fig2_operators.png` 与 `fig2_operators.pdf`。没有单独的表达矩阵。

**图 3.** 数据对象：各任务时间比与内存比，结果表 `manuscript/data/fig3_time_memory.xlsx`；图文件 `manuscript/figures/fig3_time_memory.png`。该表中的表达子集按正文已写明的来源获取：10x Genomics 外周血单个核细胞 [31] 与 Kang 等的刺激后外周血单个核细胞 [32]（正文未给 GEO 登录号）、卵巢 CD4 T 细胞 `OV_scRNAseq_CD4.h5ad`（Zenodo 10.5281/zenodo.18520356）、GSE39582、GSE17536，以及自测肺腺癌（无 GEO 登录号，后续文章公开）。正文写明不并入本图的 singscore 与 GSVA z-score 线程上限 1/4/16 结果在 `manuscript/data/supplement_threads_singscore_gsva.xlsx`。

**图 4.** 数据对象：各计算步骤使用的四类优化，结果表 `manuscript/data/fig4_operator_occupancy.xlsx`；图文件 `manuscript/figures/fig4_operator_occupancy.png`。没有单独的表达矩阵。

**图 5.** 数据对象：消融核时间，结果表 `manuscript/data/fig5_ablation.xlsx`；图文件 `manuscript/figures/fig5_ablation.png`。正文写明 singscore 与 PAGODA2 为 PBMC 800×2,000，该外周血矩阵见 [31]，正文未给 GEO 登录号。

**补充图 S1.** 数据对象：官方核窗口六类时间构成，结果表 `manuscript/data/figS1_e3_profile.xlsx`；图文件 `manuscript/figures/figS1_e3_profile.png`。目录中没有同名 PDF。输入是正文所述线程上限 1、800×2,000、Hallmark 的剖面；正文未给该切片的 GEO 登录号。

**图 6.** 数据对象：已测输入上的输出差，结果表 `manuscript/data/fig6_error.xlsx`；图文件 `manuscript/figures/fig6_error.png`。CSOmap 的 TPM 与配体–受体表见 [21]；正文未另给 GEO 登录号。

**图 7.** 数据对象：合成规模阶梯的逐档核时间，结果表 `manuscript/data/fig7_scale.xlsx`；图文件 `manuscript/figures/fig7_scale.png`。阶梯按正文使用种子 21 的合成输入，不是一份公共表达矩阵。

**图 8.** 数据对象：scTenifoldNet 与 scTenifoldKnk README 的历史细胞×基因表，结果表 `manuscript/data/fig8_tenifold_readme.xlsx`；图文件 `manuscript/figures/fig8_tenifold_readme.png`。数值取自两包 README，见上述代码库。

**图 9.** 数据对象：自测肺腺癌 800×2,000 切片上的评分核时间与峰值内存，不含模型推理与工具调度，结果表 `manuscript/data/fig9_agent_e2e.xlsx`（即表 10）；图文件 `manuscript/figures/fig9_agent_e2e.png`。肺腺癌没有 GEO 登录号，在后续文章发表后提供。

表 4 至表 7 使用的 GSE131907 从 GEO 获取，本机没有该矩阵。补充表 S4 的结果表为 `manuscript/data/table_S4_cross_machine.xlsx`。

The code, figure files and workbooks are at [https://github.com/E1-Exploer/Fast-algorithms](https://github.com/E1-Exploer/Fast-algorithms). The entries below follow the order in which the figures appear in the text: each names the figure, the data object and the access route. Accessions that the text does not already give are not added here. GSE131907 is obtained from GEO; this machine does not hold that matrix. The in-house lung adenocarcinoma dataset has no GEO accession and is released after a later publication.

**Figure 1.** Data object: the schematic of cross-method sharing and where the four optimizations sit; it contains no expression matrix. Access: `manuscript/figures/fig1_workflow.png` and `manuscript/figures/fig1_workflow.pptx` in the repository.

**Figure 2.** Data object: the four-slide operator figure. Access: `manuscript/figures/fig2_operators.pptx` in the repository, with `fig2_operators.png` and `fig2_operators.pdf` in the same directory. There is no separate expression matrix.

**Figure 3.** Data object: per-task time and memory ratios, workbook `manuscript/data/fig3_time_memory.xlsx`; figure file `manuscript/figures/fig3_time_memory.png`. The expression subsets in that workbook are obtained from the sources already named in the text: 10x Genomics peripheral-blood mononuclear cells [31] and the stimulated peripheral-blood mononuclear cells of Kang et al. [32] (the text gives no GEO accession), the ovarian CD4 T-cell file `OV_scRNAseq_CD4.h5ad` (Zenodo 10.5281/zenodo.18520356), GSE39582, GSE17536, and the in-house lung adenocarcinoma dataset (no GEO accession; released after a later publication). The singscore and GSVA z-score thread-limit 1/4/16 results, which the text keeps out of this figure, are in `manuscript/data/supplement_threads_singscore_gsva.xlsx`.

**Figure 4.** Data object: which of the four optimizations each computational step uses, workbook `manuscript/data/fig4_operator_occupancy.xlsx`; figure file `manuscript/figures/fig4_operator_occupancy.png`. There is no separate expression matrix.

**Figure 5.** Data object: ablation kernel times, workbook `manuscript/data/fig5_ablation.xlsx`; figure file `manuscript/figures/fig5_ablation.png`. The text states that singscore and PAGODA2 use PBMC 800×2,000; that peripheral-blood matrix is [31], and the text gives no GEO accession.

**Figure S1.** Data object: the six-class composition of official kernel-window time, workbook `manuscript/data/figS1_e3_profile.xlsx`; figure file `manuscript/figures/figS1_e3_profile.png`. The directory has no PDF of the same name. The input is the thread-limit 1, 800×2,000, Hallmark profile described in the text; the text gives no GEO accession for that slice.

**Figure 6.** Data object: output differences on the measured inputs, workbook `manuscript/data/fig6_error.xlsx`; figure file `manuscript/figures/fig6_error.png`. The CSOmap TPM and ligand–receptor tables are those of [21]; the text gives no further GEO accession.

**Figure 7.** Data object: per-rung kernel times of the synthetic scaling ladders, workbook `manuscript/data/fig7_scale.xlsx`; figure file `manuscript/figures/fig7_scale.png`. As stated in the text, the ladders use synthetic input under seed 21 and are not a public expression matrix.

**Figure 8.** Data object: the historical cell × gene tables from the scTenifoldNet and scTenifoldKnk READMEs, workbook `manuscript/data/fig8_tenifold_readme.xlsx`; figure file `manuscript/figures/fig8_tenifold_readme.png`. The numbers are taken from those two READMEs in the repository above.

**Figure 9.** Data object: scoring kernel time and peak memory on the in-house lung adenocarcinoma 800×2,000 slice, excluding model inference and tool dispatch, workbook `manuscript/data/fig9_agent_e2e.xlsx` (Table 10); figure file `manuscript/figures/fig9_agent_e2e.png`. The lung adenocarcinoma dataset has no GEO accession and is released after a later publication.

GSE131907, used in Tables 4–7, is obtained from GEO; this machine does not hold that matrix. The workbook for Table S4 is `manuscript/data/table_S4_cross_machine.xlsx`.

## 图注

**图 1. 跨方法共享的整体结构与四类优化的作用位置。** 上层为共享准备层（第二层）：基因统计量、表达排序、网络构建、回归设计矩阵、固定先验准备与固定图表示各自只计算一次，供对应的下游方法读取，被消除的重复工作以灰色划叉方块表示。下层左侧为单个方法内部（第一层）的四类求值优化，原理见图 2；右侧给出复用的失效条件，细胞集合、基因顺序、表达层或参数改变后需要重新准备。图中唯一标注的数值是表 4 已报告的完整排序向量（2,400 → 800）。

**Figure 1. Overall structure of cross-method sharing and where the four optimizations act.** The upper band is the sharing layer (Level 2): gene statistics, one expression ranking, network construction, the regression design matrix, fixed-prior preparation and the fixed-graph representation are each computed once and read by the corresponding downstream methods, with the removed duplication shown as crossed-out grey blocks. The lower-left inset shows the four evaluation optimizations inside a single method (Level 1), whose principle is given in Figure 2; the lower-right inset gives the invalidation conditions, under which a changed cell set, gene order, expression layer or parameter requires preparation again. The only number marked on the figure is the full-sort vector count already reported in Table 4 (2,400 → 800).

**图 2. 四个求值优化。** 四页依次为（A）批量计算、（B）按公式保留汇总量、（C）流式与分块、（D）中间结果复用。各面板左侧为改写前、右侧为改写后，箭头表示数据流。（A）将分开的矩阵–向量乘改为一次矩阵乘，并将重复外积改为 \(X^{\mathsf T}X\)。（B）只保留公式所读取的汇总量：计数、和、平方和与阈值计数。（C）每次将一块送入累加器。（D）中间结果只计算一次，且仅在输入身份、元素顺序、数据表示与参数均未改变时复用。

**Figure 2. The four evaluation optimizations.** The four slides are (A) batched computation, (B) retaining only the summaries the formula reads, (C) streaming and blocking, and (D) reuse of an intermediate result. Each panel is a before (left) versus after (right) comparison, and the arrows show data flow. (A) sets separate matrix–vector products against one matrix product, and replaces repeated outer products by \(X^{\mathsf T}X\). (B) keeps only the summaries the formula reads: the count, the sum, the sum of squares, and a threshold count. (C) streams one block at a time into an accumulator. (D) computes an intermediate once and reuses it only when the input identity, element order, representation, and parameters are unchanged.

**图 3. 按任务合并的时间比与内存比。** 线程上限为 1，机器为 AMD EPYC 7543。时间比 = 官方中位核时间 / 改写中位核时间；内存比 = 官方进程峰值 RSS 中位数 / 改写进程峰值 RSS 中位数。大于 1 表示改写实现更快或峰值更低。横轴为比值的对数，竖线为 1 倍；条的端点是该任务各数据集比值的中位数，线段是最小到最大。

**Figure 3. Time and memory ratios merged by task.** Thread limit 1, machine AMD EPYC 7543. Time ratio = official median kernel time / rewritten median kernel time; memory ratio = official median process peak RSS / rewritten median process peak RSS. A value greater than 1 indicates that the rewritten implementation is faster or has a lower peak. The horizontal axis is the logarithm of the ratio and the vertical line marks 1×; the end of a bar is the median of that task's ratios across datasets and the line segment spans the minimum to the maximum.

**图 4. 各计算步骤使用的四类优化。** A 为批量计算，B 为按公式保留汇总量，C 为流式与分块，D 为中间结果复用。填色表示采用，空白表示未用，格子不表示时间或内存。

**Figure 4. The four optimization classes used by each computational step.** A is batched computation, B is retaining only the summary quantities a formula reads, C is streaming and blocking, and D is reuse of intermediate results. Shading indicates adoption and blank cells indicate non-use; the cells do not encode time or memory.

**图 5. 算子消融的核时间。** 深色为相应优化开启，浅色为关闭。有三次进程的栏，线段是这三次核时间的最小到最大。singscore 与 PAGODA2 为 PBMC 800×2,000，NNDSVD 的秩为 4、8 与 12；scTenifoldNet 的 2,000 基因结果为 secular 路径与直接奇异值分解的单次测量。

**Figure 5. Kernel time of the operator ablations.** Dark bars indicate that the corresponding optimization is enabled and light bars that it is disabled. Where three processes are available, the line segment spans the minimum to the maximum of the three kernel times. singscore and PAGODA2 are PBMC 800×2,000, the NNDSVD ranks are 4, 8 and 12, and the 2,000-gene scTenifoldNet result is a single measurement of the secular path and of direct singular value decomposition.

**图 6. 已测输入上的输出差。**（A）逐元素最大绝对误差，纵轴为对数，空心圆表示误差为 0，画在坐标下限；CellOracle 的圆点为共享统计量，菱形为系数均值。（B）Spearman 相关。

**Figure 6. Output differences on the measured inputs.** (A) Maximum absolute error per element, with a logarithmic vertical axis; open circles denote an error of 0 and are drawn at the lower limit of the axis, and for CellOracle the circles are the shared statistics while the diamonds are coefficient means. (B) Spearman correlation.

**图 7. 各优化算法的规模阶梯。** 横轴名称标在各面板下方，纵轴为线程上限 1 的核时间（秒），对数坐标。蓝色圆点为改写实现，橙色方点为官方版本，叉号为删失；点是该档保留测量的中位数。

**Figure 7. Scaling ladders of the optimized algorithms.** The axis names are given below each panel and the vertical axis is kernel time in seconds at a thread limit of 1, on a logarithmic scale. Blue circles denote the rewritten implementation, orange squares the official version and crosses censored runs; each point is the median of the retained measurements for that rung.

**图 8. scTenifoldNet 与 scTenifoldKnk 的阶梯。** 数字取自两包 README 的历史细胞×基因表。（A）Net 时间；（B）Knk 时间；（C）Net 内存。橙色方点为官方版本，蓝色圆点为本地 Fast 实现；Knk 的 README 未给出成对内存。

**Figure 8. Ladders of scTenifoldNet and scTenifoldKnk.** The numbers are taken from the historical cell × gene tables in the READMEs of the two packages. (A) Net time; (B) Knk time; (C) Net memory. Orange squares denote the official version and blue circles the local Fast implementation; the Knk README does not give paired memory.

**图 9. 智能体规划下的核时间与峰值内存。** 左：五个请求的核时间中位数（秒）；右：对应的峰值 RSS 中位数（MiB，含解释器）。A 为逐方法独立调用，B 为共享感知计划，每格为 3 个新进程的中位数。官方 R 实现（条件 C）的同一批请求见表 10，不并入此图。

**Figure 9. Kernel time and peak memory under agent planning.** Left: median kernel time (s) for the five requests; right: the corresponding median peak RSS (MiB, including the interpreter). A denotes independent per-method calls and B the shared-aware plan, and each cell is the median of three fresh processes. The official R implementation (condition C) on the same requests is given in Table 10 and is not merged into this figure.

## 参考文献

（参考文献均为英文文献，原文即为英文，故不重复列出；编号与正文引用一致。）

The reference list is already in English and is therefore not duplicated here; the numbering matches the in-text citations.

1. Svensson V, Vento-Tormo R, Teichmann SA. Exponential scaling of single-cell RNA-seq in the past decade. Nat Protoc. 2018;13:599–604. doi:10.1038/nprot.2017.149.
2. Svensson V, da Veiga Beltrame E, Pachter L. A curated database reveals trends in single-cell transcriptomics. Database (Oxford). 2020;2020:baaa073. doi:10.1093/database/baaa073.
3. CZI Cell Science Program, Abdulla S, Aevermann B, et al. CZ CELLxGENE Discover: a single-cell data platform for scalable exploration, analysis and modeling of aggregated data. Nucleic Acids Res. 2025;53(D1):D886–D900. doi:10.1093/nar/gkae1142.
4. Lähnemann D, Köster J, Szczurek E, et al. Eleven grand challenges in single-cell data science. Genome Biol. 2020;21:31. doi:10.1186/s13059-020-1926-6.
5. Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. Genome Biol. 2018. doi:10.1186/s13059-017-1382-0.
6. Amezquita RA, Lun ATL, Becht E, Carey VJ, Carpp LN, Geistlinger L, et al. Orchestrating single-cell analysis with Bioconductor. Nat Methods. 2020;17:137–145. doi:10.1038/s41592-019-0654-x.
7. Stuart T, Butler A, Hoffman P, Hafemeister C, Papalexi E, Mauck WM, et al. Comprehensive integration of single-cell data. Cell. 2019;177:1888–1902.e21. doi:10.1016/j.cell.2019.05.031.
8. Workman K, Yang Z, Muralidharan H, Abdulali A, Le H. scBench: evaluating AI agents on single-cell RNA-seq analysis. arXiv. 2026. doi:10.48550/arXiv.2602.09063.
9. Liu Y, Zhou L, Du X, He R, Zhang X, Shen R, et al. Benchmarking LLM-based agents for single-cell omics analysis. Genome Biol. 2026;27:123. doi:10.1186/s13059-026-03998-z.
10. Diks I, Yang Z, Banerjee A, Proctor T, Workman K. scBench-Long: verifiable benchmarking of long-horizon single-cell biology. LatchBio. 2026. [https://latch.bio/scbench-long](https://latch.bio/scbench-long). Accessed 2026 Oct 9.
11. Hänzelmann S, Castelo R, Guinney J. GSVA: gene set variation analysis for microarray and RNA-seq data. BMC Bioinformatics. 2013. doi:10.1186/1471-2105-14-7.
12. Aibar S, González-Blas CB, Moerman T, Huynh-Thu VA, Imrichová H, Hulselmans G, et al. SCENIC: single-cell regulatory network inference and clustering. Nat Methods. 2017;14:1083–1086. doi:10.1038/nmeth.4463.
13. Alvarez MJ, Shen Y, Giorgi FM, Lachmann A, Ding BB, Ye BH, Califano A. Functional characterization of somatic mutations in cancer using network-based inference of protein activity. Nat Genet. 2016;48:838–847. doi:10.1038/ng.3593.
14. Imrichová H, Hulselmans G, Kalender Atak Z, Potier D, Aerts S. i-cisTarget 2015 update: generalized cis-regulatory enrichment analysis in human, mouse and fly. Nucleic Acids Res. 2015;43:W57–W64. doi:10.1093/nar/gkv395.
15. DeTomaso D, Jones MG, Subramaniam M, Ashuach T, Ye CJ, Yosef N. Functional interpretation of single cell similarity maps. Nat Commun. 2019;10:4376. doi:10.1038/s41467-019-12235-0.
16. Dongarra JJ, Du Croz J, Hammarling S, Duff IS. A set of level 3 basic linear algebra subprograms. ACM Trans Math Softw. 1990;16:1–17. doi:10.1145/77626.79170.
17. Kamimoto K, Stringa B, Hoffmann CM, Jindal K, Solnica-Krezel L, Morris SA. Dissecting cell identity via network inference and in silico gene perturbation. Nature. 2023;614:742–751. doi:10.1038/s41586-022-05688-9.
18. Brunet JP, Tamayo P, Golub TR, Mesirov JP. Metagenes and molecular pattern discovery using matrix factorization. Proc Natl Acad Sci U S A. 2004;101:4164–4169. doi:10.1073/pnas.0308531101.
19. Jin S, Guerrero-Juarez CF, Zhang L, et al. Inference and analysis of cell-cell communication using CellChat. Nat Commun. 2021;12:1088. doi:10.1038/s41467-021-21246-9.
20. Lam MS, Rothberg EE, Wolf ME. The cache performance and optimizations of blocked algorithms. ACM SIGPLAN Notices. 1991;26(4):63–74. doi:10.1145/106973.106981.
21. Ren X, Zhong G, Zhang Q, Zhang L, Sun Y, Zhang Z. Reconstruction of cell spatial organization from single-cell RNA sequencing data based on ligand-receptor mediated self-assembly. Cell Res. 2020;30:763–778. doi:10.1038/s41422-020-0353-2.
22. Cocke J. Global common subexpression elimination. In: Proceedings of a symposium on Compiler optimization. 1970. p. 20–24. doi:10.1145/800028.808480.
23. Foroutan M, Bhuva DD, Lyu R, Horan K, Cursons J, Davis MJ. Single sample scoring of molecular phenotypes. BMC Bioinformatics. 2018. doi:10.1186/s12859-018-2435-4.
24. Frost HR. Variance-adjusted Mahalanobis (VAM): a fast and accurate method for cell-specific gene set scoring. Nucleic Acids Res. 2020;48:e94. doi:10.1093/nar/gkaa582.
25. Fan J, Salathia N, Liu R, Kaeser GE, Yung YC, Herman JL, et al. Characterizing transcriptional heterogeneity through pathway and gene set overdispersion analysis. Nat Methods. 2016;13:241–244. doi:10.1038/nmeth.3734.
26. Huynh-Thu VA, Irrthum A, Wehenkel L, Geurts P. Inferring regulatory networks from expression data using tree-based methods. PLoS One. 2010;5:e12776. doi:10.1371/journal.pone.0012776.
27. Moerman T, Aibar Santos S, Bravo González-Blas C, Simm J, Moreau Y, Aerts J, et al. GRNBoost2 and Arboreto: efficient and scalable inference of gene regulatory networks. Bioinformatics. 2019;35:2159–2161. doi:10.1093/bioinformatics/bty916.
28. Langfelder P, Horvath S. WGCNA: an R package for weighted correlation network analysis. BMC Bioinformatics. 2008;9:559. doi:10.1186/1471-2105-9-559.
29. Osorio D, Zhong Y, Li G, Huang JZ, Cai JJ. scTenifoldNet: a machine learning workflow for constructing and comparing transcriptome-wide gene regulatory networks. Patterns. 2020. doi:10.1016/j.patter.2020.100139.
30. Osorio D, Zhong Y, Li G, Xu Q, Yang Y, Tian Y, Chapkin RS, Huang JZ, Cai JJ. scTenifoldKnk: an efficient virtual knockout tool for gene function predictions via single-cell gene regulatory network perturbation. Patterns. 2022;3:100434. doi:10.1016/j.patter.2022.100434.
31. Zheng GXY, Terry JM, Belgrader P, Ryvkin P, Bent ZW, Wilson R, et al. Massively parallel digital transcriptional profiling of single cells. Nat Commun. 2017. doi:10.1038/ncomms14049.
32. Kang HM, Subramaniam M, Targ S, Nguyen M, Maliskova L, McCarthy E, et al. Multiplexed droplet single-cell RNA-sequencing using natural genetic variation. Nat Biotechnol. 2018;36:89–94. doi:10.1038/nbt.4042.
33. Marisa L, de Reyniès A, Duval A, Selves J, Gaub MP, Vescovo L, et al. Gene expression classification of colon cancer into molecular subtypes: characterization, validation, and prognostic value. PLoS Med. 2013;10:e1001453. doi:10.1371/journal.pmed.1001453.
34. Smith JJ, Deane NG, Wu F, Merchant NB, Zhang B, Jiang A, et al. Experimentally derived metastasis gene expression profile predicts recurrence and death in patients with colon cancer. Gastroenterology. 2010;138:958–968. doi:10.1053/j.gastro.2009.11.005.
35. Browaeys R, Saelens W, Saeys Y. NicheNet: modeling intercellular communication by linking ligands to target genes. Nat Methods. 2020;17:159–162. doi:10.1038/s41592-019-0667-5.
36. Liberzon A, Birger C, Thorvaldsdóttir H, Ghandi M, Mesirov JP, Tamayo P. The Molecular Signatures Database (MSigDB) hallmark gene set collection. Cell Syst. 2015;1:417–425. doi:10.1016/j.cels.2015.12.004.
37. Kanehisa M, Furumichi M, Sato Y, Ishiguro-Watanabe M, Tanabe M. KEGG: integrating viruses and cellular organisms. Nucleic Acids Res. 2021;49:D545–D551. doi:10.1093/nar/gkaa970.
38. Garcia-Alonso L, Holland CH, Ibrahim MM, Turei D, Saez-Rodriguez J. Benchmark and integration of resources for the estimation of human transcription factor activities. Genome Res. 2019;29:1363–1375. doi:10.1101/gr.240663.118.
39. Reuters. TrendForce sees chip prices surging 90–95% in Q1 from previous quarter. 2026 Feb 2. [https://www.reuters.com/technology/trendforce-sees-chip-prices-surging-90-95-q1-previous-quarter-2026-02-02/](https://www.reuters.com/technology/trendforce-sees-chip-prices-surging-90-95-q1-previous-quarter-2026-02-02/). Accessed 2026 Sep 28.
40. TrendForce. Memory price outlook for 1Q26 sharply upgraded; QoQ increases of all product categories to hit record highs. 2026 Feb 2. [https://www.trendforce.com/presscenter/news/20260202-12911.html](https://www.trendforce.com/presscenter/news/20260202-12911.html). Accessed 2026 Sep 28.
41. IDC. PC market enters volatile territory as memory shortage persists through 2027. 2026 Jun 2. [https://www.idc.com/resource-center/blog/pc-market-enters-volatile-territory-as-memory-shortage-persists-through-2027/](https://www.idc.com/resource-center/blog/pc-market-enters-volatile-territory-as-memory-shortage-persists-through-2027/). Accessed 2026 Sep 28.
42. TrendForce. Improved CPU supply narrows 2026 global notebook shipment decline to 9.4%, but brands still face heavy cost pressure. 2026 Sep 4. [https://www.trendforce.com/presscenter/news/20260904-13217.html](https://www.trendforce.com/presscenter/news/20260904-13217.html). Accessed 2026 Sep 28.
43. Fisher RA. On the mathematical foundations of theoretical statistics. Philos Trans R Soc Lond A. 1922;222:309–368. doi:10.1098/rsta.1922.0009.
44. Gray J, Chaudhuri S, Bosworth A, et al. Data cube: a relational aggregation operator generalizing group-by, cross-tab, and sub-totals. Data Min Knowl Discov. 1997;1:29–53. doi:10.1023/A:1009726021843.
45. Jumper J, Evans R, Pritzel A, Green T, Figurnov M, Ronneberger O, et al. Highly accurate protein structure prediction with AlphaFold. Nature. 2021;596:583–589. doi:10.1038/s41586-021-03819-2.
46. Abramson J, Adler J, Dunger J, Evans R, Green T, Pritzel A, et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. Nature. 2024;630:493–500. doi:10.1038/s41586-024-07487-w.
47. Passaro S, Corso G, Wohlwend J, Reveiz M, Thaler S, Somnath VR, et al. Boltz-2: towards accurate and efficient binding affinity prediction. bioRxiv. 2025. doi:10.1101/2025.06.14.659707.
48. Claude Science, Shuai R, Badkundri R, Fan V, Fatras K, Jarosch L, Shanehsazzadeh A. Accelerating open-source biomolecular models with Claude. Anthropic technical report. 2026 Sep 17 (updated 2026 Sep 21). [https://www.anthropic.com/research/claude-uplifts-biomolecular-modeling](https://www.anthropic.com/research/claude-uplifts-biomolecular-modeling). Accessed 2026 Sep 28.
