# scLazy：只计算所读取的量——单细胞分析中的批量计算、分块执行与中间结果复用

**scLazy: computing only what is read — batching, blocking and reuse of intermediate results in single-cell analysis**

Zeng Yuen¹#、Liu Ruiyan¹#、Xie Hongjie²、Feng Zhangchi、Luo Yangyifei、Hou Yongli¹\*、Chen Lihua¹\*

¹ 空军军医大学基础医学院免疫学教研室，西安
² 北京航空航天大学 WSELab

# 共同第一作者。
\* 通讯作者。Hou Yongli，hylyt222qb@fmmu.edu.cn；Chen Lihua，chenlh@fmmu.edu.cn。二人单位同为空军军医大学（第四军医大学）基础医学院免疫学教研室。通讯地址：陕西省西安市新城区长乐西路 169 号，710032。
Feng Zhangchi 与 Luo Yangyifei 的单位暂缺。

Yuen Zeng¹#, Ruiyan Liu¹#, Hongjie Xie², Zhangchi Feng, Yangyifei Luo, Yongli Hou¹\* and Lihua Chen¹\*

¹ Department of Immunology, School of Basic Medical Sciences, Air Force Medical University, Xi'an, China
² WSE Laboratory, Beihang University, Beijing, China

# These authors contributed equally.
\* Corresponding authors. Dr Yongli Hou, hylyt222qb@fmmu.edu.cn; Professor Lihua Chen, chenlh@fmmu.edu.cn. Both are also at the Department of Immunology, School of Basic Medical Sciences, Air Force Medical University (The Fourth Military Medical University), Xi'an, China. Correspondence: 169 Changle West Road, Xincheng District, Xi'an, Shaanxi 710032, P.R. China.
The affiliations of Zhangchi Feng and Yangyifei Luo have not yet been supplied.

> 说明：本文件为逐段对照稿，每个中文段落后紧跟其英文译文；表格先给中文版，再给英文版；参考文献不重复。

## 摘要 / Abstract

官方单细胞 RNA 测序算法在把同一表达矩阵送入基因集评分、调控活性估计和网络分析时，各方法独立执行会重复计算定义相同的准备，并保留公式从不读取、输出也不再需要的中间数组。随着单细胞测序的深度和规模增加，这些矩阵继续增大，相应开销也随之增加，而靠增加内存来跟上这一增长正变得越来越昂贵。本文的目标是在官方函数内部去掉这两类开销，同时使每个已发表的估计量保持不变。这里我们提出 scLazy，将单方法内部优化与跨方法共享结合为统一的计算工作流。它以目标输出所需的计算为依据，通过批量计算、只保留公式所读取的汇总量、流式与分块，以及中间结果复用来做到这一点。在输入、参数和统计定义兼容时，共享统计量、排序与网络准备，并保留各方法的并列秩处理和结果汇总规则。在 320 个基因上，scTenifoldNet 为 71.61 倍（150.353 秒降至 2.0997 秒），scTenifoldKnk 为 59.93 倍（75.4620 秒降至 1.2591 秒）；在 7,500 个细胞 × 5,000 个基因上，Net 从 36,960 秒降至 122.1 秒，Knk 从 36,927 秒降至 18.65 秒。在其余保持估计量不变的比较中，加速为 1.27 倍至 226 倍。跨方法时，复用的单位是定义相同的中间结果，智能体在写计划时可以选择这一共享步骤。后来写出的方法，无论由研究者还是由智能体写出，都可以按同一方式检查：写明公式读取什么，把重复的准备只算一次，保留 Scanpy 或 Seurat 的调用，并要求输出一致。

Official single-cell RNA-seq algorithms, when one expression matrix is passed through gene-set scoring, regulatory-activity estimation and network analysis, recompute preparations that share one definition whenever each method runs independently, and retain intermediate arrays that the formula never reads and that the output no longer needs. As the depth and scale of single-cell sequencing increase, these matrices continue to grow, so that cost grows with them, and adding memory is an increasingly expensive way to keep up. The aim is to remove both costs inside the official functions and to leave each published estimator unchanged. Here we present scLazy, a workflow that combines optimization within each method with sharing across methods. It organizes computation around the quantities required by each output, by batched computation, retention of only the summaries a formula reads, streaming and blocking, and reuse of intermediate results. When inputs, parameters and statistical definitions are compatible, scLazy shares statistics, rankings and network preparation while preserving method-specific tie handling and aggregation rules. At 320 genes, scTenifoldNet is 71.61-fold (150.353 s to 2.0997 s) and scTenifoldKnk is 59.93-fold (75.4620 s to 1.2591 s); at 7,500 cells × 5,000 genes, Net falls from 36,960 s to 122.1 s and Knk from 36,927 s to 18.65 s. Elsewhere, unchanged estimators span 1.27- to 226-fold. Across methods, the unit of reuse is an intermediate with the same definition, and an agent can select that shared step when it writes the plan. A method written later, by a researcher or by an agent, can be checked the same way: name what the formula reads, compute a repeated preparation once, keep the Scanpy or Seurat call, and require the output to agree.

**关键词：** scLazy；单细胞转录组；基因集评分；批量计算；分块算法；中间结果复用

**Keywords:** scLazy; single-cell transcriptomics; gene-set scoring; batched computation; blocked algorithms; intermediate-result reuse

## 引言 / Introduction

单细胞分析常在同一表达矩阵上依次做基因集评分、调控活性估计和网络分析。单细胞 RNA 测序出现后的十年间，单次实验可测定的细胞数呈指数增长 [1]。到 2020 年，已发表的单细胞转录组研究超过 1000 项，鉴定出的细胞类型数随所分析细胞数增加 [2]。CZ CELLxGENE Discover 在 2025 年收录的社区数据超过 9300 万个不重复细胞，并且还在增加 [3]。现有方法尚未完全解决可扩展性，实验规模仍会继续扩大 [4]。2026 年的行业预测显示，个人电脑用 DRAM 价格预计至少翻倍，整机平均售价亦将明显上调 [39,40,41,42]。开销随矩阵增加，加内存不是稳妥出路。

Single-cell analysis routinely applies gene-set scoring, regulatory-activity estimation and network analysis to the same expression matrix. In the decade after single-cell RNA sequencing appeared, the number of cells measurable in one experiment grew exponentially [1]. By 2020, more than 1,000 single-cell transcriptomic studies had been published, and the number of cell types identified increased with the number of cells analysed [2]. In 2025, CZ CELLxGENE Discover reported more than 93 million unique cells in community-contributed datasets, and that count is still growing [3]. Existing methods have not fully solved scalability, and experiment sizes will keep increasing [4]. Industry forecasts for 2026 indicate that DRAM prices for personal computers are projected to at least double and that average system selling prices are projected to rise markedly [39,40,41,42]. The cost grows with the matrix, and adding memory is not a stable way to keep up.

这些时间主要花在已发表函数内部的两类开销上。一类是定义相同、却按基因集或按方法重做的准备：同一细胞中的表达排名会被多个基因集再读一次，同一套基因均值和方差会被多个评分再算一次。另一类是公式只读取计数、和或方差，实现却先保存整份中间数组。去掉这两类开销时，已发表的估计量必须保持不变。

Most of this time is spent on two costs inside the published functions. One is preparation that has the same definition but is repeated per gene set or per method: the expression ranking in one cell is read again by several gene sets, and one set of gene means and variances is recomputed by several scores. The other is an implementation that stores a full intermediate array when the formula reads only a count, a sum or a variance. Removing either cost has to leave the published estimator unchanged.

这些对象本来就写在各方法的公式里，后面的方法还会再读。AUCell、ssGSEA 与 aREA 可以共用一次表达排序，再各自恢复并列秩 [12,13,49,50]。AddModuleScore、GSVA 的 z-score 与 PLAGE、以及 VAM 可以共用一次均值、方差和标准化 [7,11,24,51,52]。多列得分接到同一张 VISION 图时，可以共用该图的权重与度 [15]。复用的单位是定义相同的中间结果。它可以在后续方法运行前算好，Scanpy 或 Seurat 的调用仍然保留 [5,7]。

These objects are already written in the formulas, and later methods read them again. AUCell, ssGSEA and aREA can share one expression ranking and then restore their own tie ranks [12,13,49,50]. AddModuleScore, the GSVA z-score and PLAGE, and VAM can share one mean, one variance and one standardisation [7,11,24,51,52]. When several score columns are joined to one VISION graph, they can share that graph's weights and degrees [15]. The unit of reuse is an intermediate result with the same definition. It can be computed before the later methods run, and the Scanpy or Seurat call can stay [5,7].

现有实现没有按这个单位来做。官方函数按集合或按方法重做准备。增加线程不属于这四类优化；图 3 的主对照把线程上限设为 1。改变早停评价量的改写得到的是另一个估计量，GRNBoost2 即属此类 [27]。语言智能体已经用于编写并运行这些调用 [8,9,10]。逐方法调用仍会重做准备。本文能核对的是：技能写明哪些步骤定义相同，条件 B 执行共享入口，插桩计数显示重复的均值、方差、标准化和排序被合并。该实验评价共享调用的执行效果，不评价计划是否自行发现共享。

Current implementations do not use this unit. Official functions repeat the preparation per set or per method. Adding threads is not one of the four optimizations; the main comparison in Figure 3 sets the thread limit to 1. A rewrite that changes the early-stopping quantity fits a different estimator, and GRNBoost2 is in that class [27]. Language agents are already used to write and run these calls [8,9,10]. Per-method calls still repeat the preparation. What this paper can check is that the skill states which steps share a definition, that condition B executes the shared entry, and that instrumented counts show the repeated mean, variance, standardisation and sort were merged. The experiment evaluates the execution of shared calls. It does not evaluate whether a plan found the sharing by itself.

这里提出 scLazy。在单个方法内部，它用批量计算、只保留公式所读取的汇总量、流式与分块，以及中间结果复用来组织求值。这些优化再进入多方法的组合计算，形成可跨方法共享中间结果的工作流。只有输入、参数和统计定义兼容时，才共享统计量、排序与网络准备，并保留各方法自己的并列秩处理和结果汇总规则。

Here we present scLazy. Inside one method, it organises evaluation by batched computation, retention of only the summaries a formula reads, streaming and blocking, and reuse of intermediate results. These optimizations then enter combined computation across methods, in a workflow that can share intermediate results. Statistics, rankings and network preparation are shared only when the inputs, parameters and statistical definitions are compatible, and each method keeps its own tie handling and aggregation rules.

在 320 个基因、线程上限 1 时，scTenifoldNet 为 71.61 倍（150.353 秒降至 2.0997 秒），scTenifoldKnk 为 59.93 倍（75.4620 秒降至 1.2591 秒）[29,30]。在 7,500 个细胞 × 5,000 个基因上，Net 从 36,960 秒降至 122.1 秒，Knk 从 36,927 秒降至 18.65 秒。在其余保持估计量不变、且改写更快的比较中，核时间比为 1.27 倍至 226 倍。图 3 仍包含 PAGODA2 的 irlba 路径，中位时间比为 0.26，官方更快 [25]。规模阶梯的最大共同完成档上，22 条里有 6 条官方更快；其中 GRNBoost2 使用了不同的早停评价量 [27]。跨方法共享在 10,000 基因上把完整排序由 2,400 次降至 800 次。五个请求上，共享入口已被执行。评分核时间与进程墙钟是两层计时；后者从已保存切片上的工作进程启动计到结果写出，不含模型推理和工具调度。贡献在于这些已发表方法如何求值，不是一项新的生物学测定。

At 320 genes and a thread limit of 1, scTenifoldNet is 71.61-fold (150.353 s to 2.0997 s) and scTenifoldKnk is 59.93-fold (75.4620 s to 1.2591 s) [29,30]. At 7,500 cells × 5,000 genes, Net falls from 36,960 s to 122.1 s and Knk from 36,927 s to 18.65 s. Among the other comparisons that keep the estimator unchanged and on which the rewrite is faster, the kernel-time ratios run from 1.27-fold to 226-fold. Figure 3 still includes the PAGODA2 irlba path. Its median time ratio is 0.26, so the official side is faster [25]. At the largest rung completed on both sides of the scale ladders, 6 of 22 are official-faster, and GRNBoost2 among them uses a different early-stopping quantity [27]. Cross-method sharing at 10,000 genes reduces full sorts from 2,400 to 800. On the five requests, the shared entry was executed. Scoring kernel time and process wall clock are two layers of timing. The latter runs from worker-process start to result writing on a saved slice, and excludes model inference and tool dispatch. The contribution is how these published methods are evaluated, not a new biological assay.

## 材料与方法 / Materials and methods

图 1 给出优化的整体结构。上层是跨方法共享的准备层：一个准备结果只计算一次，供多个下游方法读取。下层是单个方法内部的四类求值优化，原理见图 2。

Figure 1 shows the structure of the optimizations. The upper band is the cross-method sharing layer: one prepared result is computed once and read by several downstream methods. The lower band is the four evaluation optimizations inside a single method. Figure 2 shows how they work.

![图 1 / Figure 1. 跨方法共享的整体结构与四类优化的作用位置 / Overall structure of cross-method sharing and where the four optimizations act](figures/fig1_workflow.png)

### 四类计算优化 / Four classes of computational optimization

四类优化改的是计算怎样组织，以及中间结果怎样保留。每一类都先固定目标公式、输入顺序、参数和随机过程，再核对改写后的输出。

The four classes change how a computation is organised and which intermediate results are kept. For each class, the target formula, input order, parameters and random process are fixed first, and the rewritten output is then checked.

**批量计算（A）。** 批量计算成立的条件是对象之间的运算相同。官方实现常在对象循环里重复同一种乘法或分解。这些步骤可以收成一次矩阵乘法或一次批量求解，每个对象读到的仍是自己那一块乘积，原来的代数关系不变 [16]。目的是去掉循环中的重复调用。预测变量、抽样下标或回归参数不同时，设计矩阵及其分解不能放进同一次批计算。CellOracle 的多个回归目标只在这些量一致时共用设计矩阵及其分解。Brunet 更新直接计算矩阵乘积，并用因子矩阵的行和与列和做归一化 [17,18]。浮点求和的次序可以改变，所以改写后用数值比较核对，而不能只凭公式相同就视为逐位相同。

**Batched computation (A).** Batched computation holds when the operation is the same across objects. Official implementations often repeat the same multiplication or factorisation inside a loop over objects. Those steps can be gathered into one matrix multiplication or one batched solve. Each object still reads its own block of that product, and the original algebraic relation is unchanged [16]. The aim is to remove the repeated calls inside the loop. When the predictors, the sampling indices or the regression parameters differ, the design matrix and its factorisation cannot enter the same batched computation. The regression targets in CellOracle share one design matrix and its factorisation only when those quantities agree. The Brunet update computes the matrix product directly and normalises with the row and column sums of the factor matrices [17,18]. The order of floating-point summation can change, so the rewrite is checked by numerical comparison. Agreement of the formula alone does not make the results identical bit for bit.

**按公式保留汇总量（B）。** 汇总量成立的条件是已发表输出只读取计数、和、平方和或方差。有些实现却先生成并保存完整中间数组。原理是把完整中间数组投影成这些量，而不是为样本另找一个充分统计量。Fisher 充分性要求：给定统计量后，样本的条件分布不再依赖参数。这里的汇总量不满足这一点，它们只服务该公式 [43]。Gray 等的数据立方用分组计数与合计支持后续聚合；树的分裂准则可以由节点类别计数计算，也可以由样本量、和与平方和计算 [44]。基因集评分的相关步骤读取列矩。整数计数可以逐块相加而保持原值。CellChat 的置换检验读取超过观测概率的计数，因此该输出不必保存全部置换概率 [19]。CellOracle 在不返回抽样系数时，在计算过程中累加统计量。浮点平方和会因次序和溢出改变，这时必须回到原来的求和次序。剖面可以指出公式不读的返回值，例如 singscore 逐集合的离散度估计（补充图 S1）。指出它不被读取，并不等于当前实现已经把它去掉。当前 Fast 仍计算 MAD，并返回 dispersion。

**Retaining only the summary quantities a formula reads (B).** A summary is valid when the published output reads only a count, a sum, a sum of squares or a variance. Some implementations nevertheless build and store the full intermediate array first. The principle is to project that array onto those quantities, not to find another sufficient statistic for the sample. Fisher sufficiency requires that, given the statistic, the conditional distribution of the sample no longer depends on the parameter. The summaries here do not meet that requirement. They serve that formula alone [43]. The data cube of Gray et al. supports later aggregation with grouped counts and totals, and a tree split criterion can be computed from node class counts or from the sample size, the sum and the sum of squares [44]. The relevant step of gene-set scoring reads column moments. Integer counts can be added block by block and keep their original value. The CellChat permutation test reads how many permutations exceed the observed probability, so that output does not need every permutation probability [19]. When CellOracle does not return the sampled coefficients, it accumulates the statistics during the computation. A floating-point sum of squares can change with order and with overflow, and the original summation order then has to be kept. A profile can locate a return value the formula does not read, such as the per-set dispersion estimate in singscore (Figure S1). Locating that unread value does not mean the current implementation has removed it. The current Fast code still computes the MAD and returns dispersion.

**流式与分块（C）。** 分块成立的条件是同一次计算可以放进能够放下的块，再合并成原来的估计量 [20]。整份中间结果可能超过可用内存。可释放的临时数组只留在当前块内。整数计数直接累加。浮点归约要检查舍入和极值。分块限制的是可释放的临时数组。输入、输出，以及公式必须整份读取的部分，仍占内存。例如 CSOmap 若返回完整细胞亲和矩阵，输出空间仍随细胞数的平方增长 [21]。合并本身有开销。省下的中间数组不够大时，分块可以不缩短时间。时间缩短也不等于峰值内存下降，因为输出和解释器仍在。

**Streaming and blocking (C).** Blocking holds when the same computation can be placed in blocks that fit and then merged back into the original estimator [20]. A full intermediate result may not fit in the available memory. A releasable temporary array stays inside the current block. Integer counts are accumulated directly. Floating-point reductions are checked for rounding and extremes. Blocking limits temporary arrays that can be released. The input, the output and any part the formula must read in full still occupy memory. If CSOmap returns the full cell-affinity matrix, the output still grows with the square of the cell count [21]. The merge has a cost of its own. When the intermediate array it avoids is not large enough, blocking need not shorten the time. A shorter time is also not a lower peak memory, because the output and the interpreter remain.

**中间结果复用（D）。** 中间结果复用与消除公共子表达式相同：输入和参数相同的子式只算一次，后面的使用改为读取 [22]。多个集合或多次调用会在相同输入上重复计算排序、矩、分解或网络。共享对象在一次组合调用中显式传入。细胞集合、基因顺序、表达层或参数改变后，该对象失效，需要重新准备。复用的是定义相同的中间结果。各方法自己的并列秩处理和结果汇总仍留在读取之后。

**Reuse of intermediate results (D).** Reuse of an intermediate result is the same principle as common-subexpression elimination: a subexpression with the same inputs and parameters is computed once, and later uses read that copy [22]. Several sets or several calls may recompute a ranking, a moment, a factorisation or a network on the same inputs. Shared objects are passed explicitly in one combined call. If the cell set, gene order, expression layer or parameters change, that object is no longer valid and is prepared again. What is reused is an intermediate result with the same definition. Each method's own tie handling and aggregation remain after that read.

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

### 实现范围与对照设计 / Implementation scope and comparison design

基因集评分对照包括 singscore、AUCell、AddModuleScore，以及 GSVA 的 z-score、PLAGE 与 ssGSEA [7,11,12,23,24,49,50,51,52]。VAM 只比较对角平方距离，不含 Gamma 拟合、CDF 转换和显著性检验 [24]。VIPER-Fast 实现 aREA 内核。官方对照是过滤后基因背景上的 `viper()`（`method="none"`、`minsize=25`、`pleiotropy=FALSE`、`bootstraps=0`），不含 VIPER 的其他流程 [13]。

The gene-set scoring comparisons include singscore, AUCell, AddModuleScore, and the GSVA z-score, PLAGE and ssGSEA [7,11,12,23,24,49,50,51,52]. VAM is compared only on the diagonal squared distance, without Gamma fitting, CDF transformation or significance testing [24]. VIPER-Fast implements the aREA kernel. The official comparison is a `viper()` call on the filtered gene background (`method="none"`, `minsize=25`, `pleiotropy=FALSE`, `bootstraps=0`) and does not include the other VIPER pipelines [13].

NMF-Fast 包括 NNDSVD 初始化和固定步数的 Brunet KL 更新，不含 R `nmf()` 的其他算法和对象流程 [18,53]。PAGODA2 对照各基因集的领先奇异值、相应缩放量和同宽随机对照，不输出每个细胞的 PC1 得分。Gram 路径和双方都使用 `irlba` 的路径分开记录 [25,54]。Arboreto-Fast 的单层树桩、GENIE3 随机森林和 GRNBoost2 分开报告。后两者的随机数发生器与官方版本不同，GRNBoost2 的早停评价量也不同 [26,27]。

NMF-Fast includes NNDSVD initialisation and a fixed number of Brunet KL updates, and not the other algorithms or object workflows of R `nmf()` [18,53]. The PAGODA2 comparison uses the leading singular value of each gene set, the corresponding scaling quantity and random controls of the same width. It does not return a PC1 score per cell. The Gram path and the path on which both sides use `irlba` are recorded separately [25,54]. Arboreto-Fast reports single-layer stumps, GENIE3 random forests and GRNBoost2 separately. The latter two use a random-number generator different from the official one, and GRNBoost2 also uses a different early-stopping quantity [26,27].

CellChat 对照通讯概率和置换 P 值，WGCNA 对照指定类型的拓扑重叠矩阵 [19,28]。CellOracle 把完整 `Net` 调用和回归适配层分开界定。scTenifoldNet 把单次网络构建和完整网络比较分开界定。CSOmap 把亲和矩阵和空间嵌入分开界定 [17,21,29]。scTenifoldKnk 的网络准备、固定网络后的虚拟敲除和批量复用分开记录 [30]。cisTarget 评价 recovery AUC 和 NES，VISION 评价给定图上的 Geary 一致性 [55]。两者都不包括随机程序、经验 P 值或完整分析对象 [14,15]。

CellChat is compared on communication probabilities and permutation P-values, and WGCNA on the topological overlap matrix of the specified type [19,28]. For CellOracle, the full `Net` call and the regression adapter are recorded separately. For scTenifoldNet, one network construction and the full network comparison are recorded separately. For CSOmap, the affinity matrix and the spatial embedding are recorded separately [17,21,29]. For scTenifoldKnk, network preparation, virtual knockout on a fixed network and batched reuse are recorded separately [30]. cisTarget is assessed on recovery AUC and NES, and VISION on Geary consistency over a given graph [55]. Neither comparison includes random programs, empirical P-values or the complete analysis object [14,15].

### 数据与输入准备 / Data and input preparation

数据包括 10x Genomics 外周血单个核细胞 [31]、Kang 等的刺激后外周血单个核细胞 [32]、肺腺癌表达矩阵、卵巢 CD4 T 细胞矩阵、GSE39582 [33] 和 GSE17536 [34]。基因集与调控资源包括 MSigDB Hallmark 7.5 [36]、KEGG [37]、DoRothEA [38]、NicheNet 配体–靶矩阵 [35]，以及 CSOmap 的 TPM 与配体–受体表 [21]。每个比较单元是一个预先固定的矩阵子集加一个任务。子集在随机种子 21 下抽取。计数矩阵用选定细胞的全部父基因计算文库大小，变换为 $\log(1+\mathrm{counts}/\mathrm{library}\times10^{4})$，再按方差选取基因。已经标准化的矩阵保留其存储值。

The data are 10x Genomics peripheral blood mononuclear cells [31], the stimulated peripheral blood mononuclear cells of Kang et al. [32], a lung adenocarcinoma expression matrix, an ovarian CD4 T-cell matrix, GSE39582 [33] and GSE17536 [34]. The gene-set and regulatory resources are MSigDB Hallmark 7.5 [36], KEGG [37], DoRothEA [38], the NicheNet ligand–target matrix [35], and the CSOmap TPM and ligand–receptor tables [21]. Each comparison unit is one pre-fixed matrix subset plus one task. Subsets were drawn with random seed 21. For count matrices, library size was computed from all parent genes of the selected cells, values were transformed to $\log(1+\mathrm{counts}/\mathrm{library}\times10^{4})$, and genes were then selected by variance. Matrices that were already standardised kept their stored values.

肺腺癌矩阵是自测数据，来自三名患者的肿瘤与癌旁文库，检测方案为 10x 3' 转录组。六个样本 `LC_1A`、`LC_1B`、`LC_2A`、`LC_2B`、`LC_3A` 和 `LC_3B` 分别是患者 `LC_1`、`LC_2` 和 `LC_3` 的肿瘤与癌旁。注释表有 42,227 个细胞。其中 40 个细胞的类型对不上时钟模型的细胞类型名。格式化后保留 42,187 个细胞，肿瘤 22,382 个，癌旁 19,805 个。计时使用 scAgeClock 格式化后的矩阵。前四列是检测方案、细胞类型、组织和性别，其余基因名来自模型的 `h5ad_var.tsv`。计时前去掉这四列，保留已存数值，在种子 21 下抽取 800 个细胞，再按方差选取 2,000 个基因。该数据还没有 GEO 登录号，与下面的公开数据 GSE131907 分开记录，将在后续文章中公开。

The lung adenocarcinoma matrix is in-house data from libraries prepared from tumour and adjacent tissue from three patients, assayed with the 10x 3' transcriptome protocol. The six samples `LC_1A`, `LC_1B`, `LC_2A`, `LC_2B`, `LC_3A` and `LC_3B` are samples from tumour and adjacent tissue from patients `LC_1`, `LC_2` and `LC_3`. The annotation table has 42,227 cells. Forty of them cannot be matched to a cell-type name in the clock model. After formatting, 42,187 cells remain: 22,382 from tumour tissue and 19,805 from adjacent tissue. Timing uses the matrix formatted by scAgeClock. The first four columns are assay, cell type, tissue and sex. The remaining gene names come from the model's `h5ad_var.tsv`. Before timing, those four columns are removed and the stored values are kept. Under seed 21, 800 cells are drawn and 2,000 genes are then selected by variance. This dataset has no GEO accession yet. It is recorded separately from the public GSE131907 data below and will be released in a later article.

卵巢矩阵是 SecActPy 0.2.0 示例中的 `OV_scRNAseq_CD4.h5ad`，数据记录为 10.5281/zenodo.18520356。本地文件与记录中同名对象的字节数和 MD5 一致。该矩阵有 788 个细胞和 27,157 个基因，全部细胞保留。细胞类型为 `CD4_central_memory` 402 个、`CD4_Th1_like` 358 个和 `CD4_naive` 28 个。计数按文库大小变换为 $\log(1+\mathrm{counts}/\mathrm{library}\times10^{4})$，再按方差选取 2,000 个基因。原始记录称它是卵巢癌 CD4 T 细胞子集，没有样本条形码或上游登录号。

The ovarian matrix is `OV_scRNAseq_CD4.h5ad` from the SecActPy 0.2.0 examples. The data record is 10.5281/zenodo.18520356. The local file matches the object of the same name in byte count and MD5. The matrix has 788 cells and 27,157 genes, and all cells are kept. The cell types are `CD4_central_memory` (402), `CD4_Th1_like` (358) and `CD4_naive` (28). Counts were transformed by library size to $\log(1+\mathrm{counts}/\mathrm{library}\times10^{4})$, and 2,000 genes were then selected by variance. The original record calls it an ovarian-cancer CD4 T-cell subset and gives no sample barcodes or upstream accession.

跨方法共享以及第二、第三轮优化沿用 GSE131907 在种子 21 下抽取的原来 800 个细胞，细胞顺序保持不变。2,000 基因和 10,000 基因切片按选定细胞的原始 UMI 均值选取，与官方对照的高方差选基因分开记录。表达先计算 `log1p(counts / library_size × 10000)`。文库大小来自全部 29,634 个父基因，不除以切片最大值。再把每个完整切片上的 log1p 矩阵除以该切片的最大值，然后才按需要的基因过滤。需要计数的方法读取保存的 counts。Hallmark 匹配后分别保留 49 个和 50 个集合。aREA 的共享实验使用 DoRothEA A/B/C、`likelihood=1`、`minsize=20`，分别留下 21 个和 156 个调控子。这些参数与前面的 `viper()` 对照不同。

Cross-method sharing and the second and third optimization rounds reuse the original 800 cells drawn from GSE131907 under seed 21, in the stored cell order. The 2,000-gene and 10,000-gene slices were selected by mean raw UMI in the chosen cells and are recorded separately from the high-variance gene selection of the official comparison. Expression is computed as `log1p(counts / library_size × 10000)`. Library sizes come from all 29,634 parent genes and are not divided by the slice maximum. The log1p matrix of each complete slice is then divided by that slice's maximum, and only after that step are genes filtered to those a method needs. Methods that need counts read the stored counts. Hallmark matching retains 49 and 50 sets. The aREA sharing experiment uses DoRothEA A/B/C with `likelihood=1` and `minsize=20`, leaving 21 and 156 regulons. These parameters differ from the `viper()` comparison above.

评分到图的组合使用同一张细胞状态图：PCA 20 维，28 个近邻，排除自身，权重用 VISION 的距离公式。网络组合使用保存切片的前 128 个基因，把 800 个细胞按顺序分成两组，每组 400 个，并对 MALAT1、FTL 和 TMSB4X 各做一次虚拟敲除。这些分组用来核对计算。真实 cisTarget 实验保留 hg38/refseq-r80/mc9nr 数据库的全部 24,453 个 motif 和原来的 27,015 个基因背景，并载入 49 个 Hallmark 集合涉及的 897 个成员基因列。原始排名和截断阈值的背景不变。这里的 800 是用来定义集合成员来源的细胞数，排名矩阵的行是 motif。

The score-to-graph combination uses one cell-state graph: 20 PCA dimensions, 28 neighbours excluding self, and the VISION distance weights. The network combination uses the first 128 genes of the stored slice, splits the 800 cells in order into two groups of 400, and performs one virtual knockout each of MALAT1, FTL and TMSB4X. These groupings check the computation. The real cisTarget experiment keeps all 24,453 motifs and the original 27,015-gene background of the hg38/refseq-r80/mc9nr database, and loads the 897 member-gene columns from the 49 Hallmark sets. The background of the original ranking and truncation threshold is unchanged. Here, 800 is the number of cells used to define set membership, and the rows of the ranking matrix are motifs.

### 测量协议与基线 / Measurement protocol and baselines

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

上述对照把 BLAS、OpenMP 和算法线程上限设为 1。性能取三次测量的中位数。官方主对照机器是 Linux 5.15.0-113-generic、AMD EPYC 7543（16 个逻辑 CPU），MemTotal 为 96,806,260 kB。R 与 Python 版本为 4.5.3 和 3.12。主要官方版本为 singscore 1.30、GSVA 2.4.4、AUCell 1.32、NMF 0.28 和 CellOracle 0.18.0。跨方法共享以及第二、第三轮优化在 macOS arm64 上测量，与官方主对照分开报告。第三轮记录的环境是 Python 3.12.14、NumPy 2.5.3、SciPy 1.18.1 和 OpenBLAS 0.3.34。CellOracle 另外使用 pandas 3.0.6 和 scikit-learn 1.9.1。环境和每次测量都保存在各实验记录中。作为顺序敏感性补充，在 pbmc3k 切片上对 singscore、GSVA z-score 和 AUCell 各做 5 对新进程，并用种子 21 随机化“先 Fast / 先官方”的顺序。这一组单独报告，不替换主对照。

In these comparisons the BLAS, OpenMP and algorithm thread limits were set to 1. Performance is the median of three measurements. The official main comparison ran on Linux 5.15.0-113-generic and an AMD EPYC 7543 (16 logical CPUs), with MemTotal 96,806,260 kB. The R and Python versions were 4.5.3 and 3.12. The main official package versions were singscore 1.30, GSVA 2.4.4, AUCell 1.32, NMF 0.28 and CellOracle 0.18.0. Cross-method sharing and the second and third optimization rounds were measured on macOS arm64 and are reported separately from the official main comparison. The third-round environment was Python 3.12.14, NumPy 2.5.3, SciPy 1.18.1 and OpenBLAS 0.3.34. CellOracle also used pandas 3.0.6 and scikit-learn 1.9.1. Environments and every measurement are stored with the experiment records. As an order-sensitivity supplement, singscore, GSVA z-score and AUCell were each run as five fresh process pairs on the pbmc3k slice, with the Fast-first or official-first order randomised under seed 21. That group is reported on its own and does not replace the main comparison.

时间比是同一比较单元的基线中位核时间除以优化后的中位核时间。主对照的峰值常驻内存（RSS）用 `/usr/bin/time -v` 采集整个子进程的生命周期。共享实验的 Python RSS 在计算结束、结果序列化之前读取，包含解释器、依赖、输入和结果数组。Linux 的 KiB 除以 1,024，macOS 的字节除以 $2^{20}$，统一记为 MiB。表 7 为了和源表核对，仍用源表的十进制 GB。

The time ratio is the baseline median kernel time of one comparison unit divided by the optimized median kernel time. Peak resident set size (RSS) in the main comparison is collected over the whole subprocess with `/usr/bin/time -v`. In the sharing experiments, Python RSS is read after the computation and before the results are serialized. It includes the interpreter, dependencies, inputs and result arrays. Linux KiB is divided by 1,024 and macOS bytes by $2^{20}$, and both are reported in MiB. Table 7 keeps the decimal GB of its source table so the two can be checked against each other.

智能体调用实验比较逐方法 Fast 调用、共享 Fast 调用和官方 R 实现的顺序调用，以插桩计数核对共享是否实际发生，并分别记录评分核时间与进程墙钟（表 10、表 11）。本文未提供用于生成分析计划的模型版本、请求全文、技能原文和生成的计划，因此现有记录只能验证共享调用的执行效果，不能独立验证智能体是否自行发现共享机会。

The agent-call experiment compares per-method Fast calls, shared Fast calls and sequential calls to the official R implementations. Instrumented counts check whether sharing occurs, and scoring kernel time and process wall time are reported separately (Tables 10 and 11). The model version used to generate the analysis plans, the full request text, the skill text and the generated plans are not provided. The available records therefore verify the execution of shared calls but do not independently establish whether the agent identified the sharing opportunities.

### 输出一致性与规模测试 / Output agreement and scaling tests

官方主对照的一般逐元素标准是最大绝对误差小于 $10^{-6}$。CellOracle 的全部统计量另外使用该包测试中的 $2\times10^{-4}$ 绝对容差。PLAGE 在比较前对齐符号。AUCell 使用同一次预先生成的 R 排名，计时不含排名生成。AddModuleScore 使用 Seurat 以 `nbin=24`、`ctrl=50` 生成的同一组对照基因。这样核对的是相同随机输入下的评分计算。Brunet 的计时包括各自的初始化和 2,000 步更新。数值核对另用一份共享的 R 初值。GENIE3 和 NicheNet 多配体森林比较的是重要性排序的相关性，不要求逐元素相同。相关计算前，官方的转录因子×靶基因矩阵与改写的靶基因×转录因子矩阵先转置对齐。GENIE3 使用 1,000 棵树。GRNBoost2 使用学习率 0.01、子样本比例 0.9、特征比例 0.1、树深 3、最多 5,000 轮和 25 轮早停窗口。早停评价量的差异另行分析。

The usual element-wise criterion in the official main comparison is a maximum absolute error below $10^{-6}$. All CellOracle statistics also use the $2\times10^{-4}$ absolute tolerance from that package's tests. Signs are aligned before PLAGE is compared. AUCell uses one pre-generated R ranking, and the timing excludes ranking generation. AddModuleScore uses the same control genes generated by Seurat with `nbin=24` and `ctrl=50`. This checks the scoring computation under the same random inputs. The Brunet timing includes each side's own initialisation and 2,000 updates. The numerical check uses a shared R initial value. GENIE3 and the NicheNet multi-ligand forest are compared by the correlation of importance ranks, not element by element. Before that correlation, the official transcription-factor by target-gene matrix and the rewritten target-gene by transcription-factor matrix are aligned by transposition. GENIE3 uses 1,000 trees. GRNBoost2 uses a learning rate of 0.01, a subsample fraction of 0.9, a feature fraction of 0.1, a tree depth of 3, at most 5,000 rounds and a 25-round early-stopping window. The difference in the early-stopping quantity is analysed separately.

共享实验逐项检查输出、基因与细胞身份、随机抽样及实际调用次数。第三轮 cisTarget 的绝对与相对容差均为 $10^{-12}$，CellOracle 系数与统计表分别为 $10^{-10}$、$10^{-8}$；各实验采用其预设判定标准。

The sharing experiments check outputs, gene and cell identities, random sampling and the actual number of calls item by item. In the third round, the absolute and relative tolerances for cisTarget are both $10^{-12}$, and those for the CellOracle coefficients and statistics tables are $10^{-10}$ and $10^{-8}$, respectively; each experiment uses its own pre-set criterion.

合成规模阶梯使用种子 21。每一档每侧保留一次或三次独立进程，取中位数。具体重复次数见逐档工作簿。官方侧超过 180 秒、非零退出或内存不足，记为删失。Fast 的核时间上限是 900 秒，完整进程墙钟上限是 1,020 秒。官方侧第一次删失后，不再启动更高档。Python 阶梯的计时包含算法包导入。官方侧在 `library` 之后计时。停止阈值和计时范围不同，所以各阶梯的完成情况只适用于本文的计时协议。CSOmap 阶梯包含对示例细胞的复制和微小扰动，按扩展后的输入报告。

The synthetic scale ladders use seed 21. Each rung keeps one or three independent processes per side and reports the median. The exact replicate count is in the per-rung workbook. On the official side, a run longer than 180 s, a non-zero exit or an out-of-memory stop is censored. The Fast limits are 900 s of kernel time and 1,020 s of wall-clock time for the full process. After the first official censoring, no higher rung is started. Python ladder timing includes importing the algorithm package. The official side is timed after `library`. Because the stopping thresholds and the timed intervals differ, whether a ladder finishes applies only to this timing protocol. The CSOmap ladder replicates the example cells and adds a small perturbation, and is reported on that extended input.

### 语言模型的使用 / Use of a large language model

稿件文字于 2026 年 10 月 9 日由 Grok 4.7 通过 Cursor 协助修改。该模型不是作者，也不满足署名条件。它没有参与研究设计、测量或数值计算。最终文本由作者负责。

The wording of this manuscript was revised on 9 October 2026 with Grok 4.7 through Cursor. The model is not an author and does not meet authorship criteria. It did not design the study, take the measurements or compute the reported numbers. The authors are responsible for the final text.

## 结果 / Results

本节按图 1 的两层来组织。时间与内存对比、算子消融和单包版本更新看的是方法内部的改写。跨方法共享看的是方法之间的复用。第二轮和第三轮分别在这两层上继续做。

This section follows the two levels in Figure 1. The time and memory comparison, the operator ablation and the single-package updates look at rewrites inside a method. Cross-method sharing looks at reuse between methods. The second and third rounds continue on each of these two levels.

### 时间与内存对比 / Runtime and memory comparisons

图 3 汇总各任务在全部数据集上的时间比和内存比。柱端是同一任务跨数据集的中位数。线段是该任务的最小值和最大值。只有一个数据集的任务不画线段，柱端就是该数据集的比值。横轴是对数坐标。竖线是 1 倍。右侧表示改写实现更短，或峰值内存更低。

Figure 3 summarises the time and memory ratios of each task across all datasets. The end of each bar is the median across datasets. The line segment is the minimum and the maximum. A task with one dataset has no line, and the end of the bar is that dataset's ratio. The horizontal axis is logarithmic. The vertical line is 1×. To the right, the rewrite is faster or uses less peak memory.

图 3 有两类结果不按“改写更快”来读。GRNBoost2 的早停评价量与官方版本不同，不计入该图。PAGODA2 的 `irlba` 路径计入该图，中位时间比为 0.26（0.24–0.28），官方更短。其余任务的核时间都短于官方版本。比值从 NicheNet `single=FALSE` 的 1.27 和 Brunet 的 3.63，到两个数据集上 AUCell 的 226 与 168、NicheNet `single=TRUE` 的 82.9，以及 CellOracle 完整 `Net` 的 61.2。AUCell 的这两个加速比不能用较高的可复用准备时间占比解释；补充图 S1 中该占比为 0。主对照的计时不含排名生成。核窗口的 70.70% 是 recovery AUC 公式内部的集合内排序。规模效应可以在同一矩阵上看见。把 PBMC 的集合从 Hallmark 换成 154 个 KEGG 集合后，官方中位时间从 2.725 秒增到 7.307 秒，改写实现只从 0.094 秒增到 0.101 秒，时间比从 29.0 升到 72.6。这一条的准备成本基本不随集合数增长。GRNBoost2 在 PBMC 80×40 上的时间比是 1.83。在 5,000 细胞的规模阶梯上是 0.0090（作者 3.8868 秒，改写 432.245 秒）。1.83 只描述前一个子集。

Figure 3 contains two results that are not read as “rewrite faster”. GRNBoost2 is left out because its early-stopping quantity differs from the official version. The PAGODA2 `irlba` path is included. Its median time ratio is 0.26 (0.24–0.28), so the official side is shorter. On every remaining task the kernel time is shorter than the official version. The ratios run from NicheNet with `single=FALSE` at 1.27 and Brunet at 3.63 to AUCell at 226 and 168 on the two datasets, NicheNet with `single=TRUE` at 82.9, and the full CellOracle `Net` at 61.2. The two AUCell speedups cannot be explained by a high proportion of reusable preparation time; this proportion is zero in Figure S1. The main-comparison timing excludes ranking generation. Of the kernel window, 70.70% is within-set sorting inside the recovery-AUC formula. The scale effect can be seen on one matrix. Replacing the Hallmark sets of the PBMC slice with 154 KEGG sets raises the official median from 2.725 s to 7.307 s. The rewrite moves only from 0.094 s to 0.101 s, and the ratio rises from 29.0 to 72.6. On this task the preparation cost barely grows with the number of sets. GRNBoost2 has a time ratio of 1.83 on PBMC 80×40 and 0.0090 on the 5,000-cell scale ladder (official 3.8868 s, rewrite 432.245 s). The value 1.83 describes only the first subset.

图 3B 只包含两侧都记录了峰值常驻内存（RSS）的任务。内存数值包含解释器。内存比和时间比并不重合。会物化整份中间数组的任务，内存比在 6.5–14.8（singscore 6.54、GSVA z-score 14.8、NicheNet 多配体森林 6.71）。本身不物化大数组的 CellOracle，两侧大约都是 1.00。内存上的收益来自不再保留中间数组。`single=TRUE` 的 NicheNet 没有成对峰值内存，所以只进入时间比。

Figure 3B includes only tasks for which both sides recorded peak resident set size (RSS). The memory figures include the interpreter. The memory ratios do not follow the time ratios. Tasks that materialise a whole intermediate array have memory ratios of 6.5–14.8 (singscore 6.54, GSVA z-score 14.8, NicheNet multi-ligand forest 6.71). CellOracle does not materialise a large array, and both sides are about 1.00. The memory gain comes from no longer keeping the intermediate arrays. NicheNet with `single=TRUE` has no paired peak memory, so it appears only in the time ratios.

主对照固定为先 Fast、后官方版本。另做一组随机运行顺序的敏感性实验：pbmc3k 切片，三个任务各 5 对新进程，顺序用种子 21 随机化。时间比为 36.25、63.88 和 168.71。自助 95% 置信区间的下界都远大于 1。在这三个任务的顺序敏感性实验中，改写实现更快的结论保持一致。按顺序分开看，官方臂在“先官方”和“先 Fast”的配对里都有更短的情形，方向不一致。没有出现先跑 Fast 就使官方系统性变慢的模式。散度主要来自官方臂。这一组与主对照有会话之间的偏移。主对照记录和图 3 保持不变。

The main comparison always ran Fast first and the official version second. A sensitivity experiment randomised the run order: the pbmc3k slice, five fresh process pairs for each of three tasks, with the order randomised under seed 21. The ratios are 36.25, 63.88 and 168.71. The lower bounds of the bootstrap 95% confidence intervals are all well above 1. The rewritten implementations remained faster in the run-order sensitivity analysis of these three tasks. Split by order, the official arm is shorter in some official-first pairs and in some Fast-first pairs. The direction is not consistent. There is no pattern in which running Fast first systematically slows the official arm. The spread comes mainly from the official arm. This group is offset from the main comparison across sessions. The main-comparison records and Figure 3 are unchanged.

另有几组对照单独报告，不并入图 3。线程上限 1、4 和 16 的比较只覆盖两个子集上的 singscore 与 GSVA z-score。改写实现的耗时基本不随线程上限变化。GSVA z-score 的官方时间随线程上限上升。CellChat 与 WGCNA 的早期合成墙钟把改写侧线程上限设为 16 [19,28]。两者的优势都随规模扩大而增加，输出与官方一致。CellChat 通讯概率的最大绝对差是 $1.67\times10^{-16}$。WGCNA 拓扑重叠矩阵的最大绝对误差是 0。在两个改写版本之间的另一次比较中，改用分块计数后，冷启动峰值内存减少 85.7%。

Several further groups are reported on their own and are not merged into Figure 3. The comparison at thread limits of 1, 4 and 16 covers singscore and GSVA z-score on two subsets only. The rewrite's time barely changes with the thread limit. The official GSVA z-score time rises with it. The earlier synthetic wall-clock runs for CellChat and WGCNA set the rewrite's thread limit to 16 [19,28]. In both, the advantage grows with scale, and the output matches the official side. The maximum absolute difference in CellChat communication probability is $1.67\times10^{-16}$. The maximum absolute error of the WGCNA topological overlap matrix is 0. In a separate comparison of two rewrite versions, switching to blocked counting cuts cold-start peak memory by 85.7%.

![图 3 / Figure 3. 单线程时间比与内存比 / Single-threaded time and memory ratios](figures/fig3_time_memory.png)

### 语言与运行时对照 / Language and runtime comparisons

主对照以 R 官方实现为基线、Python 改写实现为对照，比值里同时有语言和运行时的差异。同一 PBMC 切片（800 细胞 × 2,000 基因，Hallmark，线程上限 1）上另有一条纯 Python 转写（`naive-py`）。它不调用 Fast 的共享或复用，每个基因集各自重新排序或重新做标准化，并保留完整中间数组。它的输出与 Fast 逐元素相同（最大绝对差为 0）。官方 GSVA z-score 在集合循环之前做一次 `t(scale(t(X)))`。这条转写按集合重复标准化。

The main comparison uses the official R implementations as the baseline and the Python rewrites as the comparator, so the ratios mix language and runtime. On the same PBMC slice (800 cells × 2,000 genes, Hallmark, thread limit 1) there is also a pure-Python transcription (`naive-py`). It does not call the Fast sharing or reuse paths. Each gene set is re-sorted or re-standardised, and the full intermediate arrays are kept. Its output matches Fast element by element (maximum absolute difference 0). Official GSVA z-score standardises once, with `t(scale(t(X)))` before the set loop. The transcription re-standardises per set.

**表 3. 同语言时间比。** 官方与 Fast 的中位时间取自主对照，`naive-py` 为 3 个新进程的中位数。`R_naive` = 官方 R / `naive-py`，`R_algo` = `naive-py` / Fast，`R_total` = 官方 R / Fast。`R_naive` × `R_algo` = `R_total` 是这三个比值的定义，不是语言因素和算法因素已经被分开的证据。


| 任务 | 官方 R（秒） | naive-py（秒） | Fast（秒） | R_naive | R_algo | R_total | 乘积相对误差 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| singscore | 2.725 | 2.6940 | 0.0941 | 1.01 | 28.6 | 29.0 | $1.2\times10^{-16}$ |
| GSVA z-score | 0.959 | 0.2982 | 0.0213 | 3.22 | 14.0 | 45.0 | 0 |


**Table 3. Same-language time ratios.** The official and Fast median times come from the main comparison, and `naive-py` is the median of three fresh processes. `R_naive` = official R / `naive-py`, `R_algo` = `naive-py` / Fast and `R_total` = official R / Fast. The identity `R_naive` × `R_algo` = `R_total` is the definition of these three ratios. It is not evidence that language and algorithm have been separated.

| Task | Official R (s) | naive-py (s) | Fast (s) | R_naive | R_algo | R_total | Product relative error |
| --- | --- | --- | --- | --- | --- | --- | --- |
| singscore | 2.725 | 2.6940 | 0.0941 | 1.01 | 28.6 | 29.0 | $1.2\times10^{-16}$ |
| GSVA z-score | 0.959 | 0.2982 | 0.0213 | 3.22 | 14.0 | 45.0 | 0 |


singscore 的 `R_naive` 为 1.01，这次 Python 转写和官方 R 用时接近。相对这条转写，Fast 为 28.6 倍。这仍不是步骤不变的转写：`naive-py` 按集合重新排序或重新标准化。GSVA z-score 的差别更直接。官方实现在集合循环之前做一次 `t(scale(t(X)))`，转写按集合重复，Fast 为 0.0213 秒。因此表 3 不能把语言差异和算法差异拆开。AUCell 的官方臂读取预先生成的排名，226 与 168 是评分步骤的核时间比。

For singscore, `R_naive` is 1.01: this Python transcription and official R take similar time, and `R_algo` is 28.6. It is still not a transcription that keeps the steps unchanged: `naive-py` re-sorts or re-standardises per set. The GSVA z-score difference is more direct. The official implementation standardises once, with `t(scale(t(X)))` before the set loop, the transcription repeats that step per set, and Fast takes 0.0213 s. Table 3 therefore does not separate the language difference from the algorithm difference. The AUCell official arm reads a pre-generated ranking, and 226 and 168 are the kernel-time ratios of the scoring step.

### 算子使用与消融实验 / Optimization use and ablation experiments

图 4 标出各计算步骤用到的优化类型。填色表示采用，空白表示未用。四列依次是批量计算、按公式保留汇总量、流式与分块、中间结果复用。格子只表示是否采用，不表示时间或内存。

Figure 4 marks which optimisations each computational step uses. A filled cell means the optimisation is used. A blank cell means it is not. The four columns are batched computation, retaining only the summary quantities a formula reads, streaming and blocking, and reuse of intermediate results. A cell records use only. It does not encode time or memory.

![图 4 / Figure 4. 各计算步骤使用的四类优化 / The four optimization classes used by each computational step](figures/fig4_operator_occupancy.png)

图 5 按算法分栏。深色柱是启用相应优化的路径，同色浅柱是关闭该步之后的路径。消融比较的是 Fast 内部打开或关闭某一步。singscore 在 `share_ranks=False` 时为 3.095 秒，共享排序时为 0.094 秒。同一子式在多个对象上共用一次可以少做很多计算。NNDSVD 由三个秩各分解一次改为一次 Gram。步骤本身很便宜时，共享带来的差别很小。scTenifoldNet 的 2,000 基因结果为单次运行：secular 路径 13.5 秒，直接奇异值分解为 7,914 秒 [29,30]。这里比较的是两种特征值算法，等价性在 40 基因的小例上验证。

Figure 5 is divided by algorithm. Dark bars are the path with the optimisation on. Light bars of the same colour are the path with that step off. The ablations compare Fast with one step on or off. singscore takes 3.095 s with `share_ranks=False` and 0.094 s with the shared ranking. Reusing one subexpression across several objects removes repeated work. NNDSVD changes from one factorisation per rank to a single Gram. When the step is already cheap, sharing changes the time only a little. The 2,000-gene scTenifoldNet result is a single run: 13.5 s on the secular path and 7,914 s for direct singular value decomposition [29,30]. The comparison is between two eigenvalue algorithms, and equivalence was checked on a 40-gene example.

![图 5 / Figure 5. 算子消融的核时间 / Kernel time of the operator ablations](figures/fig5_ablation.png)

为了看时间实际花在哪里，本文对官方实现做了剖面（补充图 S1，明细见补充表 S1–S3）。在线程上限 1、800×2,000 的核窗口内，singscore、GSVA z-score 和 AUCell 的可复用准备占比分别是 96.97%、4.96% 和 0，中位数是 4.96%。三者的机制不同。singscore 的 95.45% 落在逐集合的离散度估计（`dispersionFun = mad`）上。官方评分公式不读取这个返回值。当前 Fast 仍计算 MAD，并返回 dispersion。GSVA z-score 的 95.04% 是集合循环之前的一次 `t(scale(t(X)))`。AUCell 的 70.70% 是 `.auc` 对集合内秩的排序，属于 recovery AUC 公式本身。随基因数增加，singscore 与 GSVA z-score 的可复用准备时间占比下降。通过重复原有细胞列将输入扩展到 $10^5$ 列后，这三个任务的可复用准备时间占比均未增加。这一组是插桩墙钟。剖面用来定位可以去掉的计算，收益大小随任务和规模变化。

To see where the time is spent, the official implementations were profiled (Figure S1; details in Tables S1–S3). Inside the kernel window at a thread limit of 1 on 800×2,000, the reusable-preparation share is 96.97% for singscore, 4.96% for GSVA z-score and 0 for AUCell. The median is 4.96%. The three mechanisms differ. For singscore, 95.45% falls on a per-set dispersion estimate (`dispersionFun = mad`). The official score formula does not read that return value. The current Fast code still computes the MAD and returns dispersion. Of the GSVA z-score time, 95.04% is one `t(scale(t(X)))` before the set loop. Of the AUCell window, 70.70% is `.auc` sorting ranks inside each set, which is the recovery-AUC formula itself. The reusable-preparation shares of singscore and GSVA z-score fall as the gene count increases. When the input is extended to $10^5$ columns by repeating the original cell columns, the reusable-preparation share does not increase for any of the three tasks. This group is instrumented wall clock. The profile locates computation that can be removed, and the size of the gain depends on the task and the scale.

![补充图 S1 / Figure S1. 官方实现核窗口的六类时间构成 / Composition of kernel-window time in the official implementations](figures/figS1_e3_profile.png)

**补充图 S1. 官方实现核窗口的六类时间构成。** 线程上限 1，800×2,000，Hallmark；柱为该次剖面样本的比例，六类之和为 100%，明细见补充表 S1–S3。Rprof 的实际采样间隔为 0.010 秒。

**Figure S1. Composition of kernel-window time in the official implementations.** Thread limit 1, 800×2,000, Hallmark; the bars are the share of that profile's samples and the six classes sum to 100%, with details in Tables S1–S3. The effective Rprof sampling interval was 0.010 s.

### 跨方法共享进一步减少排序与网络构建 / Cross-method sharing further reduces sorting and network construction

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

这一层的收益小于方法内部的改写。六项组合的核时间比为 1.10–1.53。10,000 基因排名组合的核时间从 0.66253 秒到 0.43337 秒（1.53）。同一记录的子进程墙钟中位数从 1.277 秒到 1.047 秒（1.22）。算上进程内的其余开销后，加速小于核时间比。峰值内存下降更多。该组合从 466.20 MiB 降到 249.41 MiB（46.5%），来自共享排序，以及按块生成并使用排名。

The gains at this level are smaller than the gains from rewriting inside a method. The six combinations have kernel-time ratios of 1.10–1.53. For the 10,000-gene ranking combination, kernel time goes from 0.66253 s to 0.43337 s (1.53). In the same record, the median subprocess wall clock goes from 1.277 s to 1.047 s (1.22). Once the other costs inside the process are included, the speed-up is smaller than the kernel-time ratio. Peak memory falls further. That combination drops from 466.20 MiB to 249.41 MiB (46.5%), from sharing the ranking and from building and using it in blocks.

输出一致性方面，排名组合的 ES/NES、统计组合中除 VAM 以外的全部评分、以及连接同一张图后的 315 项 VISION 一致性结果均逐元素相同（VAM 的最大绝对差为 $2.27\times10^{-13}$ 与 $4.55\times10^{-13}$）。

On output consistency, the ES/NES of the ranking combination, every statistic-combination score except VAM, and all 315 VISION consistency results after joining the same graph are element-wise identical (VAM's maximum absolute differences are $2.27\times10^{-13}$ and $4.55\times10^{-13}$).

### 重复查询的准备成本仍可继续减少 / Further reductions in preparation costs for repeated queries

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

这一轮的时间比为 0.93–7.48。收益集中在准备可以被去掉的路径上。同一先验下的 49 个观测响应集合从 1.31376 秒降到 0.17562 秒（7.48 倍）。scTenifoldNet 的分块 PCR 略慢（0.93 倍）。分块本身有开销，只有省下的中间数组足够大时才划算。时间缩短也不等于内存下降。CellOracle 的峰值 RSS 从 302.81 MiB 升到 308.88 MiB，时间比仍是 1.44。数值上，各工作负载的评分、系数和网络与旧版相同，或在各比较预先设定的数值容差内一致。CellOracle 系数和统计量的最大绝对差是 $1.53\times10^{-15}$ 与 $6.54\times10^{-13}$。CSOmap 亲和阶段的 R 累计分配量从 31.92 MiB 降到 10.22 MiB。这是过程中的累计分配量，不是峰值 RSS。

This round has time ratios of 0.93–7.48. The gains are on paths where the preparation can be removed. Under one prior, 49 observed response sets fall from 1.31376 s to 0.17562 s (7.48-fold). Blocked PCR in scTenifoldNet is slightly slower (0.93-fold). Blocking has its own cost, and it pays only when the intermediate array it avoids is large enough. A shorter time is not the same as lower memory. CellOracle peak RSS rises from 302.81 MiB to 308.88 MiB, while the time ratio remains 1.44. The scores, coefficients and networks match the earlier version exactly or agree within the prespecified numerical tolerance for each comparison. The maximum absolute differences for the CellOracle coefficients and statistics are $1.53\times10^{-15}$ and $6.54\times10^{-13}$. The cumulative R allocation of the CSOmap affinity stage falls from 31.92 MiB to 10.22 MiB. That is cumulative allocation during the process, not peak RSS.

### 真实排名库与跨批次共享扩展了优化范围 / A real ranking database and sharing across batches extend the optimization scope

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

第三轮的时间比为 1.00–1.76。收益仍集中在可以复用的准备上。cisTarget 对重叠集合成员的并集分块截断。实际参与截断的排名值从 44,088,759 降到 21,934,341。AUC 和 NES 的最大绝对差都是 0。CellOracle 在目标批次之间继续共享同一设计矩阵。Cholesky 分解从 39,600 次降到 22,000 次。scTenifoldNet 把 460 条先验边存成行、列和重复次数。单份先验数值数组从 32,000,000 字节降到 11,040 字节。输出逐元素相同。被替换的量本身不大时，时间收益会消失。完整单次 pcnet 的中位时间从 0.59536 秒到 0.59817 秒，比值记为 1.00。时间没有缩短。下降的是峰值内存，从 295.61 MiB 到 266.73 MiB。

The third round has time ratios of 1.00–1.76. The gains are still in preparation that can be reused. cisTarget truncates, in blocks, the union of members from overlapping sets. The ranking values that enter truncation fall from 44,088,759 to 21,934,341. The maximum absolute differences for AUC and NES are both 0. CellOracle continues to share one design matrix across target batches. Cholesky factorisations fall from 39,600 to 22,000. scTenifoldNet stores 460 prior edges as rows, columns and repeat counts. One prior array falls from 32,000,000 bytes to 11,040 bytes. The output is identical element by element. When the replaced quantity is already small, the time gain disappears. A complete single pcnet moves from a median of 0.59536 s to 0.59817 s, recorded as a ratio of 1.00. The time is not shorter. Peak memory falls, from 295.61 MiB to 266.73 MiB.

### 单包版本更新 / Updates to individual packages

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

四组里有三组收益明显，一组几乎没有。CellChat 在 2,000 基因和 10,000 基因两档分别汇总 35 个和 364 个基因，并保留全部配体–受体对。两档相对旧 Fast 的时间比是 14.44 和 435.71。单层树桩的核时间从 1.05377 秒降到 0.46674 秒。WGCNA 的时间几乎不变。收益只在峰值内存上，从 2.3949 GB 降到 2.1649 GB。这三组的输出与旧版相同，或在各比较预先设定的数值容差内一致。

Three of the four groups show a clear gain, and one shows almost none. At the 2,000-gene and 10,000-gene tiers, CellChat summarizes 35 and 364 genes, respectively, and keeps every ligand–receptor pair. The time ratios against the earlier Fast version are 14.44 and 435.71. Single-layer stump kernel time falls from 1.05377 s to 0.46674 s. WGCNA's time is almost unchanged. The gain is in peak memory, from 2.3949 GB to 2.1649 GB. The outputs of these three groups match the earlier version exactly or agree within the prespecified numerical tolerance for each comparison.

### 真实与扩展输入的误差分析 / Output differences on real and extended inputs

图 6A 是逐元素比较的最大绝对误差。空心圆表示误差为 0。全部 singscore 任务、两条 AUCell 记录，以及 CSOmap 在八个规模上的亲和力比较，最大绝对误差均为 0。把 PAGODA2 和 CellOracle 除外后，其余多数落在 $10^{-15}$ 到 $10^{-14}$（GSVA 各路径、AddModuleScore 和默认 VIPER），最大的两项是 VAM，为 $2.27\times10^{-13}$ 与 $5.68\times10^{-13}$。AddModuleScore 使用 Seurat 抽出的同一组对照基因 [7]。`viper()` 的参数和 DoRothEA 筛选见材料与方法 [13,38]。

Figure 6A is the maximum absolute error of the element-wise comparison. An open circle means the error is 0. The maximum absolute errors are zero for all singscore tasks, both AUCell records and the CSOmap affinity comparisons at eight scales. After PAGODA2 and CellOracle are set aside, most of the rest lie between $10^{-15}$ and $10^{-14}$ (the GSVA paths, AddModuleScore and default VIPER), and the two largest are VAM, at $2.27\times10^{-13}$ and $5.68\times10^{-13}$. AddModuleScore uses the same control genes drawn by Seurat [7]. The `viper()` parameters and the DoRothEA filter are in the Methods [13,38].

同一量级附近还有 NicheNet `single=TRUE` 的四项评分指标 [35]、Brunet 在共用种子下 2,000 步后的重构矩阵 [18]，以及 NNDSVD 一次分解相对三次分解 [29]。PAGODA2 不在这一档。Gram 路径相对官方 `irlba` 为 $1.41\times10^{-9}$ 与 $9.04\times10^{-9}$。双方都调用 `irlba` 的路径为 $8.70\times10^{-9}$ 与 $2.05\times10^{-8}$ [25]。两条都是特征值估计量之间的差，不是同一次求值内部的舍入。图 3 的 Brunet 时间比对应完整调用。图 6 的误差对应共享初值下的更新公式。

The same neighbourhood includes the four NicheNet `single=TRUE` scores [35], the Brunet matrix reconstructed after 2,000 steps under a shared seed [18], and one NNDSVD factorisation compared with three [29]. PAGODA2 is not in that band. The Gram path, relative to official `irlba`, is $1.41\times10^{-9}$ and $9.04\times10^{-9}$. The path on which both sides call `irlba` is $8.70\times10^{-9}$ and $2.05\times10^{-8}$ [25]. Both are differences between eigenvalue estimators, not rounding inside one evaluation. The Brunet time ratio in Figure 3 is the full call. The error in Figure 6 is the update formula under a shared initial value.

CellOracle 系数均值的最大绝对误差是 $2.38\times10^{-7}$。3,392 个共享统计量的最大绝对误差是 $9.94\times10^{-5}$，低于该包的测试容差 $2\times10^{-4}$ [17]。图中菱形是系数均值的最大绝对误差，圆点是全部共享统计量的最大绝对误差。

The maximum absolute error of the CellOracle coefficient means is $2.38\times10^{-7}$. The maximum absolute error over 3,392 shared statistics is $9.94\times10^{-5}$, below the package's test tolerance of $2\times10^{-4}$ [17]. In the figure, diamonds are the maximum absolute error of the coefficient means, and circles are the maximum absolute error of all shared statistics.

图 6B 为随机数不同时的排序相关：GENIE3 为 0.985（按靶基因平均 0.974），NicheNet 多配体森林为 0.646（前 20 个配体有 16 个重叠）[35]，GRNBoost2 为 0.618。这些数值需要与官方实现自身的跨种子波动比较才有意义。

Figure 6B shows the ranking correlations when the random numbers differ: 0.985 for GENIE3 (0.974 averaged per target gene), 0.646 for the NicheNet multi-ligand forest (16 of the top 20 ligands overlap) [35] and 0.618 for GRNBoost2. These values need to be read against the official implementation's own cross-seed variability.

为了给出波动参照，官方实现各用 5 个种子（21–25）运行，并两两比较，共 10 对（表 8）。同一随机种子重复运行的相关都是 1.0000，所以固定种子下的官方实现是确定的，差别不是同一种子的运行噪声。GENIE3 的改写相关 0.9847 低于这 10 对的最小值 0.9848。NicheNet 的 0.6464 低于最小值 0.6593。这 10 对只给出参照，不足以说明这两条改写相关落在种子波动之内。GRNBoost2 的 0.6182 落在官方区间内。两侧的早停评价量不同，所以它仍然不是同一估计量的更快求值。

For a variability reference, each official implementation was run with five seeds (21–25) and every pair was compared, 10 pairs in all (Table 8). Repeating the same seed gives a correlation of 1.0000 in every case, so the official implementation is deterministic at a fixed seed and the difference is not run-to-run noise at that seed. The GENIE3 rewrite correlation of 0.9847 is below the minimum of these 10 pairs, 0.9848. The NicheNet value of 0.6464 is below the minimum, 0.6593. These 10 pairs are only a reference. They do not show that the two rewrite correlations lie within the variation produced by the seed. GRNBoost2's 0.6182 falls inside the official range. The two sides use different early-stopping quantities, so this is still not a faster evaluation of the same estimator.

**表 8. 官方实现的跨种子相关与改写相关性。** 每方法用 5 个种子（21–25）两两比较（10 对）；“同种子重复”为同一随机种子运行两次的相关；“官方 vs 改写”为图 6B 的数值。


| 方法 | 官方跨种子 Spearman（最小/中位/最大） | 同种子重复 | 官方 vs 改写 | 判读 |
| --- | --- | --- | --- | --- |
| GENIE3 | 0.9848 / 0.9856 / 0.9872 | 1.0000 | 0.9847 | 低于官方 10 对的最小值 |
| NicheNet 多配体森林 | 0.6593 / 0.6761 / 0.6884 | 1.0000 | 0.6464 | 低于官方最小值；top-20 重叠 16/20 落在官方 13–17 内 |
| GRNBoost2 | 0.5559 / 0.5924 / 0.6316 | 1.0000 | 0.6182 | 落在官方区间内，但仍属早停评价量不同的反例 |


**Table 8. Official cross-seed correlation and the rewrite correlation.** Each method was run with five seeds (21–25) and compared pairwise (10 pairs); "same-seed repeat" is the correlation between two runs at the same random seed, and "official vs rewrite" is the value in Figure 6B.

| Method | Official cross-seed Spearman (min/median/max) | Same-seed repeat | Official vs rewrite | Reading |
| --- | --- | --- | --- | --- |
| GENIE3 | 0.9848 / 0.9856 / 0.9872 | 1.0000 | 0.9847 | below the minimum of the 10 official pairs |
| NicheNet multi-ligand forest | 0.6593 / 0.6761 / 0.6884 | 1.0000 | 0.6464 | below the official minimum; top-20 overlap 16/20 lies inside the official 13–17 |
| GRNBoost2 | 0.5559 / 0.5924 / 0.6316 | 1.0000 | 0.6182 | inside the official range, but still a counterexample because the early-stopping criterion differs |


数值容差会不会改变下游判断，用已保存的官方输出和 Fast 输出直接检验。在 CellOracle 的 157 个目标上，按目标聚合的调控子排序 Spearman，以及 top-50 和 top-100 集合的 Jaccard 指数，都是 1.000000。按该包默认阈值，显著边是 474 对 474。没有任何目标发生显著性翻转（0/157）。GSVA z-score 和 AUCell 的逐细胞相关是 1.000000 和 1.0。Leiden 聚类标签的调整兰德指数是 1.0。$2\times10^{-4}$ 的容差和实测的 $10^{-5}$ 量级误差，都没有改变这些下游结果。

Whether the numerical tolerance changes a downstream decision was checked on the stored official and Fast outputs. On the 157 CellOracle targets, the per-target Spearman correlation of the aggregated regulator ranking, and the Jaccard index of the top-50 and top-100 sets, are all 1.000000. At the package's default threshold there are 474 significant edges on each side. No target flips significance (0/157). The per-cell correlations for GSVA z-score and AUCell are 1.000000 and 1.0. The adjusted Rand index of the Leiden labels is 1.0. Neither the $2\times10^{-4}$ tolerance nor the observed errors around $10^{-5}$ changed these downstream results.

其余为短基准或小例，两侧差异都在 $10^{-13}$ 量级或为 0：scTenifoldNet 在 40 个基因上取下限后的 Z 分数 [29]、scTenifoldKnk 只返回分数时的调控分数 [30]、cisTarget 在五个 motif 测试库上的恢复曲线 AUC [14]，以及 GSE131907 固定图上与原版 C++ 的排名加 Geary 计算（最大差 $6.33\times10^{-15}$）[15]。

The remaining comparisons are short benchmarks or small examples, all with differences at the $10^{-13}$ level or 0: scTenifoldNet's floored Z-scores on 40 genes [29], scTenifoldKnk's regulatory scores when only scores are returned [30], cisTarget's recovery-curve AUC on a five-motif test library [14], and ranking plus Geary computation against the original C++ on the fixed GSE131907 graph (maximum difference $6.33\times10^{-15}$) [15].

![图 6 / Figure 6. 已测输入上的输出差 / Output differences on the measured inputs](figures/fig6_error.png)

### 规模扩展测试 / Scaling tests

图 7 画出线程上限为 1 时，核时间随细胞数或基因数上升的阶梯。横轴名称标在各面板下方。纵轴是核时间的对数。蓝圆点是改写实现，橙方点是官方版本。两侧都随规模增长。多数阶梯上，改写侧增长更慢。NicheNet `single=TRUE` 不是这样。跨机型中位从小到大是 140.2、85.0 和 49.2。表 9 的最大共同完成档是 31.2。比值随规模下降。取每条阶梯两侧都完成的最大一档，22 条里有 16 条改写更快。这 16 条的比值从 1.03 到 156，跨两个数量级。其余 6 条官方更快。高端是集合评分和 scTenifold 家族（AUCell 156，scTenifoldNet 71.6 倍，scTenifoldKnk 59.9 倍）。低端是两侧求值几乎相同的任务（Brunet 1.03，WGCNA 1.08）。

Figure 7 shows kernel time against cell count or gene count at a thread limit of 1. Axis names are under each panel. The vertical axis is the logarithm of kernel time. Blue circles are the rewrite. Orange squares are the official version. Both sides grow with scale. On most ladders the rewrite grows more slowly. NicheNet with `single=TRUE` does not. Its cross-machine medians are 140.2, 85.0 and 49.2 from small to large. Its largest paired rung in Table 9 is 31.2. The ratio falls as the scale grows. At the largest rung completed on both sides, the rewrite is faster on 16 of 22 ladders. The ratios on those 16 run from 1.03 to 156, two orders of magnitude. The other 6 are official-faster. The high end is set scoring and the scTenifold family (AUCell 156, scTenifoldNet 71.6-fold, scTenifoldKnk 59.9-fold). The low end is tasks whose two sides evaluate nearly the same quantity (Brunet 1.03, WGCNA 1.08).

这 22 条里，改写更快的有 16 条，官方更快的有 6 条。双侧二项检验给出 $p=0.0525$。去掉两条接近平手的阶梯（WGCNA 1.08、Brunet 1.03）后，余下 20 条里有 14 条改写更快，$p=0.1153$。这些阶梯共用同一台机器和同一套计时协议，彼此不独立。官方更快的 6 条不能用一条规律概括。其中 1 条是估计量变了，单独看。其余 5 条按比值是否从大于 1 穿到小于 1 来分。PAGODA2 的 `irlba` 路径和 NicheNet `single=FALSE` 在全部完成档上都是作者更快。GENIE3、CellChat 和 CellOracle 从大于 1 穿到小于 1。

- **估计量改变（1 条）：GRNBoost2。** 两侧不是同一个估计量，原因见误差分析。时间比不能写成树数比。在 PBMC 80×40 上，树数比是 0.14，同一子集的时间比是 1.83，改写仍然更快。1.83 只属于这个 80×40 子集。表 9 在 5,000 细胞上是 0.0090（作者 3.8868 秒，改写 432.245 秒）。
- **全程作者更快（2 条）。** 以下时间比都是官方核时间除以改写核时间。PAGODA2 的 `irlba` 路径七档都小于 1。两侧用的是同一个 `irlba`。改写侧的临时文件、R 子进程和读回是固定开销。差距随细胞数增长，但慢于作者时间，比值从下方靠近 1。NicheNet `single=FALSE` 是多配体森林，不是单配体评分。五档都小于 1。末两档是 0.48（6,000 基因）和 0.46（20,000 基因），改写用时约为官方的 2.1 倍。
- **穿过 1（3 条）。** GENIE3 的树数固定为 1,000。时间比在 700 细胞是 1.037，在 2,000 细胞是 0.755。穿过发生在这两档之间。2,000 细胞以后的更高档没有双侧完成记录。CellChat 在 3 万细胞仍是 3.30，大于 1；10 万细胞是 0.984。穿过发生在 3 万与 10 万细胞之间。$10^6$ 细胞的时间比是 0.581，改写用时为官方的 1.72 倍。CellOracle 在 1 万细胞仍是 1.97，大于 1；3 万细胞是 0.802。穿过发生在 1 万与 3 万细胞之间。$10^6$ 细胞的时间比是 0.289，改写用时为官方的 3.46 倍。从 30 万到 $10^6$ 细胞，改写用时增至 4.86 倍，官方增至 2.46 倍。

GENIE3、CellChat 和 CellOracle 在小档大于 1，到表 9 的最大共同完成档小于 1。同表里改写更快的 16 条，在该档仍大于 1。CellOracle 的这一穿过来自单机、线程上限 1 的记录。跨机型时，它的方向改变。CellChat 和 CellOracle 在穿过之后，改写侧的用时仍比官方涨得快。GRNBoost2 两侧的估计量不同，时间比在上面单独列出。

Across the 22 ladders, 16 are faster on the rewrite and 6 are faster on the official side. A two-sided binomial test gives $p=0.0525$. After the two near-ties are removed (WGCNA 1.08, Brunet 1.03), 14 of the remaining 20 are faster on the rewrite, with $p=0.1153$. These ladders share one machine and one timing protocol. They are not independent. The six official-faster ladders do not follow one rule. One of them changes the estimator and is kept separate. The other five are split by whether the ratio crosses from above 1 to below 1. The PAGODA2 `irlba` path and NicheNet with `single=FALSE` are official-faster at every completed rung. GENIE3, CellChat and CellOracle cross from above 1 to below 1.

- **Changed estimator (1): GRNBoost2.** The two sides are not the same estimator. The reason is in the error analysis. The time ratio is not a tree-count ratio. On PBMC 80×40 the tree ratio is 0.14, and the time ratio on the same subset is 1.83. The rewrite is still faster. The value 1.83 belongs only to that 80×40 subset. Table 9 gives 0.0090 at 5,000 cells (official 3.8868 s, rewrite 432.245 s).
- **Official-faster throughout (2).** Every ratio below is official kernel time divided by rewrite kernel time. The PAGODA2 `irlba` path is below 1 at all seven rungs. Both sides call the same `irlba`. The rewrite's temporary file, R subprocess and read-back are a fixed overhead. The gap grows with the cell count, but more slowly than the official time, so the ratio approaches 1 from below. NicheNet with `single=FALSE` is a multi-ligand forest, not single-ligand scoring. All five rungs are below 1. The last two are 0.48 (6,000 genes) and 0.46 (20,000 genes), so the rewrite takes about 2.1 times the official time.
- **Crossing 1 (3).** GENIE3 uses a fixed tree count of 1,000. The ratio is 1.037 at 700 cells and 0.755 at 2,000 cells. The crossing lies between those two rungs. No higher rung was completed on both sides. CellChat is still 3.30 at 30,000 cells, above 1, and 0.984 at 100,000 cells. The crossing lies between 30,000 and 100,000 cells. At $10^6$ cells the ratio is 0.581, and the rewrite takes 1.72 times the official time. CellOracle is still 1.97 at 10,000 cells, above 1, and 0.802 at 30,000 cells. The crossing lies between 10,000 and 30,000 cells. At $10^6$ cells the ratio is 0.289, and the rewrite takes 3.46 times the official time. From 300,000 to $10^6$ cells the rewrite's time grows by 4.86 times and the official time by 2.46 times.

GENIE3, CellChat and CellOracle are above 1 at the small rungs and below 1 at the largest paired rung in Table 9. The 16 rewritten-faster ladders in the same table are still above 1 at that rung. CellOracle's crossing comes from one machine at a thread limit of 1. Across machines its direction changes. After the crossing, CellChat and CellOracle still grow faster on the rewrite than on the official side. The two sides of GRNBoost2 use different estimators, and its time ratio is listed separately above.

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


官方版本停止之后，18 条阶梯的改写实现又完成了更大的一档。规模达到官方最后完成档的 2 至 333 倍。scTenifoldNet 和 scTenifoldKnk 的官方侧从 640 个基因起被删失，改写侧都完成到 5,120 个基因。这些更高的档是在官方侧已经碰到 180 秒上限、Fast 仍可以使用 900 秒上限时测的。速度比较用的是两侧都完成的同一档上的时间比。大部分改写在同等规模上更短。上面六条在该档以官方更快。逐档核时间见 `data/fig7_scale.xlsx`。

After the official implementations stop, the rewrites of 18 ladders complete one larger rung. That scale is 2 to 333 times the last scale the official side completed. Once the official side of scTenifoldNet and scTenifoldKnk is censored from 640 genes, the rewrite completes 5,120 genes in both cases. Those higher rungs were measured after the official side had already reached its 180 s limit, while Fast could still use a 900 s limit. The speed comparison is the time ratio on a rung that both sides completed. Most rewrites are shorter at the same scale. The six ladders above are faster on the official side at that rung. Kernel times for each rung are in `data/fig7_scale.xlsx`.

![图 7 / Figure 7. 各优化算法的规模阶梯 / Scaling ladders of the optimized algorithms](figures/fig7_scale.png)

图 8 按档给出 scTenifoldNet 和 scTenifoldKnk 各自 README 里的细胞×基因阶梯。（A）是 Net 的时间，（B）是 Knk 的时间，（C）是 Net 的内存。橙色方点是官方版本，蓝色圆点是本地 Fast 实现。八档都有两侧的数值。在 7500×5000 这一档，Net 从 36,960 秒降到 122.1 秒，Knk 从 36,927 秒降到 18.65 秒。

Figure 8 shows the cell-by-gene ladders from the scTenifoldNet and scTenifoldKnk READMEs, rung by rung. Panel A is Net time, panel B is Knk time, and panel C is Net memory. Orange squares are the official version. Blue circles are the local Fast implementation. All eight rungs have values on both sides. At 7500×5000, Net falls from 36,960 s to 122.1 s, and Knk falls from 36,927 s to 18.65 s.

![图 8 / Figure 8. scTenifold README 历史阶梯 / Historical ladders from the scTenifold READMEs](figures/fig8_tenifold_readme.png)

### 智能体规划下的评分核时间与进程墙钟 / Scoring kernel time and process wall time under agent planning

为了比较逐方法调用和共享入口，本文设计了一组案例（表 10、图 9、表 11）。输入沿用前面的自测肺腺癌切片（800 细胞 × 2,000 基因，种子 21）。线程上限为 1。各项耗时均取 3 次独立进程测量的中位数；表 11 的 A、B 采用新增测量，C 沿用已有官方运行记录。表 10 与图 9 是评分调用的核时间，不含模型推理、工具调度和数据准备。表 11 是同一请求的进程墙钟：`/usr/bin/time -v` 的 Elapsed，含解释器启动、包载入、读入矩阵与基因集、先验、评分和写回，不含模型推理和工具调度。请求只写出要计算的评分，不指定哪一次准备合并。三个条件如下。A 只提供逐方法的 Fast 接口，计划按方法分别调用。B 在同样的接口之外提供技能。技能写明哪些准备定义相同：AUCell、ssGSEA 与 aREA 共用一次表达排序，再各自恢复并列秩；基于均值与方差的评分共用一次均值、方差和标准化；多列得分接到同一张 VISION 图时共用该图。条件 B 执行的是 CellWorkflow 的共享入口。该条件的验证范围为共享入口的执行效果。C 按顺序执行作者的 R 实现。

To compare per-method calls with the shared entry, this study uses a set of cases (Table 10, Figure 9, Table 11). The input is the in-house LUAD slice described above (800 cells × 2,000 genes, seed 21). The thread limit is 1. Each runtime is the median of three independent process measurements. In Table 11, A and B use new measurements, whereas C reuses the existing official-run records. Table 10 and Figure 9 are kernel times of the scoring calls. They do not include model inference, tool dispatch or data preparation. Table 11 is the process wall clock of the same request: the Elapsed time from `/usr/bin/time -v`, including interpreter start, package loading, reading the matrix and gene sets, the prior, scoring and writing, and excluding model inference and tool dispatch. A request names the scores to compute and does not say which preparation to merge. There are three conditions. In A, only the per-method Fast interfaces are available, and the plan calls each method separately. In B, the same interfaces are available together with a skill. The skill states which preparations share a definition: AUCell, ssGSEA and aREA share one expression ranking and then restore their own tie ranks; scores based on means and variances share one mean, variance and standardisation; scores joined to one VISION graph share that graph. Condition B executes the shared CellWorkflow entry points. Validation of this condition is limited to the execution of the shared entry points. In C, the authors' R implementations are run in sequence.

**表 10. 自测肺腺癌 800×2,000 切片上的评分核时间。** 核时间为 3 个新进程的中位数（秒），不含模型推理与工具调度；RSS 为进程峰值（MiB），含解释器；A 为逐方法独立调用，B 为使用共享计算的计划，C 为官方 R 包顺序调用；A/B 为核时间比。


| 请求 | 内容 | A | B | A/B | A RSS | B RSS | C | C RSS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| R1 | 基于均值与方差的评分：AMS、z-score、PLAGE、VAM | 0.1121 | 0.0963 | 1.16 | 95.80 | 91.53 | 2.483 | 1275.18 |
| R2 | 排名类评分：AUCell、ssGSEA、aREA | 0.4717 | 0.3070 | 1.54 | 241.32 | 229.80 | 7.966 | 1346.68 |
| R3 | 程序评分与 VISION 一致性 | 0.6285 | 0.3847 | 1.63 | 356.35 | 332.81 | 12.614 | 1727.98 |
| R4 | singscore、z-score、AUCell | 3.1694 | 0.3387 | 9.36 | 262.96 | 258.44 | 7.170 | 1246.35 |
| R5 | 均值与方差相关评分子集：z-score、PLAGE、AMS | 0.0956 | 0.1082 | 0.88 | 96.27 | 91.75 | 3.026 | 1294.08 |

**Table 10. Scoring kernel times on the in-house LUAD 800×2,000 slice.** Kernel times are medians over three fresh processes (s) and exclude model inference and tool dispatch; RSS is the process peak in MiB, including the interpreter; A denotes independent per-method calls, B the plan using shared computations and C sequential calls of the official R packages; A/B is the kernel-time ratio.

| Request | Content | A | B | A/B | A RSS | B RSS | C | C RSS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| R1 | Scores based on means and variances: AMS, z-score, PLAGE, VAM | 0.1121 | 0.0963 | 1.16 | 95.80 | 91.53 | 2.483 | 1275.18 |
| R2 | Rank-family scores: AUCell, ssGSEA, aREA | 0.4717 | 0.3070 | 1.54 | 241.32 | 229.80 | 7.966 | 1346.68 |
| R3 | Program scores and VISION consistency | 0.6285 | 0.3847 | 1.63 | 356.35 | 332.81 | 12.614 | 1727.98 |
| R4 | singscore, z-score, AUCell | 3.1694 | 0.3387 | 9.36 | 262.96 | 258.44 | 7.170 | 1246.35 |
| R5 | Subset of scores based on means and variances: z-score, PLAGE, AMS | 0.0956 | 0.1082 | 0.88 | 96.27 | 91.75 | 3.026 | 1294.08 |

插桩计数确认 B 组执行的调用合并了重复准备。各请求里重复的均值、方差、标准化和排序调用都被合并。A 和 B 用的是同一组底层接口。请求文本没有写明合并哪一步。插桩核对的是合并是否发生。除 VAM 外，A 和 B 的得分逐元素相同；VAM 的最大绝对差为 $1.14\times10^{-13}$，在预设容差内一致。共享排名的三个请求的 A/B 核时间比分别为 1.54、1.63 和 9.36。只共享均值与方差相关准备的 R1 是 1.16 倍。R5 是 0.88 倍，插桩同样确认该请求已经共享。C 组是官方 R 的顺序调用，A/C 为 0.032–0.442。

Instrumented counts confirm that the calls executed in B merged the repeated preparation. Repeated calls to the mean, the variance, standardisation and sorting are merged in every request. A and B use the same underlying interfaces. The request text does not say which step to merge. The counts check whether merging occurred. The scores from A and B are identical element by element except for VAM, whose maximum absolute difference is $1.14\times10^{-13}$ and remains within the prespecified tolerance. The A-to-B kernel-time ratios for the three requests that share a ranking are 1.54, 1.63 and 9.36. R1, which shares only preparation related to means and variances, is 1.16 times. R5 is 0.88 times, and the instrumentation also confirms that this request was shared. C is the sequential call of the official R packages, and A/C is 0.032–0.442.

![图 9 / Figure 9. 智能体规划下的核时间与峰值内存 / Kernel time and peak memory under agent planning](figures/fig9_agent_e2e.png)

表 11 把同一五个请求的计时从评分核扩到整个工作进程。A 与 B 是新测的三次进程，C 沿用原来官方运行记录里的 Elapsed，没有重跑。五个请求的共享计划都短于逐方法调用，进程墙钟 A/B 为 1.06、1.14、1.42、3.50 和 1.34。R5 的核时间比是 0.88，进程墙钟比是 1.34，两侧方向不同。官方顺序进程的中位数为 14.51、17.57、29.64、20.33 和 15.28 秒，相对 A 为 38.18、14.40、11.36、5.38 和 32.51 倍。R3 的 A 与 B 在进程内建立近邻图，C 的图由驱动在 R 进程之前建好，所以 R3 的 C/A 不含这部分建图。

Table 11 extends the same five requests from the scoring kernel to the whole worker process. A and B are three new process measurements. C reuses the Elapsed time already stored with the official runs and was not repeated. The shared plan is shorter than the per-method calls on all five requests. The process-wall A/B ratios are 1.06, 1.14, 1.42, 3.50 and 1.34. R5 has a kernel-time ratio of 0.88 and a process-wall ratio of 1.34, so the two sides do not agree in direction. The official sequential-process medians are 14.51, 17.57, 29.64, 20.33 and 15.28 s, and the ratios to A are 38.18, 14.40, 11.36, 5.38 and 32.51. For R3, A and B build the neighbour graph inside the process, while C receives a graph built by the driver before the R process, so the R3 C/A ratio does not include that construction.

**表 11. 同一五个请求的进程墙钟。** 数值为 3 次独立进程测量的 Elapsed 中位数（秒）；A、B 采用新增测量，C 沿用已有官方运行记录。计时包含解释器启动、包载入、输入读取、评分和结果写出，不含此前的原始数据处理、模型推理和工具调度；A/B 与 C/A 由这些中位数相除；R3 的 C 不含近邻图构建。

| 请求 | A | B | C | A/B | C/A |
| --- | --- | --- | --- | --- | --- |
| R1 | 0.38 | 0.36 | 14.51 | 1.06 | 38.18 |
| R2 | 1.22 | 1.07 | 17.57 | 1.14 | 14.40 |
| R3 | 2.61 | 1.84 | 29.64 | 1.42 | 11.36 |
| R4 | 3.78 | 1.08 | 20.33 | 3.50 | 5.38 |
| R5 | 0.47 | 0.35 | 15.28 | 1.34 | 32.51 |

**Table 11. Process wall time of the same five requests.** Each entry is the median Elapsed time of three independent process measurements (s). A and B use new measurements; C reuses existing official-run records. Timing includes interpreter start, package loading, input reading, scoring and result writing, and excludes prior raw-data processing, model inference and tool dispatch. A/B and C/A are calculated from these medians. The R3 entry for C excludes neighbour-graph construction.

| Request | A | B | C | A/B | C/A |
| --- | --- | --- | --- | --- | --- |
| R1 | 0.38 | 0.36 | 14.51 | 1.06 | 38.18 |
| R2 | 1.22 | 1.07 | 17.57 | 1.14 | 14.40 |
| R3 | 2.61 | 1.84 | 29.64 | 1.42 | 11.36 |
| R4 | 3.78 | 1.08 | 20.33 | 3.50 | 5.38 |
| R5 | 0.47 | 0.35 | 15.28 | 1.34 | 32.51 |

### 跨机型复现 / Reproducibility across machine configurations

为了看方向是不是只在测量机上成立，测试包被分发到 14 种机型配置：i5-10300H、Intel 11 代、12 代与 14 代、Core Ultra 5 与 7、Core 5 220H、AMD Ryzen 7 7800X3D、一台 x86_64 Mac，以及一台 arm64 Mac（报告的型号是 arm，10 个物理核，16 GB，macOS 26.6.2）；内存 8–32 GB；物理核 4–16。共获得 303 条可用对照记录，另有 27 条未满足纳入条件；arm64 Mac 提供其中 30 条可用记录。此前各配置的小、中、大三档各测一次，arm64 Mac 同一档的重复测量则在两侧分别取中位数。可用记录未覆盖全部 14×10×3 个机型、算法与规模组合（补充表 S4）。Fast 使用该机的全部逻辑核。除 scTenifoldNet 和 scTenifoldKnk 外，官方臂的 `nCores` 为 1。这两条的两侧线程上限都等于该机的逻辑核数。本节报告的是这一配置下的方向。图 3 的线程上限是 1。两节的秒数不能放在一起比。

To see whether the direction holds only on the measurement machine, the test package was sent to 14 machine configurations: an i5-10300H, Intel 11th, 12th and 14th generation, Core Ultra 5 and 7, a Core 5 220H, an AMD Ryzen 7 7800X3D, one x86_64 Mac, and one arm64 Mac (the reported model is arm, 10 physical cores, 16 GB, macOS 26.6.2); 8–32 GB of memory; 4–16 physical cores. The evaluation yielded 303 usable paired records, with 27 further records excluded; the arm64 Mac contributed 30 of the usable records. Each small, medium and large tier was measured once on the earlier configurations, whereas repeated measurements on the arm64 Mac were summarized by the median for each implementation. Usable records did not cover all 14×10×3 combinations of machine configuration, algorithm and input size (Table S4). Fast uses every logical core of the machine. Except for scTenifoldNet and scTenifoldKnk, the official arm has `nCores` of 1. Those two set the thread cap on both sides to the machine's logical-core count. This section reports the direction under that configuration. The thread limit in Figure 3 is 1. The seconds in the two sections cannot be compared side by side.

三档的规模由测试包的 `sizes.json` 按算法给定，不是一套所有算法共用的档位。AUCell 是 100×200、800×1,000 和 2,000×2,000（细胞×基因）。GSVA 是 20×100、200×800 和 400×1,500。scTenifoldKnk 是 100×40、200×200 和 400×400。其余算法各有自己的档，补充表 S4 列出此前配置的实际规模与请求规模；arm64 Mac 的记录含档位标签，但未提供完整的原始维度记录。因此，该机器的实际输入维度尚未独立核验。本节按同一算法和记录中的同一档位比较快慢方向，不跨算法比较加速比。

The scale of each tier is set per algorithm by the test package's `sizes.json`. It is not one scale shared by every algorithm. AUCell uses 100×200, 800×1,000 and 2,000×2,000 (cells × genes). GSVA uses 20×100, 200×800 and 400×1,500. scTenifoldKnk uses 100×40, 200×200 and 400×400. Each other algorithm has its own tiers. Table S4 lists the actual and requested sizes for the earlier configurations. The arm64 Mac records include tier labels but not the complete original dimension records, so its actual input dimensions have not been independently verified. This section compares which implementation is faster for each algorithm at the same reported input tier, without comparing speedup ratios across algorithms.

方向表包含 10 个算法的 30 个算法与规模组合，其中 24 个组合在所有具有可用记录的机型上快慢方向一致。scTenifoldNet 的中档和大档在此前各机上数值未过。arm64 Mac 的这两档通过回传容差，时间比是 1,562 和 1,787，且只有这一台。中档和大档的其余算法里，除 CellOracle 外全部一致。NicheNet 在 10 台机上是 140.2、85.0 和 49.2 倍（小、中、大）。AUCell、Arboreto、GSVA、WGCNA 和 CellChat 在两档上都同向。scTenifoldKnk 的中档和大档两侧线程上限相同。12 台和 11 台机全部一致，中位分别是 168.2 倍和 683.8 倍，最高 1,678 倍，是全表最稳的一组。

The direction table covers 30 algorithm–size combinations across 10 algorithms. In 24 combinations, the same implementation is faster on every machine with a usable record. The medium and large tiers of scTenifoldNet failed the numerical check on the earlier machines. On the arm64 Mac, those two tiers passed the numerical check under the reported tolerance. The time ratios are 1,562 and 1,787, and this is the only such machine. At the medium and large tiers, every other algorithm agrees except CellOracle. On 10 machines, NicheNet is 140.2, 85.0 and 49.2 times (small, medium, large). AUCell, Arboreto, GSVA, WGCNA and CellChat keep one direction at both tiers. For scTenifoldKnk, the medium and large tiers use the same thread cap on both sides. All 12 and all 11 machines agree. The medians are 168.2 and 683.8 times, and the maximum is 1,678 times. This is the most stable group in the table.

图 10 把大档的方向按处理器拆开。14 台机器是 i5-10300H 一台、11 代四台、12 代 i7-1260P、14 代 i7-14650HX、Core Ultra 5 125H、两台 Core Ultra 7 155H、Core 5 220H、Ryzen 7 7800X3D、一台 x86_64 Mac，以及一台 arm64 Mac。格子只标方向。各算法的档位不同，倍数不在这张图里比较。大档除 CellOracle 外，有记录的格子都大于 1。两台 Mac 在这一档都没有落到 1 以下。x86_64 Mac 没有 NicheNet 的记录，也没有 CellChat 的大档。arm64 Mac 交回了这两项，时间比大于 1。时间比不随代数或逻辑核数单调变化。逻辑核数取各机回传记录。补充表 S4 里至少有 6 台机器的格子中，时间比与该机逻辑核数的 Spearman 相关有正有负。大档 Arboreto 为 −0.78（11 台），NicheNet 为 0.65（10 台）。

Figure 10 separates the large-tier direction by processor. The 14 machines are one i5-10300H, four 11th-generation machines, a 12th-generation i7-1260P, a 14th-generation i7-14650HX, a Core Ultra 5 125H, two Core Ultra 7 155H machines, a Core 5 220H, a Ryzen 7 7800X3D, one x86_64 Mac and one arm64 Mac. Each cell marks the direction only. The tiers differ by algorithm, and the figure does not compare folds across algorithms. At the large tier, every returned cell is above 1 except CellOracle. Neither Mac falls below 1 at this tier. The x86_64 Mac has no NicheNet record and no CellChat large tier. The arm64 Mac returned both, with a time ratio above 1. The time ratio does not vary monotonically with processor generation or logical-core count. Logical-core counts are those reported by each machine. Across the cells in Table S4 that have at least six machines, the Spearman correlation between the time ratio and that machine's logical-core count takes both signs. At the large tier it is −0.78 for Arboreto (11 machines) and 0.65 for NicheNet (10 machines).

scTenifoldKnk 两侧使用相同的逻辑核上限。大档 11 台都大于 1，范围是 489.67–1,678.39。最高点是 arm64 Mac，官方 366.974 秒，Fast 0.2186 秒。x86_64 Mac 的官方是 1,275.91 秒，Fast 是 1.0812 秒。小档有 3 台低于 1。NMF 大档在 x86_64 Mac 上仍大于 1，但是该档最小，为 4.79，Fast 是 6.0684 秒。arm64 Mac 的 Fast 是 0.0960 秒，时间比是 115.19。

Both arms of scTenifoldKnk use the same logical-core cap. All 11 machines at the large tier are above 1, over 489.67–1,678.39. The highest point is the arm64 Mac, at 366.974 s official and 0.2186 s Fast. On the x86_64 Mac the official time is 1,275.91 s and Fast is 1.0812 s. Three machines are below 1 at the small tier. The NMF large tier on the x86_64 Mac is still above 1, but it is the smallest in that tier, at 4.79, and Fast takes 6.0684 s. Fast on the arm64 Mac takes 0.0960 s, and the time ratio is 115.19.

![图 10 / Figure 10. 大档方向与 Fast 的相对用时 / Large-tier direction and relative Fast time](figures/fig10_cross_machine.png)

CellOracle 是唯一在中档和大档跨机型翻向的算法。10 台有数据的机器里，6 台三档都是作者更快，比值中位 0.60–0.83。4 台翻向。arm64 Mac 的小档是 0.88，中档和大档是 1.36 和 1.16。它的大档官方是 58.48 秒，Fast 是 50.50 秒，是该档最短的 Fast。其他发生快慢反转的配置中，部分官方实现的耗时明显高于其余机器。i5-10300H 的中档官方是 1050.8 秒，约为同档其他机器的 6–23 倍。最直接的一例是同一颗 Core Ultra 7 155H、同为 16 个物理核的两台机器。Windows 10 的中档和大档是 1.66 和 1.81，改写更快。Windows 11 是 0.44 和 0.42，作者更快。两侧用时都变了。中档官方是 185.904 秒对 73.065 秒，Fast 是 111.6614 秒对 165.6386 秒，相差 48.3%。大档官方是 204.6255 秒对 84.1936 秒，Fast 是 113.2615 秒对 200.1495 秒，相差 76.7%。因此，“规模扩展测试”一节里穿过 1 是单机、线程上限 1 下的观察。跨机型时，CellOracle 的方向随计算环境改变。

CellOracle is the only algorithm whose direction flips across machines at the medium and large tiers. Of the 10 machines with data, 6 have the official side faster at all three tiers, with a median ratio of 0.60–0.83. Four flip. On the arm64 Mac the small tier is 0.88, and the medium and large tiers are 1.36 and 1.16. Its large-tier official time is 58.48 s, and Fast is 50.50 s, the shortest Fast time at that tier. Among the other configurations with reversals, some official runtimes are markedly higher than on the remaining machines. On the i5-10300H, the official medium tier takes 1050.8 s, approximately 6–23 times the runtime on the other machines at the same tier. The most direct case is two machines with the same Core Ultra 7 155H and the same 16 physical cores. At the medium and large tiers, Windows 10 gives 1.66 and 1.81, with the rewrite faster. Windows 11 gives 0.44 and 0.42, with the official side faster. Both sides change. At the medium tier the official times are 185.904 s against 73.065 s, and Fast is 111.6614 s against 165.6386 s, a difference of 48.3%. At the large tier the official times are 204.6255 s against 84.1936 s, and Fast is 113.2615 s against 200.1495 s, a difference of 76.7%. The crossing of 1 in the scaling section is therefore an observation on one machine at a thread limit of 1. Across machines, the direction of CellOracle changes with the computing environment.

小档另有三处方向不稳。共同点是绝对时间与官方同量级。AUCell 在 11 台机中有 8 台改写更快、3 台作者更快。NMF 有 9 台比值可计，5 比 3，另 1 台恰为 1.00。scTenifoldKnk 在 12 台机中是 9 比 3。AUCell 的三条反向结果可能与首次运行开销有关；这一解释仍需冷启动与热启动的重复测量确认。i7-11800H（24 GB）和 x86_64 Mac 的 Fast 侧小档是 2.0384 秒和 1.7564 秒，arm64 Mac 是 0.5366 秒，同格其他机器是 0.0014–0.0037 秒。同一台机的中档和大档仍大于 1。AUCell 共有 33 个可计比值的格子，其余 30 个都不小于 1。

Three further cells are unstable at the small tier. Their absolute times are on the same order as the official side. For AUCell, 8 of 11 machines are faster on the rewrite and 3 are faster on the official side. For NMF, 9 machines have a defined ratio, 5 against 3, and 1 is exactly 1.00. For scTenifoldKnk, the split is 9 against 3 out of 12. The three AUCell reversals may be related to first-run overhead; repeated cold-start and warm-start measurements are needed to confirm this explanation. On the i7-11800H (24 GB) and the x86_64 Mac the Fast side of the small tier takes 2.0384 s and 1.7564 s, and on the arm64 Mac it takes 0.5366 s. The same cell on the other machines takes 0.0014–0.0037 s. The medium and large tiers of the same machines remain above 1. AUCell has 33 cells with a defined ratio. The other 30 are all at least 1.

共 27 条记录没有纳入：超时 10，数值未过 11，进程崩溃 3，无官方臂 1，以及官方秒为 0、无法定义比值的 2。全部回传记录中，34 条带有低于请求档的降档标记，其中 22 条纳入可用对照。其中，此前 30 条记录的降档由 1800 秒时间预算触发，并非内存上限；新增 arm64 Mac 的 4 条记录带有相同降档标记，但完整输入维度与触发日志未提供（补充表 S4）。

In total, 27 records are not included: 10 timeouts, 11 numerical failures, 3 process crashes, 1 record without an official result, and 2 whose official seconds are 0, so that no ratio can be defined. Across all returned records, 34 carry a label indicating a reduction from the requested tier; 22 of these are included in the usable comparisons. For the earlier 30 records, this reduction was triggered by an 1800 s time budget rather than a memory cap. Four arm64 Mac records carry the same reduced-tier labels, but complete input dimensions and trigger logs were not provided (Table S4).

Fast 的绝对秒数也随机型变化。图 10B 的每个点是该机 Fast 秒数除以同一算法大档的最短 Fast 秒数，1 是该算法最快的机器。图 10B 仅纳入至少有两台机器具有可用大档记录的 9 个算法，并按各算法的大档 Fast 耗时从短到长排名。scTenifoldNet 仅有 arm64 Mac 一条可用大档记录，不纳入跨机型排名。在这 9 个算法中，arm64 Mac 的 Fast 耗时均最短。其次是 Ryzen 7 7800X3D，它在 8 个算法上排第二；AUCell 的第二是 i7-11800H（24 GB）。这台 7800X3D 运行的是 Windows 11。在本次两台均使用 Core Ultra 7 155H、报告 16 个物理核的机器比较中，安装 Windows 11 的那台 Fast 耗时总体更长，大档中位名次为 9，Windows 10 配置为 7。中档里，这台 Windows 11 在 9 个算法中有 4 个 Fast 最慢。x86_64 Mac 在交回的大档里偏慢，中位名次是 10。官方侧也是这台 arm64 Mac 在 8 个算法上最短；scTenifoldKnk 的官方最短仍是 i7-14650HX。

The absolute Fast seconds also change with the machine. Each point in Figure 10B is that machine's Fast seconds divided by the shortest Fast seconds of the same algorithm at the large tier. One is the fastest machine on that algorithm. Figure 10B includes only the nine algorithms with usable large-tier records from at least two machines, ranked within each algorithm by increasing Fast runtime. scTenifoldNet has only one usable large-tier record, from the arm64 Mac, and is excluded from the cross-machine ranking. Among these nine algorithms, Fast runtime is shortest on the arm64 Mac in every case. Next is the Ryzen 7 7800X3D, which is second on 8 algorithms. Second on AUCell is the i7-11800H (24 GB). This 7800X3D runs Windows 11. In this comparison of two machines with a Core Ultra 7 155H and 16 reported physical cores, the machine running Windows 11 generally has longer Fast runtimes: its large-tier median rank is 9, compared with 7 for the Windows 10 configuration. At the medium tier, this Windows 11 machine has the slowest Fast time on 4 of 9 algorithms. The x86_64 Mac is toward the slow end of the large tiers it returned, with a median rank of 10. On the official side the arm64 Mac is also the shortest on 8 algorithms. The shortest official scTenifoldKnk time is still the i7-14650HX.

## 讨论 / Discussion

集合评分和 scTenifold 家族的时间，主要落在还会被再读一次的准备上 [29,30]。同一次排序、同一次网络构建或同一次张量去噪，要被许多基因集或许多次虚拟敲除读取。这一步只做一次，后面的评分和敲除就读取已经得到的结果，所以倍数随读取次数增加，而不是随内层循环里的一个常数因子增加。这条模式在官方实现已经把该步做成一次时就停止。图 3 里 PAGODA2 的 irlba 路径官方更短 [25]。规模阶梯的最大共同完成档上，22 条里有 6 条官方更快，其中一条还改变了早停评价量 [27]。

The time in set scoring and the scTenifold family falls mainly on preparation that will be read again [29,30]. One ranking, one network construction or one tensor denoising is read by many gene sets or by many virtual knockouts. That step is done once, and the later scores and knockouts read the result, so the fold grows with the number of readers rather than with a constant factor inside the inner loop. The pattern stops where the official implementation has already made that step a single evaluation. In Figure 3 the PAGODA2 irlba path is shorter on the official side [25]. At the largest rung completed on both sides of the scale ladders, 6 of 22 are official-faster, and one of those also changes the early-stopping quantity [27].

四类优化各自保住的是原来的估计量，改变的是公式不再读取的那种组织方式。每一类都先固定目标公式、输入顺序、参数和随机过程，再核对输出。

The four optimizations each keep the original estimator. What changes is an organisation the formula will not read again. For each class, the target formula, the input order, the parameters and the random process are fixed first, and the output is then checked.

批量计算成立的条件是对象之间的运算相同。逐对象循环里的同一种乘法或分解，可以收成一次矩阵乘或一次批量求解，每个对象读到的仍是自己那一块乘积 [16]。代数关系不变。浮点求和的次序可以改变，所以改写后用数值比较核对，而不能只凭公式相同就视为逐位相同。预测变量、抽样下标或回归参数不同时，设计矩阵及其分解不能放进同一次批计算 [17]。

Batched computation holds when the operation is the same across objects. The same multiplication or factorisation inside a loop over objects can be gathered into one matrix product or one batched solve, and each object still reads its own block of that product [16]. The algebraic relation is unchanged. The order of floating-point summation can change, so the rewrite is checked by numerical comparison. Agreement of the formula alone does not make the results identical bit for bit. When the predictors, the sampling indices or the regression parameters differ, the design matrix and its factorisation cannot enter the same batched computation [17].

汇总量成立的条件是已发表输出只读取计数、和、平方和或方差。原理是把完整中间数组投影成这些量，而不是为样本另找一个充分统计量。Fisher 充分性要求：给定统计量后，样本的条件分布不再依赖参数。这里的汇总量不满足这一点，它们只服务该公式 [43]。Gray 等的数据立方用分组计数与合计支持后续聚合；树的分裂准则可以由节点类别计数计算，也可以由样本量、和与平方和计算 [44]。基因集评分的相关步骤读取列矩。整数计数可以逐块相加而保持原值。CellChat 已发表的 P 值读取的是超过观测概率的计数，因此该输出不必保存全部置换概率 [19]。浮点平方和会因次序和溢出改变，这时必须回到原来的求和次序。剖面可以指出公式不读的返回值，例如 singscore 逐集合的离散度估计（补充图 S1）。指出它不被读取，并不等于当前实现已经把它去掉。当前 Fast 仍计算 MAD，并返回 dispersion。PLAGE 所报告的分数是第一主成分。PAGODA2 对照返回的是领先奇异值及其缩放量 $\sigma/\sqrt{n_{\mathrm{cells}}}$，不返回每个细胞的 PC1 得分，所以二者不能当成同一种分数 [25]。

A summary is valid when the published output reads only a count, a sum, a sum of squares or a variance. The principle is to project the full intermediate array onto those quantities, not to find another sufficient statistic for the sample. Fisher sufficiency requires that, given the statistic, the conditional distribution of the sample no longer depends on the parameter. The summaries here do not meet that requirement. They serve that formula alone [43]. The data cube of Gray et al. supports later aggregation with grouped counts and totals, and a tree split criterion can be computed from node class counts or from the sample size, the sum and the sum of squares [44]. The relevant step of gene-set scoring reads column moments. Integer counts can be added block by block and keep their original value. The published P-value of CellChat reads the count of permutations that exceed the observed probability, so that output does not need every permutation probability [19]. A floating-point sum of squares can change with order and with overflow, and the original summation order then has to be kept. A profile can locate a return value the formula does not read, such as the per-set dispersion estimate in singscore (Figure S1). Locating that unread value does not mean the current implementation has removed it. The current Fast code still computes the MAD and returns dispersion. The score reported by PLAGE is the first principal component. The PAGODA2 comparison returns the leading singular value and its scaling $\sigma/\sqrt{n_{\mathrm{cells}}}$. It does not return a PC1 score per cell, so the two cannot be treated as the same score [25].

分块成立的条件是同一次计算可以放进能够放下的块，再合并成原来的估计量 [20]。整数计数的合并是直接累加。浮点归约要检查舍入和极值。分块限制的是可释放的临时数组。输入、输出，以及公式必须整份读取的部分，仍占内存。CSOmap 若返回完整细胞亲和矩阵，输出空间仍随细胞数的平方增长 [21]。合并本身有开销。省下的中间数组不够大时，分块可以不缩短时间。时间缩短也不等于峰值内存下降，因为输出和解释器仍在。

Blocking holds when the same computation can be placed in blocks that fit and then merged back into the original estimator [20]. Integer counts merge by direct addition. Floating-point reductions have to be checked for rounding and for extremes. Blocking limits temporary arrays that can be released. The input, the output and any part the formula must read in full still occupy memory. If CSOmap returns the full cell-affinity matrix, the output still grows with the square of the cell count [21]. The merge has a cost of its own. When the intermediate array it avoids is not large enough, blocking need not shorten the time. A shorter time is also not a lower peak memory, because the output and the interpreter remain.

中间结果复用与消除公共子表达式相同：输入和参数相同的子式只算一次，后面的使用改为读取 [22]。共享对象在一次组合调用中显式传入。细胞集合、基因顺序、表达层或参数改变后，该对象失效，需要重新准备。复用的是定义相同的中间结果。各方法自己的并列秩处理和结果汇总仍留在读取之后。

Reuse of an intermediate result is the same principle as common-subexpression elimination: a subexpression with the same inputs and parameters is computed once, and later uses read that copy [22]. The shared object is passed explicitly in one combined call. If the cell set, the gene order, the expression layer or the parameters change, that object is no longer valid and is prepared again. What is reused is an intermediate result with the same definition. Each method's own tie handling and aggregation remain after that read.

共享的是定义相同的中间结果，不是同名的一次调用 [22]。AUCell、ssGSEA 与 aREA 可以共用一次表达排序，随机并列秩、整数平均秩和浮点平均秩仍各自派生。基于均值和方差的评分可以共用一次标准化，各方法自己的常数基因和对照抽样仍保留。cisTarget 保留完整 motif 轴与原基因背景 [14]。CellOracle 只在有序预测变量和抽样一致时共享分解 [17]。在 GSE131907 的 10,000 基因切片上，排名组合把完整排序由 2,400 次降至 800 次。核时间的加速比高于子进程墙钟的加速比，因为墙钟里还留着进程启动和各方法自己的汇总。比较的双方是同一 Fast 版本。接到固定图后，ES/NES 与 VISION 的一致性统计量逐元素相同 [15]。VAM 的数值差仍按结果中的误差标准单独记录。表达图、调控先验、配体先验和空间亲和各自保持原定义。

What is shared is an intermediate result with the same definition, not two calls that happen to have the same name [22]. AUCell, ssGSEA and aREA can share one expression ranking, while random tie ranks, integer average ranks and float average ranks are still derived separately. Scores based on means and variances can share one standardisation, and each method keeps its own constant-gene rule and control sampling. cisTarget keeps the full motif axis and the original gene background [14]. CellOracle shares a factorisation only when the ordered predictors and the sampling agree [17]. On the 10,000-gene slice of GSE131907, the ranking combination reduces full sorts from 2,400 to 800. The kernel-time speed-up is higher than the subprocess-wall-clock speed-up, because the wall clock still contains process start and each method's own aggregation. The two sides are the same Fast version. After the scores are joined to a fixed graph, the ES/NES values and the VISION consistency statistics are element-wise identical [15]. The numerical difference in VAM is still recorded on its own, under the error standard in the Results. The expression graph, the regulatory prior, the ligand prior and the spatial affinity each keep their original definition.

一个倍数只在它的基线、规模和线程配置里成立。表 9 是线程上限为 1 的核时间。图 8 是软件包 README 阶梯上的历史计时，多个敲除在对称化、方向和转置之前共享同一次网络构建 [30]。跨机型比较里，Fast 使用该机的全部逻辑核；除 scTenifoldNet 和 scTenifoldKnk 外，官方侧的线程上限为 1。这三组秒数不能并排比较。基因很少时，时间比可以靠近 1，下降的是峰值内存。CellOracle 在这组比较里方向不稳定：一部分机器上三个档都是官方更快，另一部分机器上方向改变。同一处理器、同样物理核数的两台机器，操作系统不同，官方侧和改写侧的用时都变了。时间比与逻辑核数的相关在不同算法上有正有负。倍数因此不是代数、机型代际或核数的单调性质。

A fold holds only inside its baseline, its scale and its thread configuration. Table 9 is kernel time at a thread limit of 1. Figure 8 is the historical timing on the package README ladder, where several knockouts share one network construction before symmetrisation, orientation and transposition [30]. In the cross-machine comparison, Fast uses every logical core of the machine. Except for scTenifoldNet and scTenifoldKnk, the official side has a thread limit of 1. The seconds from these three settings cannot be placed side by side. With very few genes the time ratio can sit near 1, and what falls is peak memory. CellOracle is unstable in direction within this comparison: on some machines the official side is faster at all three tiers, and on others the direction changes. On two machines with the same processor and the same physical-core count, a different operating system changes the time on both the official side and the rewrite. The correlation between the time ratio and the logical-core count takes both signs across algorithms. A fold is therefore not a monotone property of the algebra, the processor generation or the core count.

早停、袋外样本和求和顺序属于估计量。GRNBoost2 两侧使用同样长度的早停窗口，但官方侧平均的是相邻两轮在各自袋外样本上的损失差，改写侧平均的是当前树在自身袋外细胞上的均方误差下降 [27]。读取的序列已经不同，拟合的是另一个树集成。小子集上的时间比，和细胞数更高的阶梯上的时间比，不能互相代替。核对要同时看每轮样本、损失定义、更新顺序、停止判据、树数、停止轮次和输出排序。CellOracle 在流式汇总系数统计时遇到同类边界。常数系数和极大有限系数会因求和顺序或平方和溢出改变统计量。最终实现保留原均值次序，受影响的目标回到原来的统计路径 [17]。窗口长度相同，窗口内的评价量也要相同，时间上的缩短才是同一估计量的更快求值。

Early stopping, out-of-bag samples and summation order are part of the estimator. GRNBoost2 uses an early-stopping window of the same length on both sides, but the official side averages the loss difference of adjacent rounds on their own out-of-bag samples, and the rewrite averages the drop in mean squared error of the current tree on its own out-of-bag cells [27]. The sequence being read has changed, and the rewrite fits a different tree ensemble. The time ratio on a small subset and the time ratio on a ladder with more cells cannot stand in for each other. The check covers the samples in each round, the loss, the update order, the stopping rule, the tree count, the stopping round and the output ranking. CellOracle meets a boundary of the same kind when coefficient statistics are accumulated in a stream. Constant coefficients and very large finite coefficients can change the statistics through summation order or overflow in the sum of squares. The final implementation keeps the original order of the means and returns affected targets to the original statistics path [17]. The window length and the quantity inside the window both have to agree before a shorter time is a faster evaluation of the same estimator.

可检查的是共享入口是否执行，以及输出是否仍是原来的估计量。五个请求里，技能写明哪些准备定义相同，条件 B 执行共享入口，插桩显示重复的均值、方差、标准化和排序已被合并（表 10、表 11）。评分核时间与进程墙钟是两层计时。在只含均值与方差相关评分的请求上，两层的快慢方向可以不同，所以“更快”必须说明是哪一层。进程墙钟从已保存切片上的工作进程启动计到结果写出，不含模型推理、工具调度和此前的原始数据处理。稿件没有附上模型版本、请求全文、技能原文和生成的计划，因此现有记录核对的是共享调用的执行效果 [8,9,10]。后来的方法，无论由研究者还是由智能体写出，都按同一组条件检查：写明公式读取什么，只在输入、参数和统计定义兼容时把准备算一次，保留 Scanpy 或 Seurat 的调用，并要求输出一致 [5,7]。以权重定义的模型可以并列保留精确路径和快速路径 [45,46,47,48]。这里对应的对象是已发表的公式。图 3 在线程上限为 1 的测量机上取得，跨方法共享在另一台机器上分开报告。生物学解释仍由原方法和它的适用条件决定。

What can be checked is whether the shared entry ran, and whether the output is still the original estimator. On the five requests, the skill states which preparations share a definition, condition B executes the shared entry, and the instrumented counts show that the repeated mean, variance, standardisation and sort were merged (Tables 10 and 11). Scoring kernel time and process wall clock are two layers of timing. On the request that contains only scores based on means and variances, the two layers can point in opposite directions, so a claim of being faster has to name the layer. Process wall clock runs from worker-process start through result writing on a saved slice. It excludes model inference, tool dispatch and the raw-data processing that came before. The manuscript does not include the model version, the full request text, the skill text or the generated plans, so the available records check the execution of shared calls [8,9,10]. A method written later, by a researcher or by an agent, is checked by the same conditions: name what the formula reads, compute the preparation once only when the inputs, parameters and statistical definitions are compatible, keep the Scanpy or Seurat call, and require the output to agree [5,7]. A model defined by its weights can keep an exact path and a fast path side by side [45,46,47,48]. The object here is the published formula. Figure 3 was obtained on the measurement machine at a thread limit of 1, and cross-method sharing is reported separately on another machine. Biological interpretation stays with the original method and its conditions of use.

## 数据与代码可用性 / Data and code availability

代码、图件和工作簿见 [https://github.com/E1-Exploer/Fast-algorithms](https://github.com/E1-Exploer/Fast-algorithms)。下面按正文中图的出现顺序给出数据对象和获取途径。GSE131907 从 GEO 获取。自测肺腺癌在后续文章发表后提供。

The code, the figures and the workbooks are at [https://github.com/E1-Exploer/Fast-algorithms](https://github.com/E1-Exploer/Fast-algorithms). The entries below follow the order of the figures in the text and give the data object and where to obtain it. GSE131907 is available from GEO. The in-house lung adenocarcinoma dataset is released with a later article.

**图 1.** 数据对象是跨方法共享和四类优化位置的示意图，不含表达矩阵。图文件为 `manuscript/figures/fig1_workflow.png` 与 `manuscript/figures/fig1_workflow.pptx`。

**Figure 1.** The data object is the schematic of cross-method sharing and of where the four optimizations sit. It contains no expression matrix. The files are `manuscript/figures/fig1_workflow.png` and `manuscript/figures/fig1_workflow.pptx`.

**图 2.** 数据对象是四页算子图。图文件为 `manuscript/figures/fig2_operators.pptx`，同目录有 `fig2_operators.png` 与 `fig2_operators.pdf`。

**Figure 2.** The data object is the four-slide operator figure. The file is `manuscript/figures/fig2_operators.pptx`, with `fig2_operators.png` and `fig2_operators.pdf` in the same directory.

**图 3.** 数据对象是各任务的时间比和内存比。结果表为 `manuscript/data/fig3_time_memory.xlsx`，图文件为 `manuscript/figures/fig3_time_memory.png`。表达子集来自 10x Genomics 外周血单个核细胞 [31]、Kang 等的刺激后外周血单个核细胞 [32]、卵巢 CD4 T 细胞 `OV_scRNAseq_CD4.h5ad`（Zenodo 10.5281/zenodo.18520356）、GSE39582、GSE17536，以及自测肺腺癌。singscore 与 GSVA z-score 在线程上限 1、4 和 16 下的结果见 `manuscript/data/supplement_threads_singscore_gsva.xlsx`。

**Figure 3.** The data object is the time ratio and the memory ratio of each task. The workbook is `manuscript/data/fig3_time_memory.xlsx`, and the figure file is `manuscript/figures/fig3_time_memory.png`. The expression subsets come from 10x Genomics peripheral-blood mononuclear cells [31], the stimulated peripheral-blood mononuclear cells of Kang et al. [32], the ovarian CD4 T-cell file `OV_scRNAseq_CD4.h5ad` (Zenodo 10.5281/zenodo.18520356), GSE39582, GSE17536, and the in-house lung adenocarcinoma dataset. The singscore and GSVA z-score results at thread limits of 1, 4 and 16 are in `manuscript/data/supplement_threads_singscore_gsva.xlsx`.

**图 4.** 数据对象是各计算步骤使用的四类优化。结果表为 `manuscript/data/fig4_operator_occupancy.xlsx`，图文件为 `manuscript/figures/fig4_operator_occupancy.png`。

**Figure 4.** The data object is which of the four optimizations each computational step uses. The workbook is `manuscript/data/fig4_operator_occupancy.xlsx`, and the figure file is `manuscript/figures/fig4_operator_occupancy.png`.

**图 5.** 数据对象是消融的核时间。结果表为 `manuscript/data/fig5_ablation.xlsx`，图文件为 `manuscript/figures/fig5_ablation.png`。singscore 与 PAGODA2 使用 PBMC 800×2,000，该外周血矩阵见 [31]。

**Figure 5.** The data object is the kernel time of the ablations. The workbook is `manuscript/data/fig5_ablation.xlsx`, and the figure file is `manuscript/figures/fig5_ablation.png`. singscore and PAGODA2 use PBMC 800×2,000. That peripheral-blood matrix is [31].

**补充图 S1.** 数据对象是官方核窗口的六类时间构成。结果表为 `manuscript/data/figS1_e3_profile.xlsx`，图文件为 `manuscript/figures/figS1_e3_profile.png`。输入是线程上限 1、800×2,000、Hallmark 的剖面。

**Figure S1.** The data object is the six-class composition of official kernel-window time. The workbook is `manuscript/data/figS1_e3_profile.xlsx`, and the figure file is `manuscript/figures/figS1_e3_profile.png`. The input is the profile at a thread limit of 1 on 800×2,000 with Hallmark.

**图 6.** 数据对象是已测输入上的输出差。结果表为 `manuscript/data/fig6_error.xlsx`，图文件为 `manuscript/figures/fig6_error.png`。CSOmap 的 TPM 与配体–受体表见 [21]。

**Figure 6.** The data object is the output difference on the measured inputs. The workbook is `manuscript/data/fig6_error.xlsx`, and the figure file is `manuscript/figures/fig6_error.png`. The CSOmap TPM and ligand–receptor tables are those of [21].

**图 7.** 数据对象是合成规模阶梯的逐档核时间。结果表为 `manuscript/data/fig7_scale.xlsx`，图文件为 `manuscript/figures/fig7_scale.png`。阶梯使用种子 21 的合成输入。

**Figure 7.** The data object is the kernel time of each rung on the synthetic scaling ladders. The workbook is `manuscript/data/fig7_scale.xlsx`, and the figure file is `manuscript/figures/fig7_scale.png`. The ladders use synthetic input under seed 21.

**图 8.** 数据对象是 scTenifoldNet 与 scTenifoldKnk README 中的历史细胞×基因表。结果表为 `manuscript/data/fig8_tenifold_readme.xlsx`，图文件为 `manuscript/figures/fig8_tenifold_readme.png`。数值取自上述代码库中两包的 README。

**Figure 8.** The data object is the historical cell-by-gene table in the scTenifoldNet and scTenifoldKnk READMEs. The workbook is `manuscript/data/fig8_tenifold_readme.xlsx`, and the figure file is `manuscript/figures/fig8_tenifold_readme.png`. The numbers are taken from those two READMEs in the repository above.

**图 9.** 数据对象是自测肺腺癌 800×2,000 切片上的评分核时间与峰值内存，不含模型推理和工具调度。结果表为 `manuscript/data/fig9_agent_e2e.xlsx`，即表 10。图文件为 `manuscript/figures/fig9_agent_e2e.png`。该肺腺癌数据在后续文章发表后提供。

**Figure 9.** The data object is the scoring kernel time and peak memory on the in-house lung adenocarcinoma 800×2,000 slice. It excludes model inference and tool dispatch. The workbook is `manuscript/data/fig9_agent_e2e.xlsx`, which is Table 10. The figure file is `manuscript/figures/fig9_agent_e2e.png`. This lung adenocarcinoma dataset is released with a later article.

**表 11.** 数据对象是同一五个请求的进程墙钟。结果表为 `manuscript/data/table11_agent_process_wall.xlsx`。A 与 B 用 `/usr/bin/time -v` 新测，C 取原官方运行的 Elapsed。不含模型推理。R3 的 C 不含近邻图。

**Table 11.** The data object is the process wall clock of the same five requests. The workbook is `manuscript/data/table11_agent_process_wall.xlsx`. A and B were newly measured with `/usr/bin/time -v`. C is the Elapsed time of the original official runs. Model inference is excluded. The R3 entry for C excludes the neighbour graph.

**图 10.** 数据对象是补充表 S4 的大档方向，以及具有多机型可用记录的 9 个算法中，各机 Fast 耗时除以同一算法大档最短 Fast 耗时。结果表为 `manuscript/data/fig10_cross_machine.xlsx`，图文件为 `manuscript/figures/fig10_cross_machine.png`。数值取自 `manuscript/data/table_S4_cross_machine.xlsx`，没有新的测量。

**Figure 10.** The data object is the large-tier direction in Table S4 and, for the nine algorithms with usable records from multiple machines, each machine's Fast runtime divided by the shortest Fast runtime for that algorithm at the same tier. The workbook is `manuscript/data/fig10_cross_machine.xlsx`, and the figure file is `manuscript/figures/fig10_cross_machine.png`. The numbers are taken from `manuscript/data/table_S4_cross_machine.xlsx`. No new measurement was added.

表 4 至表 7 使用的 GSE131907 从 GEO 获取。补充表 S4 的结果表为 `manuscript/data/table_S4_cross_machine.xlsx`。

GSE131907, used in Tables 4 to 7, is available from GEO. The workbook for Table S4 is `manuscript/data/table_S4_cross_machine.xlsx`.

## 图注 / Figure legends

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

**图 6. 已测输入上的输出差。**（A）逐元素最大绝对误差，纵轴为对数，空心圆表示误差为 0，画在坐标下限；CellOracle 的圆点为全部共享统计量的最大绝对误差，菱形为系数均值的最大绝对误差。（B）Spearman 相关。

**Figure 6. Output differences on the measured inputs.** (A) Maximum absolute error per element, with a logarithmic vertical axis; open circles denote an error of 0 and are drawn at the lower limit of the axis, and for CellOracle the circles are the maximum absolute error of all shared statistics while the diamonds are the maximum absolute error of the coefficient means. (B) Spearman correlation.

**图 7. 各优化算法的规模阶梯。** 横轴名称标在各面板下方，纵轴为线程上限 1 的核时间（秒），对数坐标。蓝色圆点为改写实现，橙色方点为官方版本，叉号为删失；点是该档保留测量的中位数。

**Figure 7. Scaling ladders of the optimized algorithms.** The axis names are given below each panel and the vertical axis is kernel time in seconds at a thread limit of 1, on a logarithmic scale. Blue circles denote the rewritten implementation, orange squares the official version and crosses censored runs; each point is the median of the retained measurements for that rung.

**图 8. scTenifoldNet 与 scTenifoldKnk 的阶梯。** 数字取自两包 README 的历史细胞×基因表。（A）Net 时间；（B）Knk 时间；（C）Net 内存。橙色方点为官方版本，蓝色圆点为本地 Fast 实现；Knk 的 README 未给出成对内存。

**Figure 8. Ladders of scTenifoldNet and scTenifoldKnk.** The numbers are taken from the historical cell × gene tables in the READMEs of the two packages. (A) Net time; (B) Knk time; (C) Net memory. Orange squares denote the official version and blue circles the local Fast implementation; the Knk README does not give paired memory.

**图 9. 智能体规划下的核时间与峰值内存。** 左：五个请求的核时间中位数（秒）；右：对应的峰值 RSS 中位数（MiB，含解释器）。A 为逐方法独立调用，B 为使用共享计算的计划，每格为 3 个新进程的中位数。官方 R 实现（条件 C）的同一批请求见表 10，不并入此图。

**Figure 9. Kernel time and peak memory under agent planning.** Left: median kernel time (s) for the five requests; right: the corresponding median peak RSS (MiB, including the interpreter). A denotes independent per-method calls and B the plan using shared computations, and each cell is the median of three fresh processes. The official R implementation (condition C) on the same requests is given in Table 10 and is not merged into this figure.

**图 10. 大档的方向与 Fast 的相对用时。**（A）大档。蓝格表示时间比大于 1，橙格表示小于 1，灰格表示无可用配对结果，包括未回传、超时、崩溃或数值检查未通过等情况。格子只表示方向。行按处理器分组，末两行是 x86_64 Mac 和 arm64 Mac。浅色带是同一颗 Core Ultra 7 155H 的 Windows 10 与 Windows 11。scTenifoldNet 的大档只在 arm64 Mac 上通过。（B）仅纳入至少有两台机器具有可用大档记录的 9 个算法；scTenifoldNet 不参与跨机型排名。每个点是该机 Fast 耗时除以该算法最短的 Fast 耗时，纵线是 1，即该算法最快的机器。各算法的绝对秒数不在这个面板里互相比较。

**Figure 10. Large-tier direction and relative Fast time.** (A) Large tier. A blue cell is a time ratio above 1, an orange cell is below 1, and a gray cell indicates no usable paired result, including unreturned records, timeouts, crashes or failed numerical checks. The cell encodes direction only. Rows are grouped by processor, and the last two rows are the x86_64 Mac and the arm64 Mac. The tinted band is the same Core Ultra 7 155H under Windows 10 and Windows 11. The large tier of scTenifoldNet passes only on the arm64 Mac. (B) The nine algorithms with usable large-tier records from at least two machines; scTenifoldNet is excluded from the cross-machine ranking. Each point is that machine's Fast runtime divided by the shortest Fast runtime for that algorithm, and the vertical line at 1 is the fastest machine on that algorithm. Absolute seconds are not compared across algorithms in this panel.

## 参考文献 / References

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
49. Subramanian A, Tamayo P, Mootha VK, Mukherjee S, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. Proc Natl Acad Sci U S A. 2005;102:15545–15550. doi:10.1073/pnas.0506580102.
50. Barbie DA, Tamayo P, Boehm JS, Kim SY, Moody SE, Dunn IF, et al. Systematic RNA interference reveals that oncogenic KRAS-driven cancers require TBK1. Nature. 2009;462:108–112. doi:10.1038/nature08460.
51. Tomfohr J, Lu J, Kepler TB. Pathway level analysis of gene expression using singular value decomposition. BMC Bioinformatics. 2005;6:225. doi:10.1186/1471-2105-6-225.
52. Tirosh I, Izar B, Prakadan SM, et al. Dissecting the multicellular ecosystem of metastatic melanoma by single-cell RNA-seq. Science. 2016;352:189–196. doi:10.1126/science.aad0501.
53. Boutsidis C, Gallopoulos E. SVD based initialization: a head start for nonnegative matrix factorization. Pattern Recognition. 2008;41:1350–1362. doi:10.1016/j.patcog.2007.09.010.
54. Baglama J, Reichel L. Augmented implicitly restarted Lanczos bidiagonalization methods. SIAM J Sci Comput. 2005;27:19–42. doi:10.1137/04060593X.
55. Geary RC. The contiguity ratio and statistical mapping. The Incorporated Statistician. 1954;5(3):115. doi:10.2307/2986645.
