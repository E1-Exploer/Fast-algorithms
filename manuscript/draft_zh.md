# scLazy：只计算所读取的量——单细胞分析中的批量计算、分块执行与中间结果复用

**scLazy: computing only what is read — batching, blocking and reuse of intermediate results in single-cell analysis**

Yuen Zeng¹#, Ruiyan Liu¹#, Hongjie Xie², Zhangchi Feng³,⁴, Yangyifei Luo³, Yongli Hou¹\* and Lihua Chen¹\*

¹ Department of Immunology, School of Basic Medical Sciences, Air Force Medical University, Xi'an, China

² WSE Laboratory, Beihang University, Beijing, China

³ SpeedAI

⁴ Beihang University, Beijing, China

# These authors contributed equally.

\* Corresponding authors. Yongli Hou, hylyt222qb@fmmu.edu.cn; Lihua Chen, chenlh@fmmu.edu.cn. 169 Changle West Road, Xincheng District, Xi'an, Shaanxi 710032, China.

## 摘要 / Abstract

单细胞分析流程把基因集评分、调控活性估计和网络分析用在同一张表达矩阵上。已发表实现各自独立运行，定义相同的准备会按方法、按基因集各重算一次，公式从不读取的中间数组也被保留。测序深度和规模增加时，这些矩阵随之增大，开销因此随之增大，靠增加内存来应对正变得越来越贵。本文的目标是在原始实现内部去掉这两类开销，同时使每个已发表估计量保持不变。这里提出 scLazy，一种把单方法内部优化与跨方法共享结合起来的工作流。scLazy 按每个输出实际需要的量来组织求值，机制有四项：批量计算、只保留公式所读取的汇总量、流式与分块，以及中间结果复用。输入、参数和统计定义兼容时，scLazy 共享统计量、排序和网络准备，并保留各方法自己的并列秩处理与汇总规则。在 320 个基因上，scTenifoldNet 快 71.6 倍（150.4 秒降至 2.10 秒），scTenifoldKnk 快 59.9 倍（75.5 秒降至 1.26 秒）。在 7,500 个细胞 × 5,000 个基因上，Net 从 3.70×10^4 秒降至 122 秒，Knk 从 3.69×10^4 秒降至 18.7 秒；这两条把各包 README 阶梯中发表的时间与本地 Fast 测量合在一起。其余估计量不变的比较，加速为 1.3 倍至 226 倍。跨方法时，复用的单位是定义相同的中间结果。在五项请求的评价中，一份写明这些共享步骤的技能所配的计划执行了共享入口，并得到相同的分数。这不意味着重新解释生物学：共享的中间结果保持各估计量及其使用条件。

Single-cell analysis pipelines apply gene-set scoring, regulatory-activity estimation and network analysis to the same expression matrix. Because each published implementation runs independently, preparations that share a single definition are recomputed once per method and once per gene set, and intermediate arrays that the formula never reads are retained. As sequencing depth and scale increase, these matrices grow accordingly; cost therefore scales with them, and provisioning additional memory becomes an increasingly expensive remedy. Our aim is to eliminate both costs within the original implementations while leaving each published estimator unchanged. Here we present scLazy, a workflow that combines optimisation within each method with sharing across methods. scLazy organises evaluation around the quantities each output actually requires, through four mechanisms: batched computation, retention of only the summaries a formula reads, streaming and blocking, and reuse of intermediate results. When inputs, parameters and statistical definitions are compatible, scLazy shares statistics, rankings and network preparation while preserving method-specific tie handling and aggregation rules. At 320 genes, scTenifoldNet is 71.6-fold faster (150.4 s to 2.10 s) and scTenifoldKnk is 59.9-fold (75.5 s to 1.26 s). At 7,500 cells × 5,000 genes, Net falls from 3.70×10^4 s to 122 s and Knk from 3.69×10^4 s to 18.7 s; these two entries combine the times published in the packages' README ladders with local Fast measurements. For all other comparisons in which the estimator is unchanged, speed-ups range from 1.3-fold to 226-fold. Across methods the unit of reuse is an intermediate result with the same definition. In a five-request evaluation, a plan supplied with a skill that names those shared steps executed the shared entry points and produced identical scores. No biological re-interpretation is implied: the shared intermediates preserve the estimators and their conditions of use.

**关键词：** scLazy；单细胞转录组；基因集评分；批量计算；分块算法；中间结果复用

**Keywords:** scLazy; single-cell transcriptomics; gene-set scoring; batched computation; blocked algorithms; intermediate-result reuse

## 引言 / Introduction

单细胞分析通常在同一张表达矩阵上做基因集评分、调控活性估计和网络分析。单细胞 RNA 测序出现后的十年里，单次实验可测定的细胞数呈指数增长 [1]。到 2020 年，已发表的单细胞转录组研究超过 1,000 项，鉴定出的细胞类型数随所分析的细胞数增加 [2]。2025 年，CZ CELLxGENE Discover 报告社区贡献数据中的不重复细胞超过 9,300 万，并且还在增加 [3]。现有方法尚未完全解决可扩展性，实验规模仍会继续扩大 [4]。行业预测认为，DRAM 价格在一个季度内大约上涨 90–95%，整机平均价格随之上升 [39,40,41,42]。峰值常驻内存随所保留中间数组的大小而增大，因此限制可行问题规模的是内存配置，而不是算术量。

Single-cell analysis routinely applies gene-set scoring, regulatory-activity estimation and network analysis to the same expression matrix. In the decade after single-cell RNA sequencing appeared, the number of cells measurable in one experiment grew exponentially [1]. By 2020, more than 1,000 single-cell transcriptomic studies had been published, and the number of cell types identified increased with the number of cells analysed [2]. In 2025, CZ CELLxGENE Discover reported more than 93 million unique cells in community-contributed datasets, and that count is still growing [3]. Existing methods have not fully solved scalability, and experiment sizes will keep increasing [4]. Industry forecasts project DRAM prices rising by roughly 90–95% within a single quarter, with knock-on increases in average system prices [39,40,41,42]. Because peak resident memory scales with the size of the retained intermediate arrays, memory provisioning rather than arithmetic limits the feasible problem size.

在这些已发表实现内部，两类开销占主要部分。一类是定义相同、却按基因集或按方法重复的准备：同一细胞中的表达排序会被多个基因集再读一次，同一套基因均值和方差会被多个评分再算一次。另一类是公式只读取计数、和或方差，实现却保存整份中间数组。去掉任何一类开销，都必须使已发表估计量保持不变。

Within these published implementations, two costs dominate. One is preparation that has the same definition but is repeated per gene set or per method: the expression ranking in one cell is read again by several gene sets, and one set of gene means and variances is recomputed by several scores. The other is an implementation that stores a full intermediate array when the formula reads only a count, a sum or a variance. Removing either cost has to leave the published estimator unchanged.

被重复计算的量正是已发表公式所写明的那些量，后面的方法还会再读。AUCell、ssGSEA 和 aREA 可以共用一次表达排序，再各自恢复并列秩 [12,13,49,50]。AddModuleScore、GSVA 的 z-score 与 PLAGE，以及 VAM，可以共用一次均值、一次方差和一次标准化 [7,11,24,51,52]。多列得分接到同一张 VISION 图时，可以共用该图的权重与度 [15]。复用的单位是定义相同的中间结果。它可以在后续方法运行前算好，Scanpy 或 Seurat 的调用仍然保留 [5,7]。

The quantities that are recomputed are exactly those named in the published formulas, and later methods read them again. AUCell, ssGSEA and aREA can share one expression ranking and then restore their own tie ranks [12,13,49,50]. AddModuleScore, the GSVA z-score and PLAGE, and VAM can share one mean, one variance and one standardisation [7,11,24,51,52]. When several score columns are joined to one VISION graph, they can share that graph's weights and degrees [15]. The unit of reuse is an intermediate result with the same definition. It can be computed before the later methods run, and the Scanpy or Seurat call can stay [5,7].

这里比较的实现都没有使用这个单位：共享准备仍按基因集或按方法各算一次。线程级并行不在本文范围内；图 3 所报告的主对照把线程上限设为 1。改变早停评价量的改写对应的是另一个估计量，GRNBoost2 属于这一类 [27]。语言智能体已经用于编写并运行这些调用 [8,9,10]。一次只调用一个方法，准备仍会重做。本文能够核对的是：技能写明哪些步骤定义相同，条件 B 执行共享入口，插桩计数显示重复的均值、方差、标准化和排序被合并。计划者在没有这项技能时会不会自行发现这种共享，本文不作评价；这一界限写在“局限”中。

None of the implementations compared here exploits this unit: each recomputes the shared preparation once per gene set or per method. Thread-level parallelism lies outside the scope of this work; the main comparison reported in Figure 3 was run with a thread limit of 1. A rewrite that changes the early-stopping quantity fits a different estimator, and GRNBoost2 is in that class [27]. Language agents are already used to write and run these calls [8,9,10]. Calls issued one method at a time still repeat the preparation. What this paper can check is that the skill states which steps share a definition, that condition B executes the shared entry, and that instrumented counts show the repeated mean, variance, standardisation and sort were merged. Whether a planner would have found that sharing unaided is not evaluated here; this boundary is stated in the Limitations.

这里提出 scLazy。在单个方法内部，它用批量计算、只保留公式所读取的汇总量、流式与分块，以及中间结果复用来组织求值。这些优化随后进入跨方法的组合计算，形成可以共享中间结果的工作流。统计量、排序和网络准备只在输入、参数和统计定义兼容时共享，每个方法保留自己的并列秩处理和汇总规则。

Here we present scLazy. Inside one method, it organises evaluation by batched computation, retention of only the summaries a formula reads, streaming and blocking, and reuse of intermediate results. These optimisations then enter combined computation across methods, in a workflow that can share intermediate results. Statistics, rankings and network preparation are shared only when the inputs, parameters and statistical definitions are compatible, and each method keeps its own tie handling and aggregation rules.

在 320 个基因、线程上限为 1 时，scTenifoldNet 为 71.61 倍（150.353 秒降至 2.0997 秒），scTenifoldKnk 为 59.93 倍（75.4620 秒降至 1.2591 秒）[29,30]。在 7,500 个细胞 × 5,000 个基因上，Net 从 36,960 秒降至 122.1 秒，Knk 从 36,927 秒降至 18.65 秒。其余保持估计量不变、且改写更快的比较，核时间比为 1.27 倍至 226 倍。PAGODA2 的 `irlba` 路径包括在图 3 中；其中位时间比为 0.26，因此原始一侧更快 [25]。在规模阶梯两侧都完成的最大一档上，22 条中有 6 条是原始实现更快，其中 GRNBoost2 使用了不同的早停评价量 [27]。10,000 个基因上的跨方法共享把全量排序从 2,400 次减到 800 次。五项请求都执行了共享入口。评分核时间与进程墙钟时间是两层计时。后者从工作进程启动算到在已保存切片上写出结果，不含模型推理和工具调度。贡献在于这些已发表方法如何被求值，而不是一种新的生物学检测。

At 320 genes and a thread limit of 1, scTenifoldNet is 71.61-fold (150.353 s to 2.0997 s) and scTenifoldKnk is 59.93-fold (75.4620 s to 1.2591 s) [29,30]. At 7,500 cells × 5,000 genes, Net falls from 36,960 s to 122.1 s and Knk from 36,927 s to 18.65 s. Among the other comparisons that keep the estimator unchanged and on which the rewrite is faster, the kernel-time ratios run from 1.27-fold to 226-fold. The PAGODA2 `irlba` path is included in Figure 3; its median time ratio is 0.26, so the original side is faster [25]. At the largest rung completed on both sides of the scale ladders, 6 of 22 are original-faster, and GRNBoost2 among them uses a different early-stopping quantity [27]. Cross-method sharing at 10,000 genes reduces full sorts from 2,400 to 800. On the five requests, the shared entry was executed. Scoring kernel time and process wall time are two layers of timing. The latter runs from worker-process start to result writing on a saved slice, and excludes model inference and tool dispatch. The contribution is how these published methods are evaluated, not a new biological assay.

本文的贡献如下。

Our contributions are as follows.

- 把可以共享的中间结果分成四类，并给出每一类仍然成立的条件（表 1）。

- A classification of the intermediates that can be shared into four classes, together with the conditions under which each remains valid (Table 1).

- 22 项已发表评分与网络任务的 Fast 实现。每个估计量保持不变，并与原始实现逐元素核对（图 3、图 6 和图 7）。

- Fast implementations of 22 published scoring and network tasks that leave each estimator unchanged and are checked element by element against the original implementation (Figures 3, 6 and 7).

- 一层跨方法共享，其效果直接测量：在 10,000 基因切片上，进入全量排序的向量从 2,400 减到 800，峰值常驻内存降低 46.5%（表 4）。

- A cross-method sharing layer whose effect is measured directly: on the 10,000-gene slice it reduces the vectors entering a full sort from 2,400 to 800 and lowers peak resident memory by 46.5% (Table 4).

- 对智能体规划的五项请求评价。它把评分核时间与进程墙钟时间分开，并报告一项两层计时方向不一致的请求（表 10 和表 11）。

- A five-request evaluation of agent planning that separates scoring kernel time from process wall time, and that reports a request for which the two timing layers disagree in direction (Tables 10 and 11).

## 材料与方法 / Materials and methods

图 1 给出这些优化的结构。上层是跨方法共享层：一份准备好的结果只计算一次，供若干下游方法读取。下层是单个方法内部的四项求值优化。图 2 说明它们如何工作。

Figure 1 shows the structure of the optimisations. The upper band is the cross-method sharing layer: one prepared result is computed once and read by several downstream methods. The lower band is the four evaluation optimisations inside a single method. Figure 2 shows how they work.

### 名称与报告约定 / Nomenclature and reporting conventions

本文使用三个名称。**scLazy** 指整个工作流：方法内部的四项优化，加上跨方法共享中间结果的那一层。**Fast** 指单个方法的优化实现，也就是与原始包比较时间和内存的对象。**CellWorkflow** 指共享入口，它用一份准备好的中间结果同时评价若干 Fast 方法。在需要对照原始实现时，Fast 实现也称为改写，其输出称为改写输出。三者的代码都在数据与代码可用性一节所给的仓库中。

Three names are used throughout this paper. **scLazy** denotes the overall workflow: the four optimisations inside a method together with the layer that shares intermediates across methods. **Fast** denotes the optimised implementation of an individual method, and is the object whose time and memory are compared against the original package. **CellWorkflow** denotes the shared entry point that evaluates several Fast methods against one prepared intermediate. Where the contrast with the original implementation is the point, a Fast implementation is also called the rewrite, and its output the rewritten output. The code for all three is in the repository given in the data and code availability section.

Abbreviations used below are: AUC, area under the curve; ES and NES, enrichment score and normalised enrichment score; LUAD, lung adenocarcinoma; MAD, median absolute deviation; NNDSVD, nonnegative double singular value decomposition; PBMC, peripheral blood mononuclear cells; pcnet, principal-component network; RSS, peak resident set size; TPM, transcripts per million; UMI, unique molecular identifier. The **secular path** is the fast eigenvalue update implemented through the secular equation in scTenifoldNet, and the **Gram path** is the variant that forms the Gram matrix before decomposition; the two are distinguished wherever they are compared.

Three reporting conventions apply. First, numbers in the tables are reproduced from the measurement workbooks at the precision recorded there; every table entry is the median of three fresh processes, and the per-replicate records are in the workbooks listed in the data and code availability section. Numbers quoted in running text are rounded to three significant figures. No claim of dispersion is made unless the per-replicate values are stated. Second, **kernel time** is the interval stated for each experiment in Table 2 and **process wall time** is the elapsed time of the whole worker process; the two are never used interchangeably, and the layer being reported is named whenever a ratio is quoted. Third, a **fold** above 1 means that Fast is faster; a value below 1 is reported as the original implementation being faster by its reciprocal.

Figure 1. Overall structure of cross-method sharing and where the four optimisations act

### 四类计算优化 / Four classes of computational optimisation

The four classes change how a computation is organised and which intermediate results are kept. For each class, the target formula, input order, parameters and random process are fixed first, and the rewritten output is then checked.

**批量计算（A）。** 对象之间的运算相同时，批量计算成立。原始实现常在对象循环里重复同一种乘法或分解。这些步骤可以收成一次矩阵乘法或一次批量求解。每个对象读到的仍是自己那一块乘积，原来的代数关系不变 [16]。目的是去掉循环中的重复调用。预测变量、抽样下标或回归参数不同时，设计矩阵及其分解不能放进同一次批计算。CellOracle 的多个回归目标只在有序预测变量、抽样下标和回归参数一致时，才共用设计矩阵及其分解。Brunet 更新直接计算矩阵乘积，并用因子矩阵的行和与列和做归一化 [17,18]。浮点求和的次序可以改变，因此改写后用数值比较核对。公式层面的一致并不保证两次求值逐位相同。

**Batched computation (A).** Batched computation holds when the operation is the same across objects. The original implementations often repeat the same multiplication or factorisation inside a loop over objects. Those steps can be gathered into one matrix multiplication or one batched solve. Each object still reads its own block of that product, and the original algebraic relation is unchanged [16]. The aim is to remove the repeated calls inside the loop. When the predictors, the sampling indices or the regression parameters differ, the design matrix and its factorisation cannot enter the same batched computation. The regression targets in CellOracle share one design matrix and its factorisation only when the ordered predictors, the sampling indices and the regression parameters agree. The Brunet update computes the matrix product directly and normalises with the row and column sums of the factor matrices [17,18]. The order of floating-point summation can change, so the rewrite is checked by numerical comparison. Agreement at the level of the formula does not guarantee that the two evaluations produce bitwise identical results.

**只保留公式所读取的汇总量（B）。** 已发表输出只读取计数、和、平方和或方差时，汇总量成立。有些实现仍先构建并保存整份中间数组。原则是把该数组投影到这些量上，而不是为样本另找一个充分统计量。与 Fisher 充分性不同 [43]——后者要求给定统计量后样本的条件分布不再依赖参数——这里的汇总量不作这种主张：它们只对一条已发表公式是够用的。Gray 等人的数据立方用分组计数与合计支持后续汇总，树的分裂准则也可以由节点类别计数，或由样本量、和与平方和算出 [44]。基因集评分的相关步骤读取列矩。整数计数可以逐块相加并保持原值。CellChat 的置换检验读取有多少次置换超过观测概率，因此该输出不需要每一次置换概率 [19]。CellOracle 不返回抽样系数时，在计算过程中累加统计量。浮点平方和会随次序和溢出而改变，这时必须保持原来的求和次序。剖面可以定位公式并不读取的返回值，例如 singscore 中按集合的离散度估计（图 S1）。定位到这个未读值，并不表示当前实现已经把它去掉。当前 Fast 代码仍计算 MAD 并返回 dispersion。因此剖面度量的是核窗口中有多少时间落在公式不读取的准备上，而不是 Fast 代码去掉了多少这类准备。对 singscore，这两个量不同，运行时间与内存比较一节把它们分开。

**Retaining only the summary quantities a formula reads (B).** A summary is valid when the published output reads only a count, a sum, a sum of squares or a variance. Some implementations nevertheless build and store the full intermediate array first. The principle is to project that array onto those quantities, not to find another sufficient statistic for the sample. In contrast to Fisher sufficiency [43], which requires that the conditional distribution of the sample given the statistic no longer depend on the parameter, the summaries used here make no such claim: they are sufficient for one published formula only. The data cube of Gray et al. supports later aggregation with grouped counts and totals, and a tree split criterion can be computed from node class counts or from the sample size, the sum and the sum of squares [44]. The relevant step of gene-set scoring reads column moments. Integer counts can be added block by block and keep their original value. The CellChat permutation test reads how many permutations exceed the observed probability, so that output does not need every permutation probability [19]. When CellOracle does not return the sampled coefficients, it accumulates the statistics during the computation. A floating-point sum of squares can change with order and with overflow, and the original summation order then has to be kept. A profile can locate a return value the formula does not read, such as the per-set dispersion estimate in singscore (Figure S1). Locating that unread value does not mean the current implementation has removed it. The current Fast code still computes the MAD and returns dispersion. The profile therefore measures how much of the kernel window lies in preparation that the formula does not read; it does not measure how much of that preparation the Fast code removes. For singscore the two quantities differ, and Section runtime and memory comparisons separates them.

**流式与分块（C）。** 同一计算可以放进能够容纳的块中、再合并回原来的估计量时，分块成立 [20]。完整的中间结果可能放不进可用内存。可释放的临时数组留在当前块内。整数计数直接累加。浮点归约检查舍入和极值。分块限制的是可以释放的临时数组。输入、输出，以及公式必须整份读取的部分，仍然占用内存。若 CSOmap 返回完整的细胞亲和矩阵，输出仍随细胞数的平方增长 [21]。把各块结果合并回估计量也有开销，这部分抵消时间上的减少：当分块所避免的中间数组不够大时，分块完全可以不缩短时间。运行时间更短也不意味着峰值内存更低，因为输出数组和解释器在整个过程中都驻留。

**Streaming and blocking (C).** Blocking holds when the same computation can be placed in blocks that fit and then merged back into the original estimator [20]. A full intermediate result may not fit in the available memory. A releasable temporary array stays inside the current block. Integer counts are accumulated directly. Floating-point reductions are checked for rounding and extremes. Blocking limits temporary arrays that can be released. The input, the output and any part the formula must read in full still occupy memory. If CSOmap returns the full cell-affinity matrix, the output still grows with the square of the cell count [21]. Merging the per-block results back into the estimator also has a cost, and that cost partly offsets the reduction in time: when the intermediate array that blocking avoids is not large enough, blocking need not shorten the time at all. A shorter runtime also does not imply a lower peak memory, because the output array and the interpreter are resident throughout.

**中间结果复用（D）。** 复用中间结果与公共子表达式消除是同一原则：输入和参数相同的子表达式只计算一次，后面的使用读取这份副本 [22]。多个集合或多次调用可能在相同输入上重算排序、矩、分解或网络。共享对象在一次组合调用中显式传递。细胞集合、基因顺序、表达层或参数改变后，该对象不再有效，需要重新准备。所复用的是定义相同的中间结果。每个方法自己的并列秩处理和汇总留在这次读取之后。

**Reuse of intermediate results (D).** Reuse of an intermediate result is the same principle as common-subexpression elimination: a subexpression with the same inputs and parameters is computed once, and later uses read that copy [22]. Several sets or several calls may recompute a ranking, a moment, a factorisation or a network on the same inputs. Shared objects are passed explicitly in one combined call. If the cell set, gene order, expression layer or parameters change, that object is no longer valid and is prepared again. What is reused is an intermediate result with the same definition. Each method's own tie handling and aggregation remain after that read.

Figure 2. The four evaluation optimisations

**Table 1. Typical shared objects and the conditions for their use.**

| Shared object | Used by | Conditions that must be preserved |
| --- | --- | --- |
| Gene means, variances and standardised expression | AddModuleScore, VAM, GSVA z-score/PLAGE | Same cells, expression layer and gene order; each method keeps its own constant-gene and control-sampling rules |
| A single expression ranking | AUCell, ssGSEA, aREA | Same gene background; random tie ranks, integer average ranks and float average ranks are derived separately |
| Network construction and tensor-denoising results | scTenifoldNet and several scTenifoldKnk knockouts | Shared before their respective symmetrisation, orientation and transpose handling; parameters explicitly identical |
| Regression design matrix and Cholesky factorisation | CellOracle multi-target regression | Identical ordered predictors, sampling indices and regression parameters |
| Ranking and truncation preparation for fixed priors | Repeated queries within NicheNet and within cisTarget respectively | Each keeps its original gene background and prior meaning; the two priors are not interchangeable |
| Weights, degrees and sparse representation of a fixed graph | Consistency computation over several VISION score columns | Same cell order and graph weights; scores are ranked separately along the cell axis |

A single rewrite can involve several classes at once, for example sharing a ranking and consuming it in cell blocks.

### 实现范围与比较设计 / Implementation scope and comparison design

The gene-set scoring comparisons include singscore, AUCell, AddModuleScore, and the GSVA z-score, PLAGE and ssGSEA [7,11,12,23,24,49,50,51,52]. VAM is compared only on the diagonal squared distance, without Gamma fitting, CDF transformation or significance testing [24]. VIPER-Fast implements the aREA kernel. The original comparison is a `viper()` call on the filtered gene background (`method="none"`, `minsize=25`, `pleiotropy=FALSE`, `bootstraps=0`) and does not include the other VIPER pipelines [13].

NMF-Fast includes NNDSVD initialisation and a fixed number of Brunet KL updates, and not the other algorithms or object workflows of R `nmf()` [18,53]. The PAGODA2 comparison uses the leading singular value of each gene set, the corresponding scaling quantity and random controls of the same width. It does not return a PC1 score per cell. The Gram path and the path on which both sides use `irlba` are recorded separately [25,54]. Arboreto-Fast reports single-layer stumps, GENIE3 random forests and GRNBoost2 separately. The latter two use a random-number generator different from the original one, and GRNBoost2 also uses a different early-stopping quantity [26,27].

CellChat is compared on communication probabilities and permutation P-values, and WGCNA on the topological overlap matrix of the specified type [19,28]. For CellOracle, the full `Net` call and the regression adapter are recorded separately. For scTenifoldNet, one network construction and the full network comparison are recorded separately. For CSOmap, the affinity matrix and the spatial embedding are recorded separately [17,21,29]. For scTenifoldKnk, network preparation, virtual knockout on a fixed network and batched reuse are recorded separately [30]. cisTarget is assessed on recovery AUC and NES, and VISION on Geary consistency over a given graph [55]. Neither comparison includes random programs, empirical P-values or the complete analysis object [14,15].

### 数据与输入准备 / Data and input preparation

The data are 10x Genomics peripheral blood mononuclear cells (PBMC; the pbmc3k dataset) [31], the stimulated peripheral blood mononuclear cells of Kang et al. [32], an in-house lung adenocarcinoma (LUAD) expression matrix, an ovarian CD4 T-cell matrix, GSE39582 [33] and GSE17536 [34]. The gene-set and regulatory resources are MSigDB Hallmark 7.5 [36], KEGG [37], DoRothEA [38], the NicheNet ligand–target matrix [35], and the CSOmap TPM and ligand–receptor tables [21]. Each comparison unit is one pre-fixed matrix subset plus one task. Every comparison labelled PBMC uses that one dataset; unless stated otherwise it is a single slice of 800 cells × 2,000 genes with the Hallmark sets at a thread limit of 1, and the order-sensitivity experiment of the measurement protocol reuses that slice rather than a separate one. Subsets were drawn with random seed 21. For count matrices, library size was computed from all parent genes of the selected cells, values were transformed to log(1+counts/library×10^4), and genes were then selected by variance. Matrices that were already standardised kept their stored values. Two gene-selection rules are therefore in use and are kept apart: the original-implementation comparison selects genes by variance, whereas the cross-method sharing and optimisation rounds select them by mean raw UMI, as stated where those slices are introduced.

The LUAD matrix is in-house data from libraries prepared from tumour and adjacent tissue from three patients, assayed with the 10x 3' transcriptome protocol. The six samples `LC_1A`, `LC_1B`, `LC_2A`, `LC_2B`, `LC_3A` and `LC_3B` are samples from tumour and adjacent tissue from patients `LC_1`, `LC_2` and `LC_3`. The annotation table has 42,227 cells. Forty of them cannot be matched to a cell-type name in the clock model. After formatting, 42,187 cells remain: 22,382 from tumour tissue and 19,805 from adjacent tissue. Timing uses the matrix formatted by scAgeClock. The first four columns are assay, cell type, tissue and sex. The remaining gene names come from the model's `h5ad_var.tsv`. Before timing, those four columns are removed and the stored values are kept. Under seed 21, 800 cells are drawn and 2,000 genes are then selected by variance. This dataset has no GEO accession yet and is recorded separately from the public GSE131907 data below. Two archives on the measurement host record this dataset, and neither is in the code repository:

`/root/data/tmp/luad_scageclock/luad_scageclock_formatted.h5ad`

`/root/data/outputs/paper-benchmark/frozen/luad__c800_g2000.npz`

The first archive is the parent matrix used for timing and the second is the 800×2,000 slice. The SHA-256 digest of each file is recorded in the repository README.

The ovarian matrix is `OV_scRNAseq_CD4.h5ad` from the SecActPy 0.2.0 examples. The data record is 10.5281/zenodo.18520356. The local file matches the object of the same name in byte count and MD5. The matrix has 788 cells and 27,157 genes, and all cells are kept. The cell types are `CD4_central_memory` (402), `CD4_Th1_like` (358) and `CD4_naive` (28). Counts were transformed by library size to log(1+counts/library×10^4), and 2,000 genes were then selected by variance. The original record calls it an ovarian-cancer CD4 T-cell subset and gives no sample barcodes or upstream accession.

Cross-method sharing and the second and third optimisation rounds reuse the original 800 cells drawn from GSE131907 under seed 21, in the stored cell order. The 2,000-gene and 10,000-gene slices were selected by mean raw UMI in the chosen cells and are recorded separately from the high-variance gene selection of the original comparison. Expression is computed as log(1+counts/library×10^4). Library sizes come from all 29,634 parent genes and are not divided by the slice maximum. The log1p matrix of each complete slice is then divided by that slice's maximum, and only after that step are genes filtered to those a method needs. Methods that need counts read the stored counts. Hallmark matching, after an exact gene-name intersection with a minimum of two matched genes, retains 49 sets on the 2,000-gene slice and 50 on the 10,000-gene slice.

DoRothEA A/B/C with `likelihood=1` and `minsize=20`, leaving 21 and 156 regulons. These parameters differ from the `viper()` comparison above.

The score-to-graph combination uses one cell-state graph: 20 PCA dimensions, 28 neighbours excluding self, and the VISION distance weights. The network combination uses the first 128 genes of the stored slice, splits the 800 cells in order into two groups of 400, and performs one virtual knockout each of MALAT1, FTL and TMSB4X. These groupings check the computation. The real cisTarget experiment keeps all 24,453 motifs and the original 27,015-gene background of the hg38/refseq-r80/mc9nr database, and loads the 897 member-gene columns from the 49 Hallmark sets. The background of the original ranking and truncation threshold is unchanged. Here, 800 is the number of cells used to define set membership, and the rows of the ranking matrix are motifs.

### 测量协议与基线 / Measurement protocol and baselines

The experiments are organised under four baselines (Table 2), each reported separately.

**Table 2. Experiment series, compared objects and timing scope.**

| Experiment series | Compared objects | Environment and replicates | Timing scope |
| --- | --- | --- | --- |
| Original-implementation comparison (main) | Specified original functions vs. rewritten implementation | Linux, AMD EPYC 7543, 16 logical CPUs; three fresh processes per side, Fast first and original afterwards each time | From after the outer imports and expression reading to just before the final write-out; ranking/control reads and R-subprocess adaptation within this interval are included |
| Cross-method sharing | Independent vs. shared calls of the same Fast version | macOS arm64; three fresh processes per side, alternating order | Combined preparation and computation; imports, common input reading, common set/prior matching and write-out excluded |
| Second-round optimisation | Frozen earlier Fast vs. second-round implementation | macOS arm64; three fresh processes per side, alternating order | New preparation and computation; common reading and write-out excluded |
| Third-round optimisation | Complete second-round work tree vs. third-round implementation | macOS arm64; three fresh processes per side, alternating order | New preparation and computation; common reading, imports and write-out excluded; motif download recorded separately |

In these comparisons the BLAS, OpenMP and algorithm thread limits were set to 1. Performance is the median of three measurements. The original main comparison ran on Linux 5.15.0-113-generic and an AMD EPYC 7543 (16 logical CPUs), with MemTotal 96,806,260 kB. The R and Python versions were 4.5.3 and 3.12. The main original package versions were singscore 1.30, GSVA 2.4.4, AUCell 1.32, NMF 0.28 and CellOracle 0.18.0. Cross-method sharing and the second and third optimisation rounds were measured on macOS arm64 and are reported separately from the original main comparison. Three timing protocols are therefore in use, and their seconds are not comparable. Protocol 1 is the single-machine, single-thread original comparison (Figure 3; Tables 3 and 8–10). Protocol 2 is same-machine cross-method sharing and the optimisation rounds (Tables 4–7). Protocol 3 is the cross-machine direction test of the section on reproducibility across machine configurations, where Fast uses every logical core of the machine and the original arm is usually limited to one. Each result below states which protocol it belongs to. The third-round environment was Python 3.12.14, NumPy 2.5.3, SciPy 1.18.1 and OpenBLAS 0.3.34. CellOracle also used pandas 3.0.6 and scikit-learn 1.9.1. Environments and every measurement are stored with the experiment records. As an order-sensitivity supplement, singscore, GSVA z-score and AUCell were each run as five fresh process pairs on the PBMC slice, with the Fast-first or original-first order randomised under seed 21. That group is reported on its own and does not replace the main comparison. For that group, a 95% interval was computed by resampling the five kernel times of each side with replacement, taking the ratio of the two medians on each draw, repeating this 10,000 times under seed 21, and reporting the 2.5 and 97.5 percentiles.

The time ratio is the baseline median kernel time of one comparison unit divided by the optimised median kernel time. Peak resident set size (RSS) in the main comparison is collected over the whole subprocess with `/usr/bin/time -v`. In the sharing experiments, Python RSS is read after the computation and before the results are serialised. It includes the interpreter, dependencies, inputs and result arrays. Linux KiB is divided by 1,024 and macOS bytes by 2^20, and both are reported in MiB. Table 7 keeps the decimal GB of its source table so the two can be checked against each other.

The agent-call experiment compares per-method Fast calls, shared Fast calls and sequential calls to the original R implementations. Instrumented counts check whether sharing occurs, and scoring kernel time and process wall time are reported separately (Tables 10 and 11). The model version used to generate the analysis plans, the full request text, the skill text and the generated plans are not in the code repository and are not public; the measured workbooks for Tables 10 and 11 are in the repository. The available records therefore verify the execution of shared calls but do not independently establish whether the agent identified the sharing opportunities.

### 输出一致性与规模检验 / Output agreement and scaling tests

The element-wise criterion in the original main comparison is a maximum absolute error below 10^-6, fixed before that comparison was run. All CellOracle statistics also use the 2×10^-4 absolute tolerance from that package's tests. Signs are aligned before PLAGE is compared. AUCell uses one pre-generated R ranking, and the timing excludes ranking generation. AddModuleScore uses the same control genes generated by Seurat with `nbin=24` and `ctrl=50`. This checks the scoring computation under the same random inputs. The Brunet timing includes each side's own initialisation and 2,000 updates. The numerical check uses a shared R initial value. GENIE3 and the NicheNet multi-ligand forest are compared by the correlation of importance ranks, not element by element. Before that correlation, the original transcription-factor by target-gene matrix and the rewritten target-gene by transcription-factor matrix are aligned by transposition. GENIE3 uses 1,000 trees. GRNBoost2 uses a learning rate of 0.01, a subsample fraction of 0.9, a feature fraction of 0.1, a tree depth of 3, at most 5,000 rounds and a 25-round early-stopping window. The difference in the early-stopping quantity is analysed separately.

The sharing experiments check outputs, gene and cell identities, random sampling and the actual number of calls item by item. In the third round, the absolute and relative tolerances for cisTarget are both 10^-12, and those for the CellOracle coefficients and statistics tables are 10^-10 and 10^-8, respectively. Every threshold quoted in the Results was fixed before the corresponding comparison was run, and no threshold was chosen after seeing the difference.

The synthetic scale ladders use seed 21. Each rung keeps one or three independent processes per side and reports the median. The exact replicate count is in the per-rung workbook. On the original side, a run longer than 180 s, a non-zero exit or an out-of-memory stop is censored. The Fast limits are 900 s of kernel time and 1,020 s of wall-clock time for the full process. After the first original censoring, no higher rung is started. Python ladder timing includes importing the algorithm package. The original side is timed after `library`. Because the stopping thresholds and the timed intervals differ, whether a ladder finishes applies only to this timing protocol. The CSOmap ladder replicates the example cells and adds a small perturbation, and is reported on that extended input.

### 大语言模型的使用 / Use of a large language model

The wording of this manuscript was revised on 9 October 2026 with Grok 4.7 through Cursor. The model is not an author and does not meet authorship criteria. It did not design the study, take the measurements or compute the reported numbers. The authors are responsible for the final text.

## 结果 / Results

This section follows the two levels in Figure 1. The time and memory comparison, the operator ablation and the single-package updates look at rewrites inside a method. Cross-method sharing looks at reuse between methods. The second and third rounds continue on each of these two levels.

### 运行时间与内存比较 / Runtime and memory comparisons

Figure 3 summarises the time and memory ratios of each task across all datasets. The end of each bar is the median across datasets. The line segment is the minimum and the maximum. A task with one dataset has no line, and the end of the bar is that dataset's ratio. The horizontal axis is logarithmic. The vertical line is 1×. To the right, the rewrite is faster or uses less peak memory.

Figure 3 contains two results that are not read as “rewrite faster”. GRNBoost2 is left out because its early-stopping quantity differs from the original version. The PAGODA2 `irlba` path is included. Its median time ratio is 0.26 (0.24–0.28), so the original side is shorter. On every remaining task the kernel time is shorter than the original version. The ratios range from 1.27 (NicheNet, `single=FALSE`) to 226 (AUCell). The remaining values are 168 (AUCell, second dataset), 82.9 (NicheNet, `single=TRUE`), 61.2 (the full CellOracle `Net`) and 3.63 (Brunet). All of these are Protocol 1 values on the slices listed in the data section. The NicheNet `single=FALSE` entry changes direction on the synthetic gene ladder of the scaling tests, for the reason given in Section scaling tests; the two results belong to different inputs. The two AUCell speedups cannot be explained by a high proportion of reusable preparation time; this proportion is zero in Figure S1. The main-comparison timing excludes ranking generation. Of the kernel window, 70.70% is within-set sorting inside the recovery-AUC formula. The scale effect is visible on a single matrix. Replacing the Hallmark sets of the PBMC slice with 154 KEGG sets raises the original median from 2.725 s to 7.307 s. The rewrite moves only from 0.094 s to 0.101 s, and the ratio rises from 29.0 to 72.6. Both ratios are formed from the unrounded medians, so recomputing them from the rounded values shown here gives a slightly different figure for the KEGG case (72.35 in place of 72.6).

preparation cost barely grows with the number of sets. GRNBoost2 has a time ratio of 1.83 on an 80×40 PBMC subset and 0.0090 on the 5,000-cell scale ladder (original 3.8868 s, rewrite 432.245 s). The two values belong to different inputs and are not comparable with each other.

Figure 3B includes only tasks for which both sides recorded peak resident set size (RSS). The memory figures include the interpreter. The memory ratios do not follow the time ratios. Tasks that materialise a whole intermediate array have memory ratios of 6.5–14.8 (singscore 6.54, GSVA z-score 14.8, NicheNet multi-ligand forest 6.71). CellOracle does not materialise a large array, and both sides are about 1.00. The memory gain comes from no longer keeping the intermediate arrays. NicheNet with `single=TRUE` has no paired peak memory, so it appears only in the time ratios.

The main comparison always ran Fast first and the original version second, so run order is a possible confound. A sensitivity experiment randomised it: for each of three tasks, five fresh process pairs were run on the PBMC slice, with the order of the two arms randomised under seed 21. The median ratios were 36.25, 63.88 and 168.71, and the lower bounds of the percentile bootstrap 95% intervals are 32.81 for singscore, 53.61 for GSVA z-score and 146.25 for AUCell.

Taken over the five pairs, Fast was faster on each of the three tasks. Taken pair by pair, however, the original arm was shorter in some original-first pairs and in some Fast-first pairs, so the direction is not unanimous, and the dispersion comes mainly from the original arm. There is no pattern in which running Fast first systematically slows the original arm. This group was measured in a different session from the main comparison; the main-comparison records and Figure 3 are unchanged.

Several further groups are reported on their own and are not merged into Figure 3. The comparison at thread limits of 1, 4 and 16 covers singscore and GSVA z-score on two subsets only. The rewrite's time barely changes across the three thread limits, whereas the original GSVA z-score time rises with the limit. The earlier synthetic wall-clock runs for CellChat and WGCNA set the rewrite's thread limit to 16 [19,28]. In both, the advantage grows with scale, and the output matches the original side. The maximum absolute difference in CellChat communication probability is 1.67×10^-16. The maximum absolute error of the WGCNA topological overlap matrix is 0. In a separate comparison of two rewrite versions, switching to blocked counting cuts cold-start peak memory by 85.7%. A cold start here is a newly launched process that has not yet executed the kernel, and its peak RSS includes the import; a warm start is a later repeat inside the same process. The 85.7% figure compares the two versions' cold-start peak RSS and is not the median of seven warm runs in one process.

Figure 3. Single-threaded time and memory ratios

### 同语言转写：一次未能把语言与算法分开的分解 / Same-language transcription: an attempted decomposition that does not separate language from algorithm

The ratios of the main comparison mix two differences at once, because the baseline is written in R and the comparator in Python. This section asks whether the two can be separated, and concludes that they cannot be separated with the measurements available. It is therefore reported as a negative result rather than as a speed-up.

To probe the split, a pure-Python transcription (`naive-py`) was written for the same PBMC slice (800 cells × 2,000 genes, Hallmark, thread limit 1). It does not call the Fast sharing or reuse paths. Each gene set is re-sorted or re-standardised, and the full intermediate arrays are kept. Its output matches Fast element by element (maximum absolute difference 0). The original GSVA z-score implementation standardises once, with `t(scale(t(X)))` before the set loop. The transcription, by contrast, re-standardises once per gene set.

**Table 3. Same-language time ratios.**

| Task | Original R (s) | naive-py (s) | Fast (s) | R_naive | R_algo | R_total | Product relative error |
| --- | --- | --- | --- | --- | --- | --- | --- |
| singscore | 2.725 | 2.6940 | 0.0941 | 1.01 | 28.6 | 29.0 | 1.2×10^-16 |
| GSVA z-score | 0.959 | 0.2982 | 0.0213 | 3.22 | 14.0 | 45.0 | 0 |

For singscore, `R_naive` is 1.01: this Python transcription and original R take similar time, and `R_algo` is 28.6. It is still not a transcription that keeps the steps unchanged: `naive-py` re-sorts or re-standardises per set. The GSVA z-score difference is more direct. The original implementation standardises once, with `t(scale(t(X)))` before the set loop, the transcription repeats that step per set, and Fast takes 0.0213 s. Table 3 therefore does not separate the language difference from the algorithm difference. The AUCell original arm reads a pre-generated ranking, and 226 and 168 are the kernel-time ratios of the scoring step.

### 优化的使用与消融实验 / Optimisation use and ablation experiments

Figure 4 marks which optimisations each computational step uses. A filled entry means the optimisation is used. A blank entry means it is not. The four columns are batched computation, retaining only the summary quantities a formula reads, streaming and blocking, and reuse of intermediate results. An entry records use only. It does not encode time or memory.

Figure 4. The four optimisation classes used by each computational step

Figure 5 is divided by algorithm. Dark bars are the path with the optimisation on. Light bars of the same colour are the path with that step off. The ablations compare Fast with one step on or off. singscore takes 3.095 s with `share_ranks=False` and 0.094 s with the shared ranking. These two figures are an ablation of the Fast code alone. The 2.725 s original R baseline quoted in Table 3 and Figure 3 is a different baseline, so the two ratios that follow from them (32.9 and 29.0) are not in conflict. Reusing one subexpression across several objects removes repeated work. For NNDSVD, initialisation previously required one factorisation per rank (ranks 4, 8 and 12 in Figure 5); batching these into a single Gram computation removes two of the three factorisations, an instance of class A. When the step is already cheap, sharing changes the time only a little. The 2,000-gene scTenifoldNet result is a single run: 13.5 s on the secular path and 7,914 s for direct singular value decomposition [29,30]. The comparison is between two eigenvalue algorithms, and equivalence was checked on a 40-gene example. This comparison is a single run at 2,000 genes and its equivalence check is two orders of magnitude smaller than the timed input, so the resulting 586-fold ratio is indicative rather than a statistical estimate.

Figure 5. Kernel time of the operator ablations

To see where the time is spent, the original implementations were profiled (Figure S1; details in Tables S1–S3). Inside the kernel window at a thread limit of 1 on 800×2,000, the reusable-preparation share is 96.97% for singscore, 4.96% for GSVA z-score and 0 for AUCell. The three values span almost the whole range, so no single summary of them is meaningful, and the three mechanisms are distinct. For singscore, 95.45% falls on a per-set dispersion estimate (`dispersionFun = mad`). The original score formula does not read that return value. The current Fast code still computes the MAD and returns dispersion. Of the GSVA z-score time, 95.04% is one `t(scale(t(X)))` before the set loop. Of the AUCell window, 70.70% is `.auc` sorting ranks inside each set, which is the recovery-AUC formula itself. The reusable-preparation shares of singscore and GSVA z-score fall as the gene count increases. When the input is extended to 10^5 columns by repeating the original cell columns, the reusable-preparation share does not increase for any of the three tasks. This group is instrumented wall clock. The profile locates computation that can be removed, and the size of the gain depends on the task and the scale.

Figure S1. Composition of kernel-window time in the original implementations. Thread limit 1, 800×2,000, Hallmark; the bars are the share of that profile's samples and the six classes sum to 100%, with details in Tables S1–S3. The effective Rprof sampling interval was 0.010 s.

### 跨方法共享进一步减少排序与网络构建 / Cross-method sharing further reduces sorting and network construction

Building on independent calls of the same Fast version, CellWorkflow further removes duplicated preparation between methods (Table 4): the statistics combination reduces the calls to the mean, variance and standardisation to one each, and the ranking combination reduces the vectors participating in a full sort from 2,400 to 800, restoring each method's own tie-rank rules.

**Table 4. Independent and shared calls on the same 800 cells of GSE131907.**

| Workload | Actual scale | Time (s) | Ratio | RSS (MiB) |
| --- | --- | --- | --- | --- |
| Shared gene statistics | 2,000 genes | 0.07308 0.06626 | 1.10 | 142.45 140.14 |
| Shared gene statistics | 10,000 genes | 0.35210 0.30435 | 1.16 | 523.16 521.50 |
| Ranking shared by AUCell, ssGSEA and aREA | 2,000 genes | 0.16423 0.11905 | 1.38 | 185.36 163.52 |
| Ranking shared by AUCell, ssGSEA and aREA | 10,000 genes | 0.66253 0.43337 | 1.53 | 466.20 249.41 |
| Network comparison and three virtual knockouts | 128 genes; two groups of 400 cells each | 0.12098 0.09232 | 1.31 | 116.58 114.81 |
| Seven classes of scores onto a fixed VISION graph | 2,000 genes; 315 score columns | 0.25063 0.19904 | 1.26 | 211.72 202.91 |

Cross-method sharing buys less time than rewriting inside a method, but more memory. The six combinations have kernel-time ratios of 1.10–1.53, whereas the per-method rewrites of Figure 3 reach 226. For the 10,000-gene ranking combination, kernel time goes from 0.66253 s to 0.43337 s (1.53). In the same record, the median subprocess wall clock goes from 1.277 s to 1.047 s (1.22). Once the other costs inside the process are included, the speed-up is smaller than the kernel-time ratio. Peak memory falls further. That combination also drops from 466.20 MiB to 249.41 MiB (46.5%), because the ranking is shared and is then built and consumed in blocks.

On output consistency, the ES/NES values of the ranking combination and all 315 VISION consistency results after joining the same graph are element-wise identical. Of the statistic-combination scores, all are identical except VAM, whose maximum absolute differences are 2.27×10^-13 and 4.55×10^-13.

### 重复查询的准备开销的进一步下降 / Further reductions in preparation costs for repeated queries

On the earlier Fast version that already shared the expression ranking, the second round further reduces set-member preparation, control-sampling preparation and fixed-prior handling (Table 5).

**Table 5. Results of the second-round optimisation relative to the frozen earlier Fast version.**

| Workload | Time (s) | Ratio | RSS (MiB) |
| --- | --- | --- | --- |
| AMS and the already shared AUCell/ssGSEA/aREA, 2,000 genes | 0.16617 0.11498 | 1.45 | 194.52 126.39 |
| CellOracle, 274 targets, 200 samplings | 0.93370 0.64760 | 1.44 | 302.81 308.88 |
| NicheNet, one scoring pass over 800 cells | 2.44119 1.33561 | 1.83 | 199.59 142.69 |
| NicheNet, same prior, 49 observed response sets | 1.31376 0.17562 | 7.48 | 167.02 120.36 |
| scTenifoldNet PCR, 2,000 genes | 0.52358 0.56136 | 0.93 | 284.09 227.94 |

The gains of this round concentrate on paths where the preparation can be removed entirely, which is why its ratios span 0.93–7.48 rather than forming the narrow band seen in Table 4. Under one prior, 49 observed response sets fall from 1.31376 s to 0.17562 s (7.48-fold). Blocked PCR in scTenifoldNet is slightly slower (0.93-fold). Blocking has its own cost, and it pays only when the intermediate array it avoids is large enough. A shorter time is not the same as lower memory, and the two can move in opposite directions: CellOracle peak RSS rises from 302.81 MiB to 308.88 MiB even though the time ratio remains 1.44. The scores, coefficients and networks match the earlier version exactly or agree within the prespecified numerical tolerance for each comparison. The maximum absolute differences for the CellOracle coefficients and statistics are 1.53×10^-15 and 6.54×10^-13. The cumulative R allocation of the CSOmap affinity stage falls from 31.92 MiB to 10.22 MiB. That is cumulative allocation during the process, not peak RSS.

### 真实排序数据库与跨批次共享扩展了优化范围 / A real ranking database and sharing across batches extend the optimisation scope

Using the complete second-round implementation as the baseline, the third round evaluates cisTarget set batching, CellOracle cross-target batch sharing and the scTenifoldNet sparse prior (Table 6).

**Table 6. Results of the third round relative to the complete second-round Fast baseline.**

| Workload | Time (s) | Ratio | RSS (MiB) |
| --- | --- | --- | --- |
| cisTarget, 49 sets, 24,453 motifs | 0.21386 0.12167 | 1.76 | 323.61 156.31 |
| CellOracle, 274 targets × 200 samplings, full coefficients not stored | 0.64910 0.61790 | 1.05 | 312.56 269.50 |
| CellOracle, same input, full coefficients stored | 0.63152 0.53040 | 1.19 | 317.80 310.95 |
| scTenifoldNet, 2,000 genes × 800 cells, complete single pcnet | 0.59536 0.59817 | 1.00 | 295.61 266.73 |
| scTenifoldNet, 2,000 genes, networks resampled three times over 400 cells each | 0.78232 0.74978 | 1.04 | 321.50 286.27 |

The third round has time ratios of 1.00–1.76. The gains are still in preparation that can be reused. cisTarget truncates, in blocks, the union of members from overlapping sets. The ranking values that enter truncation fall from 44,088,759 to 21,934,341, a factor of 2.0. The maximum absolute differences for AUC and NES are both 0. CellOracle continues to share one design matrix across target batches. Cholesky factorisations fall from 39,600 to 22,000. scTenifoldNet stores 460 prior edges as rows, columns and repeat counts. One prior array falls from 32,000,000 bytes to 11,040 bytes. The output is identical element by element. When the replaced quantity is already small, the time gain disappears: a complete single pcnet moves from a median of 0.59536 s to 0.59817 s, a ratio of 1.00, and is not faster. The gain is in peak memory alone, which falls from 295.61 MiB to 266.73 MiB.

### 各包内部的版本更新 / Updates to individual packages

The READMEs of the individual packages also record version updates on the same GSE131907 slice (Table 7). This group was measured once per side and is listed separately from the three-run single-threaded medians.

**Table 7. Single measurements of version updates within individual packages on GSE131907.**

| Computational step and version | Genes/targets | Kernel time (s) | Process peak RSS (GB) |
| --- | --- | --- | --- |
| CellChat 0.3.1 0.3.2, 100 permutations | 2,000 genes | 2.756 0.191 | 0.955 0.080 |
| CellChat 0.3.1 0.3.2, 100 permutations | 10,000 genes | 136.872 0.314 | 1.223 0.337 |
| WGCNA 0.2.1 0.2.2, unsigned/min TOM | 10,000 genes | 18.73273 18.51287 | 2.3949 2.1649 |
| Arboreto single-layer stumps 0.2.1 0.2.2 | 10,000 targets | 1.05377 0.46674 | 0.3054 0.2576 |

Three of the four groups show a clear gain, and one shows almost none. At the 2,000-gene and 10,000-gene tiers, CellChat summarises 35 and 364 genes, respectively, and keeps every ligand–receptor pair. The time ratios against the earlier Fast version are 14.44 and 435.71. Single-layer stump kernel time falls from 1.05377 s to 0.46674 s. WGCNA's time is almost unchanged, and its gain is in peak memory, which falls from 2.39 GB to 2.16 GB. The outputs of these three groups match the earlier version exactly or agree within the prespecified numerical tolerance for each comparison.

### 真实输入与扩展输入上的输出差异 / Output differences on real and extended inputs

Figure 6A is the maximum absolute error of the element-wise comparison. An open circle means the error is 0. The maximum absolute errors are zero for all singscore tasks, both AUCell records and the CSOmap affinity comparisons at eight scales. After PAGODA2 and CellOracle are set aside, most of the rest lie between 10^-15 and 10^-14 (the GSVA paths, AddModuleScore and default VIPER), and the two largest are VAM, at 2.27×10^-13 and 5.68×10^-13. AddModuleScore uses the same control genes drawn by Seurat [7]. The `viper()` parameters and the DoRothEA filter are in the Methods [13,38].

The same neighbourhood includes the four NicheNet `single=TRUE` scores [35], the Brunet matrix reconstructed after 2,000 steps under a shared seed [18], and one NNDSVD factorisation compared with three [29]. PAGODA2 is not in that band, and both of its paths are reported separately. The Gram path, relative to original `irlba`, is 1.41×10^-9 and 9.04×10^-9. The path on which both sides call `irlba` is 8.70×10^-9 and 2.05×10^-8 [25]. Both are differences between eigenvalue estimators, not rounding inside one evaluation. The Brunet time ratio in Figure 3 is the full call. The error in Figure 6 is the update formula under a shared initial value.

The maximum absolute error of the CellOracle coefficient means is 2.38×10^-7. The maximum absolute error over 3,392 shared statistics is 9.94×10^-5, below the package's test tolerance of 2×10^-4 [17]. In the figure, diamonds are the maximum absolute error of the coefficient means, and circles are the maximum absolute error of all shared statistics.

Figure 6B shows the ranking correlations when the random numbers differ: 0.985 for GENIE3 (0.974 averaged per target gene), 0.646 for the NicheNet multi-ligand forest (16 of the top 20 ligands overlap) [35] and 0.618 for GRNBoost2. These values need to be read against the original implementation's own cross-seed variability.

For a variability reference, each original implementation was run with five seeds (21–25) and every pair was compared, 10 pairs in all (Table 8). Repeating the same seed gives a correlation of 1.0000 in every case, so the original implementation is deterministic at a fixed seed and the difference is not run-to-run noise at that seed. For GENIE3 the rewrite correlation (0.9847) lies 1×10^-4 below the lowest original cross-seed pair (0.9848); at the precision of five seeds that difference is not interpretable, and the two values are described here as indistinguishable rather than as ordered. For the NicheNet multi-ligand forest the gap is larger, 0.6464 against a lowest pair of 0.6593. With 10 pairs neither comparison is supported by a formal test, so these pairs are used only as a descriptive reference and not as a null distribution: they do not show that the two rewrite correlations lie inside the variation the seed produces. GRNBoost2's 0.6182 falls inside the original range, but the early-stopping quantity still differs, so it remains a counterexample rather than a faster evaluation of the same estimator. The two sides use different early-stopping quantities, so this is still not a faster evaluation of the same estimator.

**Table 8. Original cross-seed correlation and the rewrite correlation.**

| Method | Original cross-seed Spearman (min/median/max) | Same-seed repeat | Original vs rewrite | Reading |
| --- | --- | --- | --- | --- |
| GENIE3 | 0.9848 / 0.9856 / 0.9872 | 1.0000 | 0.9847 | 1×10^-4 below the lowest pair; indistinguishable at this precision |
| NicheNet multi-ligand forest | 0.6593 / 0.6761 / 0.6884 | 1.0000 | 0.6464 | below the original minimum; top-20 overlap 16/20 lies inside the original 13–17 |
| GRNBoost2 | 0.5559 / 0.5924 / 0.6316 | 1.0000 | 0.6182 | inside the original range, but still a counterexample because the early-stopping criterion differs |

Whether the numerical tolerance changes a downstream decision was checked on the stored original and Fast outputs. Of the 274 CellOracle targets used in Tables 5 and 6, 157 yield an aggregated regulator ranking; on those 157, the per-target Spearman correlation of that ranking and the Jaccard indices of the top-50 and top-100 sets are all exactly 1.000. At the package's default threshold the same 474 edges are significant on both sides, and no target flips significance (0/157). The per-cell correlations for GSVA z-score and AUCell are 1.000 and 1.000, and the adjusted Rand index of the Leiden labels is 1.000. Neither the 2×10^-4 tolerance nor the observed errors around 10^-5 changed these downstream results.

The remaining comparisons are short benchmarks or small examples, all with differences at the 10^-13 level or 0: scTenifoldNet's floored Z-scores on 40 genes [29], scTenifoldKnk's regulatory scores when only scores are returned [30], cisTarget's recovery-curve AUC on a five-motif test library [14], and ranking plus Geary computation against the original C++ on the fixed GSE131907 graph (maximum difference 6.33×10^-15) [15].

Figure 6. Output differences on the measured inputs

### 规模检验 / Scaling tests

Figure 7 shows kernel time against cell count or gene count at a thread limit of 1. Axis names are under each panel. The vertical axis is the logarithm of kernel time. Blue circles are the rewrite. Orange squares are the original version. Both sides grow with scale. On most ladders the rewrite grows more slowly; NicheNet with `single=TRUE` does not, and its ratio falls as the scale grows.

At the largest rung completed on both sides, the rewrite is faster on 16 of the 22 ladders and the original implementation is faster on the other 6. A two-sided binomial test on that split gives p=0.0525. The 16 ratios span 1.03 to 156, a factor of about 150. The high end is set scoring and the scTenifold family (AUCell 156, scTenifoldNet 71.6-fold, scTenifoldKnk 59.9-fold). The low end is tasks whose two sides evaluate nearly the same quantity (Brunet 1.03, WGCNA 1.08).

The two lowest ratios (WGCNA 1.08, Brunet 1.03) are within the range that timing noise alone would produce on one machine, so the test was repeated with them excluded: 14 of the remaining 20 ladders are faster on the rewrite, with p=0.1153. Excluding them raises the p value, so the first figure is the weaker of the two statements reported here. These ladders share one machine and one timing protocol and are therefore not independent. The six original-faster ladders do not follow one rule. One of them changes the estimator and is kept separate. The other five are split by whether the ratio crosses from above 1 to below 1. The PAGODA2 `irlba` path and NicheNet with `single=FALSE` are original-faster at every completed rung. GENIE3, CellChat and CellOracle cross from above 1 to below 1.

- **Changed estimator (1): GRNBoost2.** The two sides are not the same estimator, for the reason given in the error analysis, so its time ratio is not a tree-count ratio. On the 80×40 PBMC subset the tree ratio is 0.14 while the time ratio on the same subset is 1.83; at 5,000 cells the time ratio is 0.0090 (original 3.89 s, rewrite 432 s). Neither value describes the other's input.

- **Original-faster throughout (2).** Every ratio below is original kernel time divided by rewrite kernel time. The PAGODA2 `irlba` path is below 1 at all seven rungs. Both sides call the same `irlba`. The rewrite's temporary file, R subprocess and read-back are a fixed overhead. The gap grows with the cell count, but more slowly than the original time, so the ratio approaches 1 from below. NicheNet with `single=FALSE` is a multi-ligand forest, not single-ligand scoring, and it is measured on a synthetic gene ladder rather than on the Hallmark PBMC slice of Figure 3, which is why Figure 3 reports 1.27 for the same method. All five rungs are below 1. The last two are 0.48 (6,000 genes) and 0.46 (20,000 genes), so the rewrite takes about 2.1 times the original time.

- **Crossing 1 (3).** GENIE3 uses a fixed tree count of 1,000. The ratio is 1.037 at 700 cells and 0.755 at 2,000 cells. The crossing lies between those two rungs. No higher rung was completed on both sides. CellChat is still 3.30 at 30,000 cells, above 1, and 0.984 at 100,000 cells. The crossing lies between 30,000 and 100,000 cells. At 10^6 cells the ratio is 0.581, and the rewrite takes 1.72 times the original time. CellOracle is still 1.97 at 10,000 cells, above 1, and 0.802 at 30,000 cells. The crossing lies between 10,000 and 30,000 cells. At 10^6 cells the ratio is 0.289, and the rewrite takes 3.46 times the original time. From 300,000 to 10^6 cells the rewrite's time grows by 4.86 times and the original time by 2.46 times.

GENIE3, CellChat and CellOracle are above 1 at the small rungs and below 1 at the largest paired rung in Table 9. The 16 rewritten-faster ladders in the same table are still above 1 at that rung. CellOracle's crossing comes from one machine at a thread limit of 1. Across machines its direction changes. After the crossing, CellChat and CellOracle still grow faster on the rewrite than on the original side. The two sides of GRNBoost2 use different estimators, and its time ratio is listed separately above.

**Table 9. Largest commonly completed rung of each scaling ladder.**

| Ladder | Axis and genes | Rung | Original kernel time (s) | Rewritten kernel time (s) | Ratio | Direction |
| --- | --- | --- | --- | --- | --- | --- |
| AUCell | cells (250 genes) | 300,000 | 126.099 | 0.808367 | 156 | rewritten faster |
| GSVA ssGSEA | cells (250 genes) | 30,000 | 53.3410 | 0.713888 | 74.72 | rewritten faster |
| scTenifoldNet | genes | 320 | 150.353 | 2.0997 | 71.61 | rewritten faster |
| VAM | cells (250 genes) | 300,000 | 57.8900 | 0.844528 | 68.55 | rewritten faster |
| scTenifoldKnk | genes | 320 | 75.4620 | 1.2591 | 59.93 | rewritten faster |
| NicheNet single=TRUE | genes | 1,000,000 | 174.213 | 5.5830 | 31.2 | rewritten faster |
| GSVA z-score | cells (250 genes) | 3,000,000 | 109.943 | 4.7581 | 23.11 | rewritten faster |
| GSVA PLAGE | cells (250 genes) | 3,000,000 | 172.141 | 8.2853 | 20.78 | rewritten faster |
| AddModuleScore | cells (2,000 genes) | 300,000 | 142.921 | 7.1118 | 20.1 | rewritten faster |
| singscore | cells (250 genes) | 300,000 | 116.969 | 6.6276 | 17.65 | rewritten faster |
| NNDSVD | cells (2,000 genes) | 100,000 | 96.3290 | 8.9432 | 10.77 | rewritten faster |
| CSOmap | cells | 7,500 | 114.029 | 23.5410 | 4.8438 | rewritten faster |
| VIPER | cells (250 genes) | 1,000,000 | 72.8050 | 18.6297 | 3.9080 | rewritten faster |
| PAGODA2 Gram | cells (400 genes) | 3,000,000 | 111.917 | 60.4998 | 1.8499 | rewritten faster |
| WGCNA | genes | 16,000 | 85.0460 | 78.4627 | 1.0839 | rewritten faster |
| Brunet | cells (2,000 genes) | 2,000 | 58.9940 | 57.2034 | 1.0313 | rewritten faster |
| PAGODA2 irlba | cells (400 genes) | 1,000,000 | 49.4360 | 57.7234 | 0.8564 | original faster |
| GENIE3 | cells (12 genes) | 2,000 | 67.1415 | 88.9401 | 0.7549 | original faster |
| CellChat | cells (80 genes) | 1,000,000 | 177.182 | 305.282 | 0.5804 | original faster |
| NicheNet single=FALSE | genes | 20000 | 169.458 | 370.707 | 0.4571 | original faster |
| CellOracle | cells (40 genes) | 1,000,000 | 50.4025 | 174.181 | 0.2894 | original faster |
| GRNBoost2 | cells (12 genes) | 5,000 | 3.8868 | 432.245 | 0.0090 | original faster |

After the original implementations stop, the rewrites of 18 ladders complete one larger rung. That scale is 2 to 333 times the last scale the original side completed. Once the original side of scTenifoldNet and scTenifoldKnk is censored from 640 genes, the rewrite completes 5,120 genes in both cases. Those higher rungs were measured after the original side had already reached its 180 s limit, while Fast could still use a 900 s limit. The speed comparison is the time ratio on a rung that both sides completed. Most rewrites are shorter at the same scale. The six ladders above are faster on the original side at that rung. Kernel times for each rung are in `data/fig7_scale.xlsx`.

Figure 7. Scaling ladders of the optimised algorithms

Figure 8 shows the cell × gene ladders from the scTenifoldNet and scTenifoldKnk READMEs, rung by rung. Panel A is Net time, panel B is Knk time, and panel C is Net memory. Orange squares are the original version. Blue circles are the local Fast implementation. All eight rungs have values on both sides. At 7500×5000, Net falls from 36,960 s to 122.1 s, and Knk falls from 36,927 s to 18.65 s.

Figure 8. Historical ladders from the scTenifold READMEs

### 智能体规划下的评分核时间与进程墙钟时间 / Scoring kernel time and process wall time under agent planning

To compare per-method calls with the shared entry, this study uses a set of cases (Table 10, Figure 9, Table 11). The input is the in-house LUAD slice described above (800 cells × 2,000 genes, seed 21). The thread limit is 1. Each runtime is the median of three independent process measurements. In Table 11, A and B use new measurements, whereas C reuses the existing original-run records. Table 10 and Figure 9 are kernel times of the scoring calls. They do not include model inference, tool dispatch or data preparation. Table 11 is the process wall time of the same request: the Elapsed time from `/usr/bin/time -v`, including interpreter start, package loading, reading the matrix and gene sets, the prior, scoring and writing, and excluding model inference and tool dispatch. A request names the scores to compute and does not say which preparation to merge. The evaluation has three conditions. In A, only the per-method Fast interfaces are available, and the plan calls each method separately. In B, the same interfaces are available together with a skill. The skill states which preparations share a definition: AUCell, ssGSEA and aREA share one expression ranking and then restore their own tie ranks; scores based on means and variances share one mean, variance and standardisation; scores joined to one VISION graph share that graph. Condition B executes the shared CellWorkflow entry points. Validation of this condition is limited to the execution of the shared entry points. In C, the authors' R implementations are run in sequence.

**Table 10. Scoring kernel times on the in-house LUAD 800×2,000 slice.**

| Request | Content | A | B | A/B | A RSS | B RSS | C | C RSS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| R1 | Scores based on means and variances: AMS, z-score, PLAGE, VAM | 0.1121 | 0.0963 | 1.16 | 95.80 | 91.53 | 2.483 | 1275.18 |
| R2 | Rank-family scores: AUCell, ssGSEA, aREA | 0.4717 | 0.3070 | 1.54 | 241.32 | 229.80 | 7.966 | 1346.68 |
| R3 | Program scores and VISION consistency | 0.6285 | 0.3847 | 1.63 | 356.35 | 332.81 | 12.614 | 1727.98 |
| R4 | singscore, z-score, AUCell | 3.1694 | 0.3387 | 9.36 | 262.96 | 258.44 | 7.170 | 1246.35 |
| R5 | Subset of scores based on means and variances: z-score, PLAGE, AMS | 0.0956 | 0.1082 | 0.88 | 96.27 | 91.75 | 3.026 | 1294.08 |

Instrumented counts confirm that the calls executed in B merged the repeated preparation. Repeated calls to the mean, the variance, standardisation and sorting are merged in every request. A and B use the same underlying interfaces. The request text does not say which step to merge. The counts check whether merging occurred. The scores from A and B are identical element by element except for VAM, whose maximum absolute difference is 1.14×10^-13 and remains within the prespecified tolerance. The A-to-B kernel-time ratios for the three requests that share a ranking are 1.54, 1.63 and 9.36. R1, which shares only preparation related to means and variances, is 1.16 times. R5 is 0.88 times, and the instrumentation also confirms that this request was shared. C is the sequential call of the original R packages, and A/C is 0.032–0.442.

Figure 9. Kernel time and peak memory under agent planning

Table 11 extends the same five requests from the scoring kernel to the whole worker process, and it shows why the timing layer has to be named. A and B are three new process measurements; C reuses the Elapsed time already stored with the original runs and was not repeated. The shared plan is shorter than the per-method calls on all five requests, and the process-wall A/B ratios are 1.06, 1.14, 1.42, 3.50 and 1.34. One request nevertheless reverses direction: R5 has a kernel-time ratio of 0.88 and a process-wall ratio of 1.34, so the two layers disagree. The original sequential-process medians are 14.51, 17.57, 29.64, 20.33 and 15.28 s, and the ratios to A are 38.18, 14.40, 11.36, 5.38 and 32.51. For R3, A and B build the neighbour graph inside the process, while C receives a graph built by the driver before the R process, so the R3 C/A ratio does not include that construction.

**Table 11. Process wall time of the same five requests.**

| Request | A | B | C | A/B (wall) | C/A |
| --- | --- | --- | --- | --- | --- |
| R1 | 0.38 | 0.36 | 14.51 | 1.06 | 38.18 |
| R2 | 1.22 | 1.07 | 17.57 | 1.14 | 14.40 |
| R3 | 2.61 | 1.84 | 29.64 | 1.42 | 11.36 |
| R4 | 3.78 | 1.08 | 20.33 | 3.50 | 5.38 |
| R5 | 0.47 | 0.35 | 15.28 | 1.34 | 32.51 |

### 跨机型配置的可重复性 / Reproducibility across machine configurations

To see whether the direction holds only on the measurement machine, the test package was sent to 14 machine configurations, listed in Table S4: one i5-10300H, four 11th-generation machines, a 12th-generation i7-1260P, a 14th-generation i7-14650HX, a Core Ultra 5 125H, two Core Ultra 7 155H machines, a Core 5 220H, a Ryzen 7 7800X3D, one x86_64 Mac and one arm64 Mac (the arm64 Mac is an arm model with 10 physical cores, 16 GB of memory and macOS 26.6.2). Memory ranges from 8 to 32 GB and physical cores from 4 to 16. The evaluation yielded 303 usable paired records, with 27 further records excluded; the arm64 Mac contributed 30 of the usable records. Each small, medium and large tier was measured once on the earlier configurations, whereas repeated measurements on the arm64 Mac were summarised by the median for each implementation. Usable records did not cover all 14×10×3 combinations of machine configuration, algorithm and input size (Table S4). Fast uses every logical core of the machine. Except for scTenifoldNet and scTenifoldKnk, the original arm has `nCores` of 1. Those two set the thread cap on both sides to the machine's logical-core count. This section reports the direction under that configuration. The thread limit in Figure 3 is 1. The seconds in the two sections cannot be compared side by side.

The scale of each tier is set per algorithm by the test package's `sizes.json`. It is not a single scale shared by every algorithm: AUCell uses 100×200, 800×1,000 and 2,000×2,000 (cells × genes). GSVA uses 20×100, 200×800 and 400×1,500. scTenifoldKnk uses 100×40, 200×200 and 400×400. Each other algorithm has its own tiers. Table S4 lists the actual and requested sizes for the earlier configurations. The arm64 Mac records include tier labels but not the complete original dimension records, so its actual input dimensions have not been independently verified. This section compares which implementation is faster for each algorithm at the same reported input tier, without comparing speedup ratios across algorithms.

The direction table covers 30 algorithm–size combinations across 10 algorithms. Of the 30 algorithm–size combinations, 24 have the same implementation faster on every machine with a usable record. The medium and large tiers of scTenifoldNet failed the numerical check on the earlier machines. On the arm64 Mac, those two tiers passed the numerical check under the reported tolerance. The time ratios are 1,562 and 1,787, and this is the only such machine. At the medium and large tiers, every other algorithm agrees except CellOracle. On 10 machines, NicheNet is 140.2, 85.0 and 49.2 times (small, medium, large). AUCell, Arboreto, GSVA, WGCNA and CellChat keep one direction at both tiers. For scTenifoldKnk, the medium and large tiers use the same thread cap on both sides. All 12 machines at the medium tier and all 11 at the large tier agree on the direction, with medians of 168.2 and 683.8 times and a maximum of 1,678 times. This is the most stable group in the table. The two scTenifoldNet ratios and the highest scTenifoldKnk ratio all come from the same arm64 Mac, so those three values describe one machine rather than a general result.

Figure 10 separates the large-tier direction by processor; the configurations are those listed in Table S4. Each entry encodes direction only. The tiers differ by algorithm, and the figure does not compare folds across algorithms. At the large tier, every returned entry is above 1 except CellOracle. Neither Mac falls below 1 at this tier. The x86_64 Mac has no NicheNet record and no CellChat large tier. The arm64 Mac returned both, with a time ratio above 1. The time ratio does not vary monotonically with processor generation or logical-core count. Logical-core counts are those reported by each machine. Across the entries in Table S4 that have at least six machines, the Spearman correlation between the time ratio and that machine's logical-core count takes both signs. At the large tier it is -0.78 for Arboreto (11 machines) and 0.65 for NicheNet (10 machines).

Both arms of scTenifoldKnk use the same logical-core cap. All 11 machines at the large tier are above 1, over 490–1,678. The highest point is the arm64 Mac, at 367 s original and 0.219 s Fast. On the x86_64 Mac the original time is 1,276 s and Fast is 1.08 s. Three machines are below 1 at the small tier. The NMF large tier on the x86_64 Mac is still above 1, but it is the smallest in that tier, at 4.79, and Fast takes 6.07 s. Fast on the arm64 Mac takes 0.0960 s, and the time ratio is 115.

Figure 10. Large-tier direction and relative Fast time

CellOracle is the only algorithm whose direction flips across machines at the medium and large tiers. Of the 10 machines with data, 6 have the original side faster at all three tiers, with a median ratio of 0.60–0.83, and four machines flip. On the arm64 Mac the small tier is 0.88, and the medium and large tiers are 1.36 and 1.16. Its large-tier original time is 58.5 s, and Fast is 50.5 s, the shortest Fast time at that tier. Among the other configurations with reversals, some original runtimes are markedly higher than on the remaining machines. On the i5-10300H, the original medium tier takes 1,051 s, approximately 6–23 times the runtime on the other machines at the same tier. The most direct case is two machines with the same Core Ultra 7 155H and the same 16 physical cores. At the medium and large tiers, Windows 10 gives 1.66 and 1.81, with the rewrite faster. Windows 11 gives 0.44 and 0.42, with the original side faster, so both sides change. At the medium tier the original times are 186 s against 73.1 s and Fast is 112 s against 166 s, a difference of 48.3%. At the large tier the original times are 205 s against 84.2 s and Fast is 113 s against 200 s, a difference of 76.7%. The crossing of 1 in the scaling section is therefore an observation on one machine at a thread limit of 1. Across machines, the direction of CellOracle changes with the computing environment.

Three further entries are unstable at the small tier. Their absolute times are on the same order as the original side. For AUCell, 8 of 11 machines are faster on the rewrite and 3 are faster on the original side. For NMF, 9 machines have a defined ratio, 5 against 3, and 1 is exactly 1.00. For scTenifoldKnk, the split is 9 against 3 out of 12. The three AUCell reversals are, we speculate, related to first-run overhead; repeated cold-start and warm-start measurements would be needed to test that explanation, which is not tested here. On the i7-11800H (24 GB) and the x86_64 Mac the Fast side of the small tier takes 2.04 s and 1.76 s, and on the arm64 Mac it takes 0.537 s. The same entry on the other machines takes 0.0014–0.0037 s. The medium and large tiers of the same machines remain above 1. AUCell has 33 entries with a defined ratio. The other 30 are all at least 1.

In total, 27 records are not included: 10 timeouts, 11 numerical failures, 3 process crashes, 1 record without an original result, and 2 whose original seconds are 0, so that no ratio can be defined. Across all returned records, 34 carry a label indicating a reduction from the requested tier; 22 of these are included in the usable comparisons. For the earlier 30 records, this reduction was triggered by an 1800 s time budget rather than a memory cap. Four arm64 Mac records carry the same reduced-tier labels, but complete input dimensions and trigger logs were not provided (Table S4).

The absolute Fast seconds also change with the machine. Each point in Figure 10B is that machine's Fast seconds divided by the shortest Fast seconds of the same algorithm at the large tier. One is the fastest machine on that algorithm. Figure 10B includes only the nine algorithms with usable large-tier records from at least two machines, ranked within each algorithm by increasing Fast runtime. scTenifoldNet has only one usable large-tier record, from the arm64 Mac, and is excluded from the cross-machine ranking. Among these nine algorithms, Fast runtime is shortest on the arm64 Mac in every case. Next is the Ryzen 7 7800X3D, which is second on 8 of the 9 algorithms and runs Windows 11. Second on AUCell is the i7-11800H (24 GB).

A direct comparison is available between two machines that share a Core Ultra 7 155H and 16 reported physical cores but differ in operating system. The machine running Windows 11 generally has longer Fast runtimes: its large-tier median rank is 9 of 9, compared with 7 of 9 for the Windows 10 configuration. At the medium tier, the Windows 11 machine has the slowest Fast time on 4 of the 9 algorithms. The x86_64 Mac is toward the slow end of the large tiers it returned, with a median rank of 10 among the machines reporting each algorithm; the ranking is within an algorithm, not across algorithms. On the original side the arm64 Mac is also the shortest on 8 algorithms. The shortest original scTenifoldKnk time is still the i7-14650HX.

## 讨论 / Discussion

这一节由两点组织。第一，在基因集评分和 scTenifold 这一族里，核时间大部分落在还会被再读的准备上：一次表达排序、一次网络构建或一次张量去噪，会被许多基因集或许多虚拟敲除读取 [29,30]。把这份准备只算一次，加速随读取者的数目增长，而不是内层循环里的一个常数因子。第二，这个模式恰好停在原始实现已经把共享步骤收成一次求值的地方。PAGODA2 的 `irlba` 路径就是这样：两侧调用同一个求解器，剩下的是改写一侧临时文件、R 子进程和读回的固定开销，因此在每一个完成的档上原始一侧都更快 [25]。22 条阶梯里，两侧都完成的最大一档上有 6 条是原始实现更快，其中 GRNBoost2 还改变了早停评价量 [27]。

Two observations organise this section. First, in gene-set scoring and in the scTenifold family, most of the kernel time sits in preparation that will be read again: one expression ranking, one network construction or one tensor denoising is read by many gene sets or by many virtual knockouts [29,30]. Computing that preparation once makes the speed-up grow with the number of readers instead of with a constant factor inside the inner loop. Second, the pattern stops exactly where the original implementation has already reduced the shared step to a single evaluation. The PAGODA2 `irlba` path is such a case: both sides call the same solver, so what remains is the fixed cost of the rewrite's temporary file, its R subprocess and the read-back, and the original side is faster at every completed rung [25]. Of the 22 ladders, 6 are original-faster at the largest rung that both sides completed, and GRNBoost2 among them also changes the early-stopping quantity [27].

实际的读法比一个关于速度的主张更窄。四项优化使每个估计量保持不变；它们改变的是估计量自己的那些量被产生的次序。值得用它们的地方，是被重算的量相对于周围固定开销比较大的地方。

The practical reading is narrower than a claim about speed. The four optimisations leave each estimator unchanged; what they change is the order in which the estimator's own quantities are produced. They are worth applying where the recomputed quantity is large relative to the fixed costs that surround it.

### 增益为什么集中在这些地方 / Why the gains concentrate where they do

被共享的量是已发表公式所命名的语义对象，不是一块存储。这个区别解释了结果的形状。在 10,000 基因切片上，AUCell、ssGSEA 和 aREA 共用一次排序，去掉 2,400 次全量排序中的 1,600 次，同一组合把峰值常驻内存从 466 MiB 降到 249 MiB。该组合的核时间比却只有 1.53，进程墙钟时间比更小，是 1.22。一旦进程启动、读入输入和各方法自己的汇总都在计时区间里，能够达到的增益就被共享准备在总开销中所占的比例封住。这就是 singscore 和 AUCell 能到两个数量级，而 Brunet 和 WGCNA 停在 1.03 和 1.08 的原因：后两者几乎把全部时间花在专属于输出、不能共享的工作上。

The quantity that is shared is a semantic object named by the published formula, not a storage block. That distinction explains the shape of the results. Sharing a ranking across AUCell, ssGSEA and aREA on the 10,000-gene slice removes 1,600 of 2,400 full sorts, and the same combination lowers peak resident memory from 466 MiB to 249 MiB. The kernel-time ratio for that combination is nevertheless only 1.53, and the process wall-time ratio is smaller still, 1.22. Once process start-up, input reading and each method's own aggregation are inside the interval, the reachable gain is bounded by the fraction of the total cost that the shared preparation actually represents. That bound is why singscore and AUCell reach two orders of magnitude while Brunet and WGCNA sit at 1.03 and 1.08: the latter two spend almost all of their time in work that is specific to the output and cannot be shared.

同一界限也解释了为什么定位到一份可以去掉的计算，并不等于已经把它去掉。原始 singscore 窗口的剖面把 96.97% 的时间归到评分公式不读取的准备上，其中 95.45% 是按集合的离散度估计。已发表函数会返回这个值，因此 Fast 实现仍计算中位绝对偏差并返回 dispersion；这项任务的加速来自共享排序和共享列矩，不是来自离散度那一项。剖面给出的是可用部分的上界，不是已经达到的预测，两个数字应当分开读。

The same bound explains why locating a removable computation is not the same as removing it. The profile of the original singscore window attributes 96.97% of the time to preparation that the score formula does not read, and 95.45% of that to a per-set dispersion estimate. The published function returns that value, so the Fast implementation still computes the median absolute deviation and returns dispersion; the speed-up of that task comes from the shared ranking and the shared column moments, not from the dispersion term. A profile therefore sets an upper bound on what is available, not a forecast of what was achieved, and the two numbers should be read separately.

### 增益在哪里停止 / Where the gains stop

比值接近或低于 1 有三个不同原因，不应混在一起。第一，共享步骤本来就只求值一次：PAGODA2 的 `irlba` 路径，以及合成基因阶梯上 `single=FALSE` 的 NicheNet，属于这里。第二，两侧求的几乎是同一个量，比值量到的只是周围开销；1.03 的 Brunet 和 1.08 的 WGCNA 属于这里。第三是估计量变了，而不是求值方式变了，GRNBoost2 即是如此 [27]。只有第三种意味着比较的不是同一个估计量，因此单独报告。

Three distinct reasons produce a ratio near or below 1, and they should not be pooled. The first is that the shared step is already a single evaluation: the PAGODA2 `irlba` path, and NicheNet with `single=FALSE` on the synthetic gene ladders, belong here. The second is that the two sides evaluate nearly the same quantity, so the ratio measures only the surrounding overhead; Brunet at 1.03 and WGCNA at 1.08 belong here. The third is a change of estimator rather than of evaluation, which is the case for GRNBoost2 [27]. Only the third means that the comparison is not a comparison of the same estimator, and it is reported on its own for that reason.

The ladders that cross from above 1 to below 1 sit between these cases. GENIE3, CellChat and CellOracle are all faster on the rewrite at small rungs and slower at the largest paired rung, because the rewrite's own allocator and graph-construction costs begin to dominate once the output itself, rather than the shared preparation, sets the memory boundary. This crossing is an observation on one machine at a thread limit of 1; across machines the direction of CellOracle changes, and on two machines that share a processor and a physical-core count but differ in operating system the two sides swap places. A crossing point is therefore a property of a configuration, not of the algorithm.

### 相关工作：延迟求值与分块数组 / Related work: deferred evaluation and blocked arrays

Discarding intermediate arrays that no later step reads is not new. Common-subexpression elimination removes the repeated evaluation of identical subexpressions [22]; blocked algorithms restructure a computation into cache-sized tiles and merge the results [20]; level-3 BLAS gathers repeated matrix–vector work into single matrix products [16]; and aggregate operators in relational systems keep grouped counts and totals instead of the rows behind them [44]. The summary quantities used here are related to that last idea but weaker: they are not sufficient statistics in Fisher's sense [43], they are simply the quantities that one published formula reads.

The closest software analogue is the family of delayed and blocked array frameworks in the R and Python single-cell ecosystems. Bioconductor provides delayed evaluation and on-disk array classes, so that a reduction can be accumulated block by block and an intermediate is materialised only if something asks for it [6]. At corpus scale, CZ CELLxGENE Census serves its collection out of core through TileDB-SOMA, with the same intent [3]. Those systems defer materialisation at the level of the array: a compressed or on-disk array is still evaluated once per consumer. What is shared here is a different unit. The object is the semantic intermediate that several published estimators name, the sharing crosses method boundaries, and each estimator keeps its own tie handling, aggregation and control sampling. The published call, Scanpy or Seurat, is retained [5,7].

Two limits of that comparison should be stated. This paper does not benchmark against delayed or blocked array frameworks; every timing comparison is against the unmodified published implementation. And the sharing rule is syntactic in the weak sense: two methods share an object only when the input identity, the element order, the representation and the parameters all agree, so a change of cell set, gene order, expression layer or parameter invalidates the object and forces a new preparation. The unit of reuse is an intermediate with the same definition, not two calls that happen to carry the same name.

### 估计量的边界：早停与流式统计量 / Estimator boundaries: early stopping and streaming statistics

Some quantities cannot be shared without changing the estimator, and these boundaries are more informative than the speed-ups. GRNBoost2 uses an early-stopping window of the same length on both sides, but the original averages the loss difference of adjacent rounds on their own out-of-bag samples, whereas the rewrite averages the drop in mean squared error of the current tree on its own out-of-bag cells [27]. The sequence being read has changed, so the rewrite fits a different ensemble; the two time ratios that were measured for it describe different inputs and cannot stand in for one another. CellOracle meets a boundary of the same kind when coefficient statistics are accumulated in a stream, where constant coefficients and very large finite coefficients can change the result through summation order or overflow in the sum of squares; the implementation keeps the original order of the means and returns the affected targets to the original statistics path [17]. In both cases the window length and the quantity inside the window have to agree before a shorter time can be called a faster evaluation of the same estimator.

### 结果所要求的报告约定 / Reporting conventions that the results force

Three conventions follow from the measurements rather than from principle. First, a speed-up has to name the timing layer. Scoring kernel time and process wall time are different intervals, and request R5 has a kernel-time ratio of 0.88 with a process wall-time ratio of 1.34; the two layers disagree in direction on the same request, so "faster" is not a complete statement. Second, a fold holds only inside its baseline, its scale and its thread configuration: Table 9 is kernel time at a thread limit of 1, Figure 8 is the published README ladder, and the cross-machine comparison gives Fast every logical core while limiting the original arm to one except for the two scTenifold packages. The seconds from those three settings are not comparable, and 6 of 22 ladders are original-faster within the first of them. Third, a fold is not a monotone property of the algebra, the processor generation or the core count: the correlation between the time ratio and the logical-core count takes both signs across algorithms, and the same processor under two operating systems reverses the direction of CellOracle.

### 能够核对的与不能核对的 / What can and cannot be checked

The evidence supports one claim about planning and not a second. The five requests show that a plan supplied with a skill naming the shared steps executes the shared entry, and that the instrumented counts record the repeated mean, variance, standardisation and sort as merged (Tables 10 and 11). Whether a planner would have discovered that sharing without the skill was not tested, because the model identifier, the request texts, the skill text and the generated plans are not part of the released record; the planning result is therefore a statement about execution, not about discovery [8,9,10].

The condition that a later method has to satisfy can nevertheless be stated, and it is the same condition that was applied here. Name the quantities the published formula reads. Compute a repeated preparation once, and only when the inputs, parameters and statistical definitions agree. Keep the published Scanpy or Seurat call. Require the output to agree within a tolerance fixed in advance. A model defined by its weights can keep an exact path and a fast path side by side [45,46,47,48]; the object here is a published formula rather than a trained network, and the formula is not altered. Biological interpretation remains with the original method and its documented conditions of use.

## 局限 / Limitations

上面的结果有七条界限。

Seven limits qualify the results above.

**重复。** 许多条目是单次测量，或三次的中位数。表 7 每侧只记一次。scTenifoldNet 的特征值消融是 2,000 基因上的单次运行，其等价性核对用的是 40 基因的例子。14 种机型配置除 arm64 Mac 外都只测一次。除非给出逐次数值，条目不带置信区间。

**Replication.** Many entries are single measurements or medians of three. Table 7 records one measurement per side, the scTenifoldNet eigenvalue ablation is a single run at 2,000 genes whose equivalence check uses a 40-gene example, and each of the 14 machine configurations was measured once except the arm64 Mac. No entry is accompanied by a confidence interval unless the per-replicate values are given.

**规划证据。** 模型标识、五项请求原文、技能原文和生成的计划不在仓库中，也不另行发布。因此关于智能体规划的主张只限于共享入口的执行，不能延伸到没有该技能时会不会发现这种共享。

**Planning evidence.** The model identifier, the five request texts, the skill text and the generated plans are not in the repository and are not released separately, so the claim about agent planning is limited to the execution of the shared entry points and cannot be extended to whether the sharing would have been found unaided.

**数据可用性。** 支撑表 10、表 11 和图 9 的自测肺腺癌切片保存在测量机上，路径见材料与方法，SHA-256 摘要记在仓库 README 中。它没有公开编号，因此这些结果不能只凭已发布材料复现。

**Data availability.** The in-house LUAD slice that supports Tables 10 and 11 and Figure 9 is archived on the measurement host at the paths given in Materials and methods, with its SHA-256 digest recorded in the repository README; it has no public accession, so those results cannot be reproduced from the released material alone.

**未经核实的输入维度。** arm64 Mac 的记录有档位标签，但没有完整的输入维度记录。该机给出了两条 scTenifoldNet 比值，以及最高的 scTenifoldKnk 比值，也就是这里报告的最大数值。

**Unverified input dimensions.** The arm64 Mac records carry tier labels but not complete input-dimension records, and that machine supplies the two scTenifoldNet ratios and the highest scTenifoldKnk ratio, which are the largest values reported here.

**跨越 1 的位置。** 规模检验里报告的跨越 1，来自一台机器、线程上限为 1 的测量；跨机型时 CellOracle 的方向并不稳定。

**Crossing points.** The crossings of 1 reported in the scaling tests come from one machine at a thread limit of 1; across machines the direction of CellOracle is not stable.

**表与表之间不能对照。** 图 3、表 9 和跨机型表使用不同的输入和不同的计时协议，它们的秒数和倍数不能互相比较。

**Cross-table comparability.** Figure 3, Table 9 and the cross-machine table use different inputs and different timing protocols, and their seconds and folds cannot be compared with each other.

**覆盖范围。** 比较覆盖 22 条算法阶梯和方法中列出的输入，不延伸到单细胞分析的其他阶段，例如比对、整合、差异表达或轨迹推断，也不包括共享步骤本来就只求值一次的方法。

**Coverage.** The comparison covers 22 algorithm ladders and the inputs listed in the methods, and does not extend to other stages of single-cell analysis such as alignment, integration, differential expression or trajectory inference, nor to methods whose shared steps are already single evaluations.

## 结论 / Conclusion

把基因集评分、调控活性估计和网络分析用在同一张表达矩阵上，会重算定义相同的准备，并保留已发表公式从不读取的中间数组。这两类开销可以在不改变任何已发表估计量的情况下去掉。我们把可以去掉的工作分成四类，用到 22 项已发表的评分与网络任务上，并加了一层：当输入、参数和统计定义一致时，跨方法共享一份中间结果。在两侧都完成的最大一档上，22 条阶梯中有 16 条改写更快，比值从 1.03 到 156，另外 6 条更慢，其中一条评价的是不同的估计量。跨方法共享比单方法改写换来的时间更少，所测组合为 1.10 到 1.53，但去掉的内存更多：在 10,000 基因切片上，峰值常驻内存降低 46.5%，进入全量排序的向量从 2,400 减到 800。因此这里的加速始终要写在某一基线、某一规模和某一线程配置之内，并写明计时的是哪一层。能够推广的不是倍数，而是复用的单位：定义相同的中间结果，并且只在不改变每个估计量自身规则的条件下共享。

Gene-set scoring, regulatory-activity estimation and network analysis applied to one expression matrix recompute preparations that share a single definition, and retain intermediate arrays that the published formula never reads. Those two costs can be removed without changing any published estimator. We grouped the removable work into four classes, applied them to 22 published scoring and network tasks, and added a layer that shares an intermediate across methods when the inputs, parameters and statistical definitions agree. The rewritten implementations are faster at the largest commonly completed rung on 16 of the 22 ladders, with ratios from 1.03 to 156, and are slower on the other 6, one of which evaluates a different estimator. Cross-method sharing buys less time than per-method rewriting, 1.10 to 1.53 on the combinations measured, but removes more memory: on the 10,000-gene slice it cuts peak resident memory by 46.5% while reducing the vectors entering a full sort from 2,400 to 800. A speed-up in this setting is therefore always stated inside a baseline, a scale and a thread configuration, and always with the timing layer named. What generalises is not the fold but the unit of reuse: an intermediate result with the same definition, shared only under conditions that leave every estimator's own rules intact.

## 数据与代码可用性 / Data and code availability

代码、图件和工作簿在仓库 https://github.com/E1-Exploer/Fast-algorithms 。写作时该仓库为私有，发表时公开；审稿期间，编辑和审稿人可向通讯作者索取访问。智能体调用所用的模型版本、请求全文、技能原文和生成的计划不在该仓库中，也不另行发布。计时存档的路径见材料与方法，不在该仓库中。

The code, the figures and the workbooks are in the repository https://github.com/E1-Exploer/Fast-algorithms. The repository is private at the time of writing and will be made public on publication; during review, editors and reviewers can request access from the corresponding authors. The model version, the full request text, the skill text and the generated plans used for the agent calls are not in the repository and are not released separately. The paths of the timing archive are given in Materials and methods and are not in the repository.

下面各条按正文中图的出现顺序给出数据对象和获取途径。GSE131907 可从 GEO 获取。自测肺腺癌的计时存档不在仓库中；路径见材料与方法，SHA-256 摘要在仓库 README 中。

The entries below follow the order of the figures in the text and give the data object and where to obtain it. GSE131907 is available from GEO. The in-house LUAD timing archive is not in the repository; its paths are given in Materials and methods and its SHA-256 digest in the repository README.

**Figure 1.** The data object is the schematic of cross-method sharing and of where the four optimisations sit. It contains no expression matrix. The files are `manuscript/figures/fig1_workflow.png` and `manuscript/figures/fig1_workflow.pptx`.

**Figure 2.** The data object is the four-slide operator figure. The file is `manuscript/figures/fig2_operators.pptx`, with `fig2_operators.png` and `fig2_operators.pdf` in the same directory.

**Figure 3.** The data object is the time ratio and the memory ratio of each task. The workbook is `manuscript/data/fig3_time_memory.xlsx`, and the figure file is `manuscript/figures/fig3_time_memory.png`. The expression subsets come from 10x Genomics peripheral-blood mononuclear cells [31], the stimulated peripheral-blood mononuclear cells of Kang et al. [32], the ovarian CD4 T-cell file `OV_scRNAseq_CD4.h5ad` (Zenodo 10.5281/zenodo.18520356), GSE39582, GSE17536, and the in-house lung adenocarcinoma dataset. The singscore and GSVA z-score results at thread limits of 1, 4 and 16 are in `manuscript/data/supplement_threads_singscore_gsva.xlsx`.

**Figure 4.** The data object is which of the four optimisations each computational step uses. The workbook is `manuscript/data/fig4_operator_occupancy.xlsx`, and the figure file is `manuscript/figures/fig4_operator_occupancy.png`.

**Figure 5.** The data object is the kernel time of the ablations. The workbook is `manuscript/data/fig5_ablation.xlsx`, and the figure file is `manuscript/figures/fig5_ablation.png`. singscore and PAGODA2 use the PBMC 800×2,000 slice of the pbmc3k dataset [31].

**Figure S1.** The data object is the six-class composition of original kernel-window time. The workbook is `manuscript/data/figS1_e3_profile.xlsx`, and the figure file is `manuscript/figures/figS1_e3_profile.png`. The input is the profile at a thread limit of 1 on 800×2,000 with Hallmark.

**Figure 6.** The data object is the output difference on the measured inputs. The workbook is `manuscript/data/fig6_error.xlsx`, and the figure file is `manuscript/figures/fig6_error.png`. The CSOmap TPM and ligand–receptor tables are those of [21].

**Figure 7.** The data object is the kernel time of each rung on the synthetic scaling ladders. The workbook is `manuscript/data/fig7_scale.xlsx`, and the figure file is `manuscript/figures/fig7_scale.png`. The ladders use synthetic input under seed 21.

**Figure 8.** The data object is the historical cell-by-gene table in the scTenifoldNet and scTenifoldKnk READMEs. The workbook is `manuscript/data/fig8_tenifold_readme.xlsx`, and the figure file is `manuscript/figures/fig8_tenifold_readme.png`. The numbers are taken from those two READMEs in the repository above.

**Figure 9.** The data object is the scoring kernel time and peak memory on the in-house lung adenocarcinoma 800×2,000 slice. It excludes model inference and tool dispatch. The workbook is `manuscript/data/fig9_agent_e2e.xlsx`, which is Table 10. The figure file is `manuscript/figures/fig9_agent_e2e.png`. This lung adenocarcinoma dataset is released with a later article.

**Table 11.** The data object is the process wall time of the same five requests. The workbook is `manuscript/data/table11_agent_process_wall.xlsx`. A and B were newly measured with `/usr/bin/time -v`. C is the Elapsed time of the original runs. Model inference is excluded. The R3 entry for C excludes the neighbour graph.

**Figure 10.** The data object is the large-tier direction in Table S4 and, for the nine algorithms with usable records from multiple machines, each machine's Fast runtime divided by the shortest Fast runtime for that algorithm at the same tier. The workbook is `manuscript/data/fig10_cross_machine.xlsx`, and the figure file is `manuscript/figures/fig10_cross_machine.png`. The numbers are taken from `manuscript/data/table_S4_cross_machine.xlsx`. No new measurement was added.

**Table S4.** The data object is the per-machine direction and timing record, including the tier labels and the reduced-tier labels discussed in the reproducibility section. The workbook is `manuscript/data/table_S4_cross_machine.xlsx`. GSE131907, used in Tables 4 to 7, is available from GEO. The in-house LUAD slice is not yet deposited.

## 致谢 / Acknowledgements

感谢 SpeedAI 提供本研究所用的计算资源。

We thank SpeedAI for providing the computational resources used in this study.

## 参考文献 / References

1. Svensson V, Vento-Tormo R, Teichmann SA. Exponential scaling of single-cell RNA-seq in the past decade. Nat Protoc. 2018;13:599–604. doi:10.1038/nprot.2017.149.

2. Svensson V, da Veiga Beltrame E, Pachter L. A curated database reveals trends in single-cell transcriptomics. Database (Oxford). 2020;2020:baaa073. doi:10.1093/database/baaa073.

3. CZI Cell Science Program, Abdulla S, Aevermann B, et al. CZ CELLxGENE Discover: a single-cell data platform for scalable exploration, analysis and modeling of aggregated data. Nucleic Acids Res. 2025;53(D1):D886–D900. doi:10.1093/nar/gkae1142.

4. Lähnemann D, Köster J, Szczurek E, et al. Eleven grand challenges in single-cell data science. Genome Biol. 2020;21:31. doi:10.1186/s13059-020-1926-6.

5. Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. Genome Biol. 2018. doi:10.1186/s13059-017-1382-0.

6. Amezquita RA, Lun ATL, Becht E, Carey VJ, Carpp LN, Geistlinger L, et al. Orchestrating single-cell analysis with Bioconductor. Nat Methods. 2020;17:137–145. doi:10.1038/s41592-019-0654-x.

7. Stuart T, Butler A, Hoffman P, Hafemeister C, Papalexi E, Mauck WM, et al. Comprehensive integration of single-cell data. Cell. 2019;177:1888–1902.e21. doi:10.1016/j.cell.2019.05.031.

8. Workman K, Yang Z, Muralidharan H, Abdulali A, Le H. scBench: evaluating AI agents on single-cell RNA-seq analysis. arXiv. 2026. doi:10.48550/arXiv.2602.09063.

9. Liu Y, Zhou L, Du X, He R, Zhang X, Shen R, et al. Benchmarking LLM-based agents for single-cell omics analysis. Genome Biol. 2026;27:123. doi:10.1186/s13059-026-03998-z.

10. Diks I, Yang Z, Banerjee A, Proctor T, Workman K. scBench-Long: verifiable benchmarking of long-horizon single-cell biology. LatchBio. 2026. https://latch.bio/scbench-long. Accessed 2026 Oct 9.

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

39. Reuters. TrendForce sees chip prices surging 90–95% in Q1 from previous quarter. 2026 Feb 2. https://www.reuters.com/technology/trendforce-sees-chip-prices-surging-90-95-q1-previous-quarter-2026-02-02/. Accessed 2026 Sep 28.

40. TrendForce. Memory price outlook for 1Q26 sharply upgraded; QoQ increases of all product categories to hit record highs. 2026 Feb 2. https://www.trendforce.com/presscenter/news/20260202-12911.html. Accessed 2026 Sep 28.

41. IDC. PC market enters volatile territory as memory shortage persists through 2027. 2026 Jun 2. https://www.idc.com/resource-center/blog/pc-market-enters-volatile-territory-as-memory-shortage-persists-through-2027/. Accessed 2026 Sep 28.

42. TrendForce. Improved CPU supply narrows 2026 global notebook shipment decline to 9.4%, but brands still face heavy cost pressure. 2026 Sep 4. https://www.trendforce.com/presscenter/news/20260904-13217.html. Accessed 2026 Sep 28.

43. Fisher RA. On the mathematical foundations of theoretical statistics. Philos Trans R Soc Lond A. 1922;222:309–368. doi:10.1098/rsta.1922.0009.

44. Gray J, Chaudhuri S, Bosworth A, et al. Data cube: a relational aggregation operator generalizing group-by, cross-tab, and sub-totals. Data Min Knowl Discov. 1997;1:29–53. doi:10.1023/A:1009726021843.

45. Jumper J, Evans R, Pritzel A, Green T, Figurnov M, Ronneberger O, et al. Highly accurate protein structure prediction with AlphaFold. Nature. 2021;596:583–589. doi:10.1038/s41586-021-03819-2.

46. Abramson J, Adler J, Dunger J, Evans R, Green T, Pritzel A, et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. Nature. 2024;630:493–500. doi:10.1038/s41586-024-07487-w.

47. Passaro S, Corso G, Wohlwend J, Reveiz M, Thaler S, Somnath VR, et al. Boltz-2: towards accurate and efficient binding affinity prediction. bioRxiv. 2025. doi:10.1101/2025.06.14.659707.

48. Claude Science, Shuai R, Badkundri R, Fan V, Fatras K, Jarosch L, Shanehsazzadeh A. How Claude is uplifting biomolecular modeling. Anthropic technical report. 2026 Sep 17 (updated 2026 Sep 21). https://www.anthropic.com/research/claude-uplifts-biomolecular-modeling. Accessed 2026 Sep 28.

49. Subramanian A, Tamayo P, Mootha VK, Mukherjee S, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. Proc Natl Acad Sci U S A. 2005;102:15545–15550. doi:10.1073/pnas.0506580102.

50. Barbie DA, Tamayo P, Boehm JS, Kim SY, Moody SE, Dunn IF, et al. Systematic RNA interference reveals that oncogenic KRAS-driven cancers require TBK1. Nature. 2009;462:108–112. doi:10.1038/nature08460.

51. Tomfohr J, Lu J, Kepler TB. Pathway level analysis of gene expression using singular value decomposition. BMC Bioinformatics. 2005;6:225. doi:10.1186/1471-2105-6-225.

52. Tirosh I, Izar B, Prakadan SM, et al. Dissecting the multicellular ecosystem of metastatic melanoma by single-cell RNA-seq. Science. 2016;352:189–196. doi:10.1126/science.aad0501.

53. Boutsidis C, Gallopoulos E. SVD based initialization: a head start for nonnegative matrix factorization. Pattern Recognition. 2008;41:1350–1362. doi:10.1016/j.patcog.2007.09.010.

54. Baglama J, Reichel L. Augmented implicitly restarted Lanczos bidiagonalization methods. SIAM J Sci Comput. 2005;27:19–42. doi:10.1137/04060593X.

55. Geary RC. The contiguity ratio and statistical mapping. The Incorporated Statistician. 1954;5(3):115. doi:10.2307/2986645.
