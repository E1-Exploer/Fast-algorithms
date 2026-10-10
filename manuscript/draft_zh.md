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

单细胞分析把基因集评分、调控活性估计和网络分析用在同一张表达矩阵上。定义相同的准备会按方法和基因集重算，公式不读取的中间数组也被整份保留，算力与内存都随矩阵规模上升。本文提出 scLazy，以公式实际读取的量为计算单位，用批量计算、只保留公式所读取的汇总量、流式与分块和中间结果复用，比较各算法的官方实现与原算法名-Fast。图 3 的 16 项中，15 项估计量不变且 Fast 更快，核时间比为 1.27–226，这 15 项中位数的中位数为 29.3；226 是 AUCell 评分步骤在一个数据集上的值。PAGODA2 的 irlba 估计量未变，中位时间比为 0.26。22 条规模阶梯上，两侧都完成的最大一档有 16 条更快，比为 1.03–156。GRNBoost2 改变了早停所读的量，其时间比不是速度比较。10,000 基因上的排序共享使峰值常驻内存降低 46.5%。所省下的算力与内存，降低大规模单细胞分析的门槛，也使智能体自动编排的分析能够在合理的经济与时间成本下跑完。

Single-cell analysis applies gene-set scoring, regulatory-activity estimation and network analysis to one expression matrix. Preparations that share a definition are recomputed per method and per gene set, and intermediate arrays that the formula does not read are retained in full, so computing and memory both grow with the matrix. Here we present scLazy. It takes the quantity the formula reads as the unit of computation and compares each official implementation with the version named as the original algorithm name followed by ‘Fast’, using batched computation, retention of only the summaries a formula reads, streaming and blocking, and reuse of intermediate results. On 15 of the 16 Figure 3 tasks the estimator is unchanged and Fast is faster, with kernel-time ratios of 1.27–226 (median of those 15 task medians, 29.3); 226 is the AUCell scoring step on one dataset. The PAGODA2 irlba path leaves the estimator unchanged and has a median ratio of 0.26. On the scale ladders, Fast is faster on 16 of 22 at the largest rung finished by both sides (1.03–156). GRNBoost2 changes the quantity inside the early-stopping window, so its time ratio is not a speed comparison. Sharing the ranking at 10,000 genes lowers peak resident memory by 46.5%. The computing and memory thus saved lower the threshold for large-scale single-cell analysis, and allow an analysis assembled automatically by an agent to run to completion at a reasonable economic and time cost.

**关键词：** scLazy；单细胞转录组；基因集评分；批量计算；分块算法；中间结果复用

**Keywords:** scLazy; single-cell transcriptomics; gene-set scoring; batched computation; blocked algorithms; intermediate-result reuse

## 引言 / Introduction

单细胞分析通常在同一张表达矩阵上接连做基因集评分、调控活性估计和网络分析。这些方法各自发表、各自实现，定义相同的准备会按基因集、按方法重算，公式不读取的中间数组也被整份保留。单次实验可测定的细胞数在十年里指数增长；到 2020 年，已发表的单细胞转录组研究超过 1,000 项，2025 年社区数据中的不重复细胞超过 9,300 万，规模仍会扩大 [1,2,3,4]。峰值常驻内存随所保留的中间数组增大。再增加内存只是把同一笔开销换一个地方支付，去不掉重复计算。内存价格的上涨使这笔开销更贵 [39,40,41,42]。

Single-cell analysis routinely chains gene-set scoring, regulatory-activity estimation and network analysis on one expression matrix. Because the methods were published and implemented separately, a preparation with one definition is recomputed per gene set and per method, and intermediate arrays that the formula does not read are retained in full. The number of cells measurable in one experiment grew exponentially over a decade; by 2020 more than 1,000 single-cell transcriptomic studies had been published, and in 2025 community datasets held more than 93 million unique cells, with experiment size still increasing [1,2,3,4]. Peak resident memory scales with the intermediate arrays that are kept. Adding memory only pays the same cost in another place. It does not remove the repetition. Rising memory prices make that cost harder to bear [39,40,41,42].

在这些已发表实现内部，两类开销占主要部分。一类是定义相同、却按基因集或按方法重复的准备：同一细胞中的表达排序会被多个基因集再读一次，同一套基因均值和方差会被多个评分再算一次。另一类是公式只读取计数、和或方差，实现却保存整份中间数组。去掉任何一类开销，都必须使已发表估计量保持不变。

Within these published implementations, two costs dominate. One is preparation that has the same definition but is repeated per gene set or per method: the expression ranking in one cell is read again by several gene sets, and one set of gene means and variances is recomputed by several scores. The other is an implementation that stores a full intermediate array when the formula reads only a count, a sum or a variance. Removing either cost has to leave the published estimator unchanged.

被重复计算的量正是已发表公式所写明的那些量，后面的方法还会再读。AUCell、ssGSEA 和 aREA 可以共用一次表达排序，再各自恢复并列秩 [12,13,49,50]。AddModuleScore、GSVA 的 z-score 与 PLAGE，以及 VAM，可以共用一次均值、一次方差和一次标准化 [7,11,24,51,52]。多列得分接到同一张 VISION 图时，可以共用该图的权重与度 [15]。复用的单位是定义相同的中间结果。它可以在后续方法运行前算好，Scanpy 或 Seurat 的调用仍然保留 [5,7]。

The quantities that are recomputed are exactly those named in the published formulas, and later methods read them again. AUCell, ssGSEA and aREA can share one expression ranking and then restore their own tie ranks [12,13,49,50]. AddModuleScore, the GSVA z-score and PLAGE, and VAM can share one mean, one variance and one standardisation [7,11,24,51,52]. When several score columns are joined to one VISION graph, they can share that graph's weights and degrees [15]. The unit of reuse is an intermediate result with the same definition. It can be computed before the later methods run, and the Scanpy or Seurat call can stay [5,7].

这里比较的实现都没有使用这个单位：共享准备仍按基因集或按方法各算一次。线程级并行不在本文范围内；图 3 所报告的主对照把线程上限设为 1。改变早停评价量的改写对应的是另一个估计量，GRNBoost2 属于这一类 [27]。语言智能体已经用于编写并运行这些调用 [8,9,10]。一次只调用一个方法，准备仍会重做。本文能够核对的是：技能写明哪些步骤定义相同，条件 B 执行共享入口，插桩计数显示重复的均值、方差、标准化和排序被合并。计划者在没有这项技能时会不会自行发现这种共享，本文不作评价；这一界限写在讨论中。

None of the implementations compared here exploits this unit: each recomputes the shared preparation once per gene set or per method. Thread-level parallelism lies outside the scope of this work; the main comparison reported in Figure 3 was run with a thread limit of 1. A rewrite that changes the early-stopping quantity fits a different estimator, and GRNBoost2 is in that class [27]. Language agents are already used to write and run these calls [8,9,10]. Calls issued one method at a time still repeat the preparation. What this paper can check is that the skill states which steps share a definition, that condition B executes the shared entry, and that instrumented counts show the repeated mean, variance, standardisation and sort were merged. Whether a planner would have found that sharing unaided is not evaluated here; this boundary is stated in the Discussion.

这里提出 scLazy。在单个方法内部，它用批量计算、只保留公式所读取的汇总量、流式与分块，以及中间结果复用来组织求值。这些优化随后进入跨方法的组合计算，形成可以共享中间结果的工作流。统计量、排序和网络准备只在输入、参数和统计定义兼容时共享，每个方法保留自己的并列秩处理和汇总规则。

Here we present scLazy. Inside one method, it organises evaluation by batched computation, retention of only the summaries a formula reads, streaming and blocking, and reuse of intermediate results. These optimisations then enter combined computation across methods, in a workflow that can share intermediate results. Statistics, rankings and network preparation are shared only when the inputs, parameters and statistical definitions are compatible, and each method keeps its own tie handling and aggregation rules.

在 320 个基因、线程上限为 1 时，scTenifoldNet 为 71.61 倍（150.353 秒降至 2.0997 秒），scTenifoldKnk 为 59.93 倍（75.4620 秒降至 1.2591 秒）[29,30]。在 7,500 个细胞 × 5,000 个基因上，Net 从 36,960 秒降至 122.1 秒，Knk 从 36,927 秒降至 18.65 秒；这两条把各包 README 中发表的原始时间与本地 Fast 测量合在一起。以 scTenifoldKnk 为例，其 README 历史表中官方一侧的最大一档是 7,500 个细胞 × 7,500 个基因，发表的原始时间为 616.12 分钟，本地 Fast 为 43.92 秒。这一档上省下的是十余小时的等待，科学家可以把这段时间用于随后的分析。图 3 里估计量不变且 Fast 更快的比较，核时间比为 1.27 倍至 226 倍。PAGODA2 的 `irlba` 路径包括在图 3 中；其中位时间比为 0.26，因此原始一侧更快 [25]。在规模阶梯两侧都完成的最大一档上，22 条中有 6 条是原始实现更快，其中 GRNBoost2 使用了不同的早停评价量 [27]。10,000 个基因上的跨方法共享把全量排序从 2,400 次减到 800 次。五项请求都执行了共享入口。评分核时间与进程墙钟时间是两层计时。后者从工作进程启动算到在已保存切片上写出结果，不含模型推理和工具调度。贡献在于这些已发表方法如何被求值，而不是一种新的生物学检测。

At 320 genes and a thread limit of 1, scTenifoldNet is 71.61-fold (150.353 s to 2.0997 s) and scTenifoldKnk is 59.93-fold (75.4620 s to 1.2591 s) [29,30]. At 7,500 cells × 5,000 genes, Net falls from 36,960 s to 122.1 s and Knk from 36,927 s to 18.65 s; these two entries combine the original times published in the package READMEs with local Fast measurements. For scTenifoldKnk, the largest rung on the official side of that historical table is 7,500 cells × 7,500 genes: the published original time is 616.12 min and the local Fast time is 43.92 s. The time saved at that rung is a wait of a little over 10 hours, which a scientist can spend on the analysis that follows. In Figure 3, where the estimator is unchanged and Fast is faster, the kernel-time ratios run from 1.27-fold to 226-fold. The PAGODA2 `irlba` path is included in Figure 3; its median time ratio is 0.26, so the original side is faster [25]. At the largest rung completed on both sides of the scale ladders, 6 of 22 are original-faster, and GRNBoost2 among them uses a different early-stopping quantity [27]. Cross-method sharing at 10,000 genes reduces full sorts from 2,400 to 800. On the five requests, the shared entry was executed. Scoring kernel time and process wall time are two layers of timing. The latter runs from worker-process start to result writing on a saved slice, and excludes model inference and tool dispatch. The contribution is how these published methods are evaluated, not a new biological assay.

可共享的中间结果分成四类，每一类成立的条件见表 1。22 条评分与网络阶梯里，除 GRNBoost2 外，估计量是否不变按比较前固定的容差判定（图 3、图 6、图 7）。GENIE3 和 NicheNet 多配体森林用秩相关，不用逐元素误差。10,000 基因上的跨方法共享把进入全量排序的向量从 2,400 减到 800，峰值常驻内存降低 46.5%（表 4）。五项请求把评分核时间与进程墙钟时间分开，其中一项两层方向相反（扩展数据表 10、表 11）。

The intermediates that can be shared fall into four classes, with the conditions for each in Table 1. Across the 22 scoring and network ladders, whether the estimator is unchanged is judged by a tolerance fixed before the comparison, except for GRNBoost2 (Figures 3, 6 and 7). GENIE3 and the NicheNet multi-ligand forest are compared by rank correlation, not element by element. On the 10,000-gene slice, cross-method sharing reduces the vectors entering a full sort from 2,400 to 800 and lowers peak resident memory by 46.5% (Table 4). Five requests separate scoring kernel time from process wall time, and on one request the two layers disagree in direction (Extended Data Table 10 and Table 11).

## 结果 / Results

本节的主对照比较各算法的官方实现与其 Fast 版本。第二轮和第三轮比较的是同一算法的不同 Fast 版本。正文结论由图 3、图 5、图 6、图 7、图 9 与表 1、表 4、表 9、表 11 承载。同语言转写、第二轮、第三轮、单包版本更新和逐机记录仍全文保留，供核对，不并入上述倍数。

The main comparisons in this section place each algorithm's official implementation against its Fast version. The second and third rounds compare Fast versions of the same algorithm. The claims in the main text are carried by Figures 3, 5, 6, 7 and 9 and by Tables 1, 4, 9 and 11. The same-language transcription, the second and third rounds, the within-package updates and the per-machine records remain in full so the numbers can be checked; they are not folded into those ratios. This section follows the two levels in Figure 1. The time and memory comparison, the operator ablation and the single-package updates look at optimisation inside a method. Cross-method sharing looks at reuse between methods.

### 运行时间与内存比较 / Runtime and memory comparisons

Figure 3 summarises the time and memory ratios of each task across all datasets. The end of each bar is the median across datasets. The line segment is the minimum and the maximum. A task with one dataset has no line, and the end of the bar is that dataset's ratio. The horizontal axis is logarithmic. The vertical line is 1×. To the right, the rewrite is faster or uses less peak memory.

Figure 3 contains two results that are not read as “rewrite faster”. GRNBoost2 is left out because its early-stopping quantity differs from the original version. The PAGODA2 `irlba` path is included. Its median time ratio is 0.26 (0.24–0.28), so the original side is shorter. On the other 15 tasks the estimator is unchanged and the kernel time is shorter. The medians of those 15 tasks run from 1.27 (NicheNet, `single=FALSE`) to 197 (AUCell); the median of the 15 task medians is 29.3. The value 226 is the AUCell maximum on one dataset, and 168 is the other AUCell dataset. Further dataset-level ratios include 82.9 (NicheNet, `single=TRUE`), 61.2 (the full CellOracle `Net`) and 3.63 (Brunet). All of these are Protocol 1 values on the slices listed in the data section. The NicheNet `single=FALSE` entry changes direction on the synthetic gene ladder of the scaling tests, for the reason given in Section scaling tests; the two results belong to different inputs. The two AUCell speedups cannot be explained by a high proportion of reusable preparation time; this proportion is zero in Figure S1. The main-comparison timing excludes ranking generation. Of the kernel window, 70.70% is within-set sorting inside the recovery-AUC formula. The scale effect is visible on a single matrix. Replacing the Hallmark sets of the PBMC slice with 154 KEGG sets raises the original median from 2.725 s to 7.307 s. The rewrite moves only from 0.094 s to 0.101 s, and the ratio rises from 29.0 to 72.6. Both ratios are formed from the unrounded medians, so recomputing them from the rounded values shown here gives a slightly different figure for the KEGG case (72.35 in place of 72.6). The Fast version's preparation cost barely grows with the number of sets. GRNBoost2 has a time ratio of 1.83 on an 80×40 PBMC subset and 0.0090 on the 5,000-cell scale ladder (original 3.8868 s, rewrite 432.245 s). The two values belong to different inputs and are not comparable with each other.

Figure 3B includes only tasks for which both sides recorded peak resident set size (RSS). The memory figures include the interpreter. The memory ratios do not follow the time ratios. For tasks that materialise a whole intermediate array, the cross-dataset median memory ratios include singscore 6.55, GSVA z-score 14.9 and the NicheNet multi-ligand forest 6.71. The GSVA z-score minimum is 14.8. CellOracle does not materialise a large array, and both sides are about 1.00. The memory gain comes from no longer keeping the intermediate arrays. NicheNet with `single=TRUE` has no paired peak memory, so it appears only in the time ratios.

The main comparison always ran Fast first and the original version second, so run order is a possible confound. A sensitivity experiment randomised it: for each of three tasks, five fresh process pairs were run on the PBMC slice, with the order of the two arms randomised under seed 21. The median ratios were 36.25, 63.88 and 168.71, and the lower bounds of the percentile bootstrap 95% intervals are 32.81 for singscore, 53.61 for GSVA z-score and 146.25 for AUCell.

Taken over the five pairs, Fast was faster on each of the three tasks. Taken pair by pair, however, the original arm was shorter in some original-first pairs and in some Fast-first pairs, so the direction is not unanimous, and the dispersion comes mainly from the original arm. There is no pattern in which running Fast first systematically slows the original arm. This group was measured in a different session from the main comparison; the main-comparison records and Figure 3 are unchanged.

Several further groups are reported on their own and are not merged into Figure 3. The comparison at thread limits of 1, 4 and 16 covers singscore and GSVA z-score on two subsets only. The rewrite's time barely changes across the three thread limits, whereas the original GSVA z-score time rises with the limit. The earlier synthetic wall-clock runs for CellChat and WGCNA set the rewrite's thread limit to 16 [19,28]. In both, the advantage grows with scale, and the output matches the original side. The maximum absolute difference in CellChat communication probability is 1.67×10^-16. The maximum absolute error of the WGCNA topological overlap matrix is 0. In a separate comparison of two rewrite versions, switching to blocked counting cuts cold-start peak memory by 85.7%. A cold start here is a newly launched process that has not yet executed the kernel, and its peak RSS includes the import; a warm start is a later repeat inside the same process. The 85.7% figure compares the two versions' cold-start peak RSS and is not the median of seven warm runs in one process.

Figure 3. Single-threaded time and memory ratios

### 同语言转写：一次未能把语言与算法分开的分解 / Same-language transcription: an attempted decomposition that does not separate language from algorithm

The ratios of the main comparison mix two differences at once, because the baseline is written in R and the comparator in Python. This section asks whether the two can be separated, and concludes that they cannot be separated with the measurements available. It is therefore reported as a negative result rather than as a speed-up.

To probe the split, a pure-Python transcription (`naive-py`) was written for the same PBMC slice (800 cells × 2,000 genes, Hallmark, thread limit 1). It does not call the Fast sharing or reuse paths. Each gene set is re-sorted or re-standardised, and the full intermediate arrays are kept. Its output matches Fast element by element (maximum absolute difference 0). The original GSVA z-score implementation standardises once, with `t(scale(t(X)))` before the set loop. The transcription, by contrast, re-standardises once per gene set.

**Extended Data Table 5. Same-language time ratios.**

| Task | Original R (s) | naive-py (s) | Fast (s) | R_naive | R_algo | R_total | Product relative error |
| --- | --- | --- | --- | --- | --- | --- | --- |
| singscore | 2.725 | 2.6940 | 0.0941 | 1.01 | 28.6 | 29.0 | 1.2×10^-16 |
| GSVA z-score | 0.959 | 0.2982 | 0.0213 | 3.22 | 14.0 | 45.0 | 0 |

Extended Data Table 5 does not separate the language difference from the algorithm difference. `naive-py` re-sorts or re-standardises per set, so `R_naive` is not a transcription that keeps the steps unchanged. The AUCell original arm reads a pre-generated ranking, and 226 and 168 are the kernel-time ratios of the scoring step.

### 优化的使用与消融实验 / Optimisation use and ablation experiments

Figure 4 marks which optimisations each computational step uses. A filled entry means the optimisation is used. A blank entry means it is not. The four columns are batched computation, retaining only the summary quantities a formula reads, streaming and blocking, and reuse of intermediate results. An entry records use only. It does not encode time or memory.

Figure 4. The four optimisation classes used by each computational step

Figure 5 is divided by algorithm. Dark bars are the path with the optimisation on. Light bars of the same colour are the path with that step off. The ablations compare Fast with one step on or off. singscore takes 3.095 s with `share_ranks=False` and 0.094 s with the shared ranking. These two figures are an ablation of the Fast code alone. The 2.725 s original R baseline quoted in Extended Data Table 5 and Figure 3 is a different baseline, so the two ratios that follow from them (32.9 and 29.0) are not in conflict. Reusing one subexpression across several objects removes repeated work. For NNDSVD, initialisation previously required one factorisation per rank (ranks 4, 8 and 12 in Figure 5); batching these into a single Gram computation removes two of the three factorisations, an instance of class A. When the step is already cheap, sharing changes the time only a little. The 2,000-gene scTenifoldNet result is a single run: 13.5 s on the secular path and 7,914 s for direct singular value decomposition [29,30]. The comparison is between two eigenvalue algorithms, and equivalence was checked on a 40-gene example. This comparison is a single run at 2,000 genes and its equivalence check is two orders of magnitude smaller than the timed input, so the resulting 586-fold ratio is indicative rather than a statistical estimate.

Figure 5. Kernel time of the operator ablations

To see where the time is spent, the original implementations were profiled (Figure S1; details in Extended Data Tables 1–3). Inside the kernel window at a thread limit of 1 on 800×2,000, the reusable-preparation share is 96.97% for singscore, 4.96% for GSVA z-score and 0 for AUCell. The three values span almost the whole range, so no single summary of them is meaningful, and the three mechanisms are distinct. For singscore, 95.45% falls on a per-set dispersion estimate (`dispersionFun = mad`). The original score formula does not read that return value. The current Fast code still computes the MAD and returns dispersion. Of the GSVA z-score time, 95.04% is one `t(scale(t(X)))` before the set loop. Of the AUCell window, 70.70% is `.auc` sorting ranks inside each set, which is the recovery-AUC formula itself. The reusable-preparation shares of singscore and GSVA z-score fall as the gene count increases. When the input is extended to 10^5 columns by repeating the original cell columns, the reusable-preparation share does not increase for any of the three tasks. This group is instrumented wall clock. The profile locates computation that can be removed, and the size of the gain depends on the task and the scale.

Figure S1. Composition of kernel-window time in the original implementations. Thread limit 1, 800×2,000, Hallmark; the bars are the share of that profile's samples and the six classes sum to 100%, with details in Extended Data Tables 1–3. The effective Rprof sampling interval was 0.010 s.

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

Cross-method sharing buys less time than rewriting inside a method, but more memory. The six kernel-time ratios in Table 4 are 1.10–1.53, whereas the per-method rewrites of Figure 3 reach 226. For the 10,000-gene ranking row, the median subprocess wall clock goes from 1.277 s to 1.047 s (1.22). Once the other costs inside the process are included, the speed-up is smaller than that row's kernel-time ratio. Peak memory in the same row falls by 46.5%, because the ranking is shared and is then built and consumed in blocks.

On output consistency, the ES/NES values of the ranking combination and all 315 VISION consistency results after joining the same graph are element-wise identical. Of the statistic-combination scores, all are identical except VAM, whose maximum absolute differences are 2.27×10^-13 and 4.55×10^-13.

### 重复查询的准备开销的进一步下降 / Further reductions in preparation costs for repeated queries

On the earlier Fast version that already shared the expression ranking, the second round further reduces set-member preparation, control-sampling preparation and fixed-prior handling (Extended Data Table 6).

**Extended Data Table 6. Results of the second-round optimisation relative to the frozen earlier Fast version.**

| Workload | Time (s) | Ratio | RSS (MiB) |
| --- | --- | --- | --- |
| AMS and the already shared AUCell/ssGSEA/aREA, 2,000 genes | 0.16617 0.11498 | 1.45 | 194.52 126.39 |
| CellOracle, 274 targets, 200 samplings | 0.93370 0.64760 | 1.44 | 302.81 308.88 |
| NicheNet, one scoring pass over 800 cells | 2.44119 1.33561 | 1.83 | 199.59 142.69 |
| NicheNet, same prior, 49 observed response sets | 1.31376 0.17562 | 7.48 | 167.02 120.36 |
| scTenifoldNet PCR, 2,000 genes | 0.52358 0.56136 | 0.93 | 284.09 227.94 |

The ratios in Extended Data Table 6 span 0.93–7.48. The gain is concentrated where a preparation can be removed entirely. Blocking pays only when the intermediate array it avoids is large enough, and a shorter time is not a lower peak memory: CellOracle peak RSS rises from 302.81 MiB to 308.88 MiB at a time ratio of 1.44. The maximum absolute differences for the CellOracle coefficients and statistics are 1.53×10^-15 and 6.54×10^-13. The cumulative R allocation of the CSOmap affinity stage falls from 31.92 MiB to 10.22 MiB. That is cumulative allocation during the process, not peak RSS.

### 真实排序数据库与跨批次共享扩展了优化范围 / A real ranking database and sharing across batches extend the optimisation scope

Using the complete second-round implementation as the baseline, the third round evaluates cisTarget set batching, CellOracle cross-target batch sharing and the scTenifoldNet sparse prior (Extended Data Table 7).

**Extended Data Table 7. Results of the third round relative to the complete second-round Fast baseline.**

| Workload | Time (s) | Ratio | RSS (MiB) |
| --- | --- | --- | --- |
| cisTarget, 49 sets, 24,453 motifs | 0.21386 0.12167 | 1.76 | 323.61 156.31 |
| CellOracle, 274 targets × 200 samplings, full coefficients not stored | 0.64910 0.61790 | 1.05 | 312.56 269.50 |
| CellOracle, same input, full coefficients stored | 0.63152 0.53040 | 1.19 | 317.80 310.95 |
| scTenifoldNet, 2,000 genes × 800 cells, complete single pcnet | 0.59536 0.59817 | 1.00 | 295.61 266.73 |
| scTenifoldNet, 2,000 genes, networks resampled three times over 400 cells each | 0.78232 0.74978 | 1.04 | 321.50 286.27 |

The ratios in Extended Data Table 7 span 1.00–1.76, and the gains are still in preparation that can be reused. cisTarget reduces the ranking values that enter truncation from 44,088,759 to 21,934,341. The maximum absolute differences for AUC and NES are both 0. CellOracle Cholesky factorisations fall from 39,600 to 22,000. scTenifoldNet stores 460 prior edges, and one prior array falls from 32,000,000 bytes to 11,040 bytes; the output is identical element by element. A complete single pcnet is not faster (ratio 1.00). Its peak memory falls from 295.61 MiB to 266.73 MiB.

### 各包内部的版本更新 / Updates to individual packages

The READMEs of the individual packages also record version updates on the same GSE131907 slice (Extended Data Table 8). This group was measured once per side and is listed separately from the three-run single-threaded medians.

**Extended Data Table 8. Single measurements of version updates within individual packages on GSE131907.**

| Computational step and version | Genes/targets | Kernel time (s) | Process peak RSS (GB) |
| --- | --- | --- | --- |
| CellChat 0.3.1 0.3.2, 100 permutations | 2,000 genes | 2.756 0.191 | 0.955 0.080 |
| CellChat 0.3.1 0.3.2, 100 permutations | 10,000 genes | 136.872 0.314 | 1.223 0.337 |
| WGCNA 0.2.1 0.2.2, unsigned/min TOM | 10,000 genes | 18.73273 18.51287 | 2.3949 2.1649 |
| Arboreto single-layer stumps 0.2.1 0.2.2 | 10,000 targets | 1.05377 0.46674 | 0.3054 0.2576 |

At the 2,000-gene and 10,000-gene tiers, CellChat summarises 35 and 364 genes and keeps every ligand–receptor pair. The time ratios against the earlier Fast version are 14.44 and 435.71. WGCNA's time is almost unchanged, and its peak memory falls from 2.39 GB to 2.16 GB. The outputs match the earlier version exactly or within the prespecified numerical tolerance.

### 真实输入与扩展输入上的输出差异 / Output differences on real and extended inputs

Figure 6A is the maximum absolute error of the element-wise comparison. An open circle means the error is 0. The maximum absolute errors are zero for all singscore tasks, both AUCell records and the CSOmap affinity comparisons at eight scales. After PAGODA2 and CellOracle are set aside, most of the rest lie between 10^-15 and 10^-14 (the GSVA paths, AddModuleScore and default VIPER), and the two largest are VAM, at 2.27×10^-13 and 5.68×10^-13. AddModuleScore uses the same control genes drawn by Seurat [7]. The `viper()` parameters and the DoRothEA filter are in the Online Methods [13,38].

The same neighbourhood includes the four NicheNet `single=TRUE` scores [35], the Brunet matrix reconstructed after 2,000 steps under a shared seed [18], and one NNDSVD factorisation compared with three [29]. PAGODA2 is not in that band, and both of its paths are reported separately. The Gram path, relative to original `irlba`, is 1.41×10^-9 and 9.04×10^-9. The path on which both sides call `irlba` is 8.70×10^-9 and 2.05×10^-8 [25]. Both are differences between eigenvalue estimators, not rounding inside one evaluation. The Brunet time ratio in Figure 3 is the full call. The error in Figure 6 is the update formula under a shared initial value.

The maximum absolute error of the CellOracle coefficient means is 2.38×10^-7. The maximum absolute error over 3,392 shared statistics is 9.94×10^-5, below the package's test tolerance of 2×10^-4 [17]. In the figure, diamonds are the maximum absolute error of the coefficient means, and circles are the maximum absolute error of all shared statistics.

Figure 6B shows the ranking correlations when the random numbers differ: 0.985 for GENIE3 (0.974 averaged per target gene), 0.646 for the NicheNet multi-ligand forest (16 of the top 20 ligands overlap) [35] and 0.618 for GRNBoost2. These values need to be read against the original implementation's own cross-seed variability.

For a variability reference, each original implementation was run with five seeds (21–25) and every pair was compared, 10 pairs in all (Extended Data Table 9). Repeating the same seed gives a correlation of 1.0000, so the original implementation is deterministic at a fixed seed and the difference is not run-to-run noise at that seed. At the precision of five seeds the GENIE3 rewrite correlation and the lowest original pair are indistinguishable. The NicheNet multi-ligand forest rewrite correlation lies below the original minimum. With 10 pairs neither comparison is a formal test, so the pairs are a descriptive reference only and not a null distribution: they do not show that the rewrite correlations lie inside the variation the seed produces. GRNBoost2's rewrite correlation falls inside the original range, but the early-stopping quantity still differs, so it remains a different estimator.

**Extended Data Table 9. Original cross-seed correlation and the rewrite correlation.**

| Method | Original cross-seed Spearman (min/median/max) | Same-seed repeat | Original vs rewrite | Reading |
| --- | --- | --- | --- | --- |
| GENIE3 | 0.9848 / 0.9856 / 0.9872 | 1.0000 | 0.9847 | 1×10^-4 below the lowest pair; indistinguishable at this precision |
| NicheNet multi-ligand forest | 0.6593 / 0.6761 / 0.6884 | 1.0000 | 0.6464 | below the original minimum; top-20 overlap 16/20 lies inside the original 13–17 |
| GRNBoost2 | 0.5559 / 0.5924 / 0.6316 | 1.0000 | 0.6182 | inside the original range, but still a counterexample because the early-stopping criterion differs |

Whether the numerical tolerance changes a downstream decision was checked on the stored original and Fast outputs. Of the 274 CellOracle targets used in Extended Data Tables 6 and 7, 157 yield an aggregated regulator ranking; on those 157, the per-target Spearman correlation of that ranking and the Jaccard indices of the top-50 and top-100 sets are all exactly 1.000. At the package's default threshold the same 474 edges are significant on both sides, and no target flips significance (0/157). The per-cell correlations for GSVA z-score and AUCell are 1.000 and 1.000, and the adjusted Rand index of the Leiden labels is 1.000. Neither the 2×10^-4 tolerance nor the observed errors around 10^-5 changed these downstream results.

The remaining comparisons are short benchmarks or small examples, all with differences at the 10^-13 level or 0: scTenifoldNet's floored Z-scores on 40 genes [29], scTenifoldKnk's regulatory scores when only scores are returned [30], cisTarget's recovery-curve AUC on a five-motif test library [14], and ranking plus Geary computation against the original C++ on the fixed GSE131907 graph (maximum difference 6.33×10^-15) [15].

Figure 6. Output differences on the measured inputs

### 规模检验 / Scaling tests

Figure 7 shows kernel time against cell count or gene count at a thread limit of 1. Axis names are under each panel. The vertical axis is the logarithm of kernel time. Blue circles are the rewrite. Orange squares are the original version. Both sides grow with scale. On most ladders the rewrite grows more slowly; NicheNet with `single=TRUE` does not, and its ratio falls as the scale grows. The 22 ladders are not the 16 tasks in Figure 3. Seven ladders are absent from Figure 3: scTenifoldNet, scTenifoldKnk, NNDSVD, CSOmap, WGCNA, CellChat and GRNBoost2. Figure 3 also includes singscore on the KEGG gene sets.

At the largest rung completed on both sides, the rewrite is faster on 16 of the 22 ladders and the original implementation is faster on the other 6. A two-sided binomial test on that split gives p=0.0525. The 16 ratios span 1.03 to 156, a factor of about 150. The high end is set scoring and the scTenifold family (AUCell 156, scTenifoldNet 71.6-fold, scTenifoldKnk 59.9-fold). The low end is tasks whose two sides evaluate nearly the same quantity (Brunet 1.03, WGCNA 1.08).

The two lowest ratios (WGCNA 1.08, Brunet 1.03) are within the range that timing noise alone would produce on one machine, so the test was repeated with them excluded: 14 of the remaining 20 ladders are faster on the rewrite, with p=0.1153. Excluding them raises the p value, so the first figure is the weaker of the two statements reported here. These ladders share one machine and one timing protocol and are therefore not independent. The six original-faster ladders do not follow one rule. One of them changes the estimator and is kept separate. The other five are split by whether the ratio crosses from above 1 to below 1. The PAGODA2 `irlba` path and NicheNet with `single=FALSE` are original-faster at every completed rung. GENIE3, CellChat and CellOracle cross from above 1 to below 1.

- **Changed estimator (1): GRNBoost2.** The two sides are not the same estimator, for the reason given in the error analysis, so its time ratio is not a tree-count ratio. On the 80×40 PBMC subset the tree ratio is 0.14 while the time ratio on the same subset is 1.83. Table 9 records the 5,000-cell rung. Neither value describes the other's input.

- **Original-faster throughout (2).** Every ratio below is original kernel time divided by rewrite kernel time. The PAGODA2 `irlba` path is below 1 at all seven rungs. Both sides call the same `irlba`. The rewrite's temporary file, R subprocess and read-back are a fixed overhead. The gap grows with the cell count, but more slowly than the original time, so the ratio approaches 1 from below. NicheNet with `single=FALSE` is a multi-ligand forest, not single-ligand scoring, and it is measured on a synthetic gene ladder rather than on the Hallmark PBMC slice of Figure 3, which is why Figure 3 reports 1.27 for the same method. All five rungs are below 1. The last two are 0.48 (6,000 genes) and 0.46 (20,000 genes), so the rewrite takes about 2.1 times the original time.

- **Crossing 1 (3).** GENIE3 uses a fixed tree count of 1,000. The ratio is 1.037 at 700 cells and 0.755 at 2,000 cells. The crossing lies between those two rungs. No higher rung was completed on both sides. CellChat is still 3.30 at 30,000 cells, above 1, and 0.984 at 100,000 cells. The crossing lies between 30,000 and 100,000 cells. At 10^6 cells the ratio is 0.580, and the rewrite takes 1.72 times the original time. CellOracle is still 1.97 at 10,000 cells, above 1, and 0.802 at 30,000 cells. The crossing lies between 10,000 and 30,000 cells. At 10^6 cells the ratio is 0.289, and the rewrite takes 3.46 times the original time. From 300,000 to 10^6 cells the rewrite's time grows by 4.86 times and the original time by 2.46 times.

The 16 rewritten-faster ladders in Table 9 are still above 1 at the largest paired rung. CellOracle's crossing comes from one machine at a thread limit of 1, and across machines its direction changes. After the crossing, CellChat and CellOracle still grow faster on the rewrite than on the original side.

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

Figure 8 shows the cell × gene ladders from the scTenifoldNet and scTenifoldKnk READMEs, rung by rung. Panel A is Net time, panel B is Knk time, and panel C is Net memory. Orange squares are the original version. Blue circles are the local Fast implementation. All eight rungs have values on both sides. At 7500×5000, Net falls from 36,960 s to 122.1 s, and Knk falls from 36,927 s to 18.65 s. The largest official rung in the Knk table is 7500×7500, from 616.12 min to 43.92 s.

Figure 8. Historical ladders from the scTenifold READMEs

### 智能体规划下的评分核时间与进程墙钟时间 / Scoring kernel time and process wall time under agent planning

To compare per-method calls with the shared entry, this study uses a set of cases (Extended Data Table 10, Figure 9, Table 11). The input is the in-house LUAD slice described above (800 cells × 2,000 genes, seed 21). The thread limit is 1. Each runtime is the median of three independent process measurements. In Table 11, A and B use new measurements, whereas C reuses the existing original-run records. Extended Data Table 10 and Figure 9 are kernel times of the scoring calls. They do not include model inference, tool dispatch or data preparation. Table 11 is the process wall time of the same request: the Elapsed time from `/usr/bin/time -v`, including interpreter start, package loading, reading the matrix and gene sets, the prior, scoring and writing, and excluding model inference and tool dispatch. A request names the scores to compute and does not say which preparation to merge. The evaluation has three conditions. In A, only the per-method Fast interfaces are available, and the plan calls each method separately. In B, the same interfaces are available together with a skill. The skill states which preparations share a definition: AUCell, ssGSEA and aREA share one expression ranking and then restore their own tie ranks; scores based on means and variances share one mean, variance and standardisation; scores joined to one VISION graph share that graph. Condition B executes the shared CellWorkflow entry points. Validation of this condition is limited to the execution of the shared entry points. In C, the authors' R implementations are run in sequence.

**Extended Data Table 10. Scoring kernel times on the in-house LUAD 800×2,000 slice.**

| Request | Content | A | B | A/B | A RSS | B RSS | C | C RSS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| R1 | Scores based on means and variances: AMS, z-score, PLAGE, VAM | 0.1121 | 0.0963 | 1.16 | 95.80 | 91.53 | 2.483 | 1275.18 |
| R2 | Rank-family scores: AUCell, ssGSEA, aREA | 0.4717 | 0.3070 | 1.54 | 241.32 | 229.80 | 7.966 | 1346.68 |
| R3 | Program scores and VISION consistency | 0.6285 | 0.3847 | 1.63 | 356.35 | 332.81 | 12.614 | 1727.98 |
| R4 | singscore, z-score, AUCell | 3.1694 | 0.3387 | 9.36 | 262.96 | 258.44 | 7.170 | 1246.35 |
| R5 | Subset of scores based on means and variances: z-score, PLAGE, AMS | 0.0956 | 0.1082 | 0.88 | 96.27 | 91.75 | 3.026 | 1294.08 |

Instrumented counts show that repeated calls to the mean, the variance, standardisation and sorting were merged in B. The scores from A and B are identical element by element except for VAM, whose maximum absolute difference is 1.14×10^-13. Ranking-sharing requests have kernel-time A/B ratios of 1.54, 1.63 and 9.36. R1, which shares only preparation related to means and variances, is 1.16. R5 is 0.88, and this request was shared as well. A/C on the kernel is 0.032–0.442.

Figure 9. Kernel time and peak memory under agent planning

The shared plan is shorter on the process wall for all five requests (Table 11). R5 reverses direction: the kernel-time ratio is 0.88 and the process-wall ratio is 1.34. For R3, A and B build the neighbour graph inside the process, while C receives a graph built before the R process, so the R3 C/A ratio does not include that construction.

**Table 11. Process wall time of the same five requests.**

| Request | A | B | C | A/B (wall) | C/A |
| --- | --- | --- | --- | --- | --- |
| R1 | 0.38 | 0.36 | 14.51 | 1.06 | 38.18 |
| R2 | 1.22 | 1.07 | 17.57 | 1.14 | 14.40 |
| R3 | 2.61 | 1.84 | 29.64 | 1.42 | 11.36 |
| R4 | 3.78 | 1.08 | 20.33 | 3.50 | 5.38 |
| R5 | 0.47 | 0.35 | 15.28 | 1.34 | 32.51 |

### 跨机型配置的可重复性 / Reproducibility across machine configurations

The test package was sent to the 14 configurations in Extended Data Table 4 (8–32 GB, 4–16 physical cores), giving 303 usable paired records and 27 exclusions. The arm64 Mac is an arm model with 10 physical cores, 16 GB and macOS 26.6.2; its records have tier labels without the complete original dimensions. Fast uses every logical core. The original arm has `nCores` of 1, except scTenifoldNet and scTenifoldKnk, where both sides use the machine's logical-core count. Figure 3 uses a thread limit of 1, so the two sets of seconds are not comparable. Tiers are set per algorithm and are listed in Extended Data Table 4.

Of 30 algorithm–size combinations, 24 keep the same implementation faster on every machine with a usable record. At the medium and large tiers the exception is CellOracle. scTenifoldNet passed the numerical check at those tiers only on the arm64 Mac (1,562 and 1,787). scTenifoldKnk agrees on all 12 medium-tier machines and all 11 large-tier machines. Figure 10 shows large-tier direction. Every returned entry is above 1 except CellOracle. The ratio is not monotonic in processor generation or logical-core count (large-tier Spearman −0.78 for Arboreto and 0.65 for NicheNet).

Figure 10. Large-tier direction and relative Fast time

CellOracle flips on 4 of 10 machines. Six machines stay faster on the original side at all three tiers (median ratio 0.60–0.83). Two machines with the same Core Ultra 7 155H and 16 physical cores split by operating system: Windows 10 gives 1.66 and 1.81, and Windows 11 gives 0.44 and 0.42. The scale-ladder crossing of 1 is one machine at a thread limit of 1. At the small tier the direction is less stable (AUCell 8 of 11, NMF 5 against 3 with one ratio of 1.00, scTenifoldKnk 9 against 3 of 12). The 27 exclusions are 10 timeouts, 11 numerical failures, 3 crashes, 1 missing original result and 2 records with original seconds of 0. Of 34 reduced-tier labels, 22 remain usable; four arm64 labels lack complete dimensions (Extended Data Table 4).

Figure 10B ranks large-tier Fast time within each algorithm. Among the nine algorithms with records from at least two machines, the arm64 Mac is first on all nine, and the Ryzen 7 7800X3D is second on 8 of 9. The x86_64 Mac has a median rank of 10. On the original side the arm64 Mac is shortest for 8 algorithms; the shortest original scTenifoldKnk time is the i7-14650HX. Among these 14 configurations, the arm64 Mac gives the best Fast performance at the large tier.

## 讨论 / Discussion

我们表明，已发表的基因集评分、调控活性估计和网络分析会在同一张矩阵上各自重算秩、均值方差或网络准备。把公式实际读取的那一份只计算一次，已发表估计量可以保持不变；是否不变，按比较前固定的容差判定。实现称为原算法名-Fast，例如 AUCell-Fast。核时间是公式求值的区间，进程墙钟时间是整个工作进程的耗时，前者包含在后者之中。图 3 的 16 项中有 15 项估计量不变且 Fast 更快，核时间比为 1.27–226，中位数 29.3；226 是 AUCell 评分步骤在单个数据集上的值。图 3 的 16 项与 22 条阶梯不是同一份名单。阶梯上两侧都完成的最大一档，16 条更快，核时间比为 1.03–156（图 7）。

We show that published methods for gene-set scoring, regulatory-activity estimation and network analysis each recompute a ranking, means and variances, or a network preparation on the same matrix. Computing once what the formula reads leaves the published estimator unchanged, as judged by a tolerance fixed in advance. Implementations are named as the original algorithm name followed by ‘Fast’, for example AUCell-Fast. Kernel time is formula evaluation and sits inside process wall time, the whole worker process. On 15 of the 16 Figure 3 tasks the estimator is unchanged and Fast is faster, with kernel-time ratios of 1.27–226 (median of the 15 task medians, 29.3); 226 is the AUCell scoring step on one dataset. The 22 scale ladders are a different list: Fast is faster on 16 of 22 at the largest rung finished by both sides (1.03–156; Figure 7).

计算单位是公式实际读取的量，计数规则写在在线方法中。图 1 把这份量画成只准备一次，再由下游方法各自读取。倍数随这段重复在计时区间中的占比变化。这还不是一条普遍定律。10,000 基因上的排序共享，核时间比为 1.53，墙钟时间比为 1.22，因为墙钟还计入进程启动和各方法自己的汇总（表 4）。运行剖面（profile）给出的是核窗口中可去掉比例的上界，即落在公式并不读取的准备上的时间。singscore 仍会计算并返回离散度，所以运行剖面和已经实现的删减是两个量（图 S1）。

The unit of computation is what the formula reads; the counting rules are in the Online Methods. Figure 1 draws that quantity as prepared once and then read by each downstream method. The fold tracks the share of the timed interval taken by this repeated work. This is not yet a general law. At 10,000 genes the shared ranking has a kernel-time ratio of 1.53 and a wall-time ratio of 1.22, because wall time also includes process start and each method's own aggregation (Table 4). A runtime profile bounds the removable share of the kernel window: the time spent on preparation the formula does not read. singscore still computes and returns dispersion, so the profile and the removal achieved differ (Figure S1).

比值是官方核时间中位数除以 Fast 核时间中位数。大于 1 表示 Fast 更快。接近或低于 1 有几类情形，另有一类是优化不适用。官方步骤可能本来就只求值一次，两侧仍是同一公式 [25,29,30]。两侧工作几乎相同时，剩下的主要是调用开销，如 Brunet（1.03）、WGCNA（1.08）和请求 R5 的核时间比 0.88。早停窗口长度可以相同，窗口内的量一变，停止时刻就不同：GRNBoost2 两侧不是同一估计量，0.0090 记录的是停止时刻，不是速度比较 [27]。只有这一类离开原来的估计量。优化不适用的是 PAGODA2 的 irlba 路径：两侧调用同一个例程，Fast 一侧的固定开销（临时文件、R 子进程、读回）在该规模上盖过核本身，因而更慢（图 3 为 0.26，10^6 个细胞时为 0.856）。

The ratio is the official median kernel time divided by the Fast median kernel time. Above 1, Fast is faster. Values near or below 1 fall into several classes, plus one class in which the optimisation does not pay. The official step may already be one evaluation of the same formula [25,29,30]. Nearly identical work leaves mostly call overhead, as with Brunet (1.03), WGCNA (1.08) and request R5 (kernel-time ratio 0.88). If the quantity inside an early-stopping window changes, stopping occurs at a different round: GRNBoost2 is then not the same estimator, and 0.0090 records the stopping times rather than a speed comparison [27]. Only that class leaves the original estimator. The optimisation does not pay when both sides call the same irlba routine: the Fast side's fixed overhead (a temporary file, an R subprocess, a read-back) exceeds the kernel at this scale, so Fast is slower (0.26 in Figure 3; 0.856 at 10^6 cells).

公共子表达式消除、分块算法、三级基本线性代数子程序和分组聚合都把相同的工作收成一次 [16,20,22,44]。Bioconductor 的延迟求值和 CZ CELLxGENE Census 把中间数组推迟到有人读取之时，每个调用者仍各自求值一次 [3,6]。本文共享的是多个估计量共同指定的中间结果；读取之后，各方法再用自己的规则处理并列秩 [5,7]。所保留的汇总量只对读取它们的那条已发表公式是够用的，不是 Fisher 意义下的充分统计量 [43]。

Common-subexpression elimination, blocked algorithms, level-3 basic linear algebra subprograms and grouped aggregation all compute identical work once [16,20,22,44]. Delayed evaluation in Bioconductor and the CZ CELLxGENE Census postpone an intermediate array until something reads it, and each caller still evaluates it once [3,6]. This paper shares an intermediate specified by more than one estimator. After that read, each method applies its own rule for tied ranks [5,7]. The retained summaries are sufficient only for the published formula that reads them. They are not a sufficient statistic in Fisher's sense [43].

本研究有三点局限。第一，可共享的步骤由技能写明。本文验证的是这些步骤被写明之后，共享的准备会被执行，而不是智能体自己发现它们。第二，倍数取决于计时区间里有多少是定义相同、又被重复读取的工作，换一条工作流就要重新测量。同一请求上两层还可以反向：R5 的核时间比为 0.88，进程墙钟时间比为 1.34。第三，并列秩处理、对照抽样和早停的变体并未穷尽。预测变量、抽样下标或早停所读的量不一致时，该步骤不进入同一次共享。本文不主张生物学上的等价，解释仍属于原来的方法。多数数字是单次测量或三次的中位数，没有逐次记录就不给置信区间。图 3、表 9 与跨机型结果用了不同的输入和计时协议，秒数和倍数不能放在一起比较。阶梯上跨越 1 来自一台机器、线程上限为 1，CellOracle 的方向在机型之间不稳定。arm64 Mac 上最大的几条比值没有完整的输入维度记录。比较只覆盖在线方法中列出的 22 条评分与网络阶梯。智能体计划与自测肺腺癌切片不在公开材料中。

This study has three limits. First, shareable steps were named by a skill. The test shows that the shared preparation then runs, not that an agent finds the steps. Second, a fold depends on how much of the timed interval is repeated work of the same definition, so another workflow needs its own measurement. On request R5 the layers reverse: the kernel-time ratio is 0.88 and the process-wall ratio is 1.34. Third, tie handling, control sampling and early stopping are not exhausted. A step whose predictors, sampling indices or early-stopping quantity disagree stays out of the shared computation. No biological equivalence is claimed, and interpretation stays with the original method. Most numbers are single measurements or medians of three, and no confidence interval is given unless the replicates are reported. Figure 3, Table 9 and the cross-machine results use different inputs and timing protocols, so their seconds and folds cannot be compared with one another. A crossing of 1 on a scale ladder comes from one machine at a thread limit of 1, and the direction of CellOracle is not stable across machines. The largest ratios on the arm64 Mac do not have complete input-dimension records. The comparison covers only the 22 scoring and network ladders listed in the Online Methods. The agent plans and the in-house lung adenocarcinoma slice are not in the public material.

后来的方法只要写明公式读取什么，并且输入、参数和统计定义一致，就可以按同一方式核对：重复的准备只算一次，保留已发表的 Scanpy 或 Seurat 调用，输出落在事先固定的容差内。智能体随后可以在优化工作流时自己寻找这些步骤，再与逐方法调用核对。

A later method is checked in the same way once it names what its formula reads and the inputs, parameters and statistical definitions agree: the repeated preparation is computed once, the published Scanpy or Seurat call is kept, and the output meets a tolerance fixed in advance. An agent can then look for these steps while optimising a workflow and compare that output with the per-method calls.

这里的加速始终要写在某一基线、某一规模和某一线程配置之内，并写明计时的是哪一层。能够推广的不是倍数，而是复用的单位：定义相同的中间结果，并且只在不改变每个估计量自身规则的条件下共享。把秩、均值方差或网络准备收成一次求值，降低的是大规模单细胞分析的算力与内存门槛；智能体把这些已发表方法自动编排进同一次分析时，也可以在合理的经济与时间成本下跑完。

A speed-up here is always stated inside a baseline, a scale and a thread configuration, and with the timing layer named. What generalises is the unit of reuse: an intermediate result with the same definition, shared only under conditions that leave each estimator's own rules intact. Computing a ranking, a set of means and variances, or a network preparation once lowers the computing and memory threshold of large-scale single-cell analysis. An analysis that an agent assembles automatically from these published methods can then run to completion at a reasonable economic and time cost.

## 在线方法 / Online Methods

图 1 给出这些优化的结构。上层是跨方法共享层：一份准备好的结果只计算一次，供若干下游方法读取。下层是单个方法内部的四项求值优化。图 2 说明它们如何工作。

Figure 1 shows the structure of the optimisations. The upper band is the cross-method sharing layer: one prepared result is computed once and read by several downstream methods. The lower band is the four evaluation optimisations inside a single method. Figure 2 shows how they work.

### 名称与报告约定 / Nomenclature and reporting conventions

本文使用三个名称。**scLazy** 指整个工作流：方法内部的四项优化，加上跨方法共享中间结果的那一层。这四项优化用于一组常见的已发表算法。每个算法得到的实现称为原算法名-Fast，例如 singscore-Fast、VIPER-Fast，以下也简称 Fast。**Fast** 是与该算法官方实现比较时间和内存的对象；官方实现在后文也称为原始实现。后续比较分两类：官方实现与对应的 Fast 版本，以及同一算法的不同 Fast 版本之间。**CellWorkflow** 指共享入口，它用一份准备好的中间结果同时评价若干 Fast 方法。在需要对照官方实现时，Fast 实现也称为改写，其输出称为改写输出。三者的代码都在数据与代码可用性一节所给的仓库中。

Three names are used throughout this paper. **scLazy** denotes the overall workflow: the four optimisations inside a method together with the layer that shares intermediates across methods. Those four optimisations were applied to a set of common published algorithms. The implementation obtained for each algorithm is named by the original algorithm followed by Fast, for example singscore-Fast and VIPER-Fast, and is also called Fast below. **Fast** is the object whose time and memory are compared with the official implementation of that algorithm; the official implementation is also called the original implementation below. The comparisons that follow are of two kinds: the official implementation against the corresponding Fast version, and different Fast versions of the same algorithm against each other. **CellWorkflow** denotes the shared entry point that evaluates several Fast methods against one prepared intermediate. Where the contrast with the official implementation is the point, a Fast implementation is also called the rewrite, and its output the rewritten output. The code for all three is in the repository given in the data and code availability section.

Abbreviations used below are: AUC, area under the curve; ES and NES, enrichment score and normalised enrichment score; LUAD, lung adenocarcinoma; MAD, median absolute deviation; NNDSVD, nonnegative double singular value decomposition; PBMC, peripheral blood mononuclear cells; pcnet, principal-component network; RSS, peak resident set size; TPM, transcripts per million; UMI, unique molecular identifier. The **secular path** is the fast eigenvalue update implemented through the secular equation in scTenifoldNet, and the **Gram path** is the variant that forms the Gram matrix before decomposition; the two are distinguished wherever they are compared.

Three reporting conventions apply. First, numbers in the tables are reproduced from the measurement workbooks at the precision recorded there; every table entry is the median of three fresh processes, and the per-replicate records are in the workbooks listed in the data and code availability section. Numbers quoted in running text are rounded to three significant figures. No claim of dispersion is made unless the per-replicate values are stated. Second, **kernel time** is the interval stated for each experiment in Supplementary Table 1 and **process wall time** is the elapsed time of the whole worker process; the two are never used interchangeably, and the layer being reported is named whenever a ratio is quoted. Third, a **fold** above 1 means that Fast is faster; a value below 1 is reported as the original implementation being faster by its reciprocal.

Figure 1. Overall structure of cross-method sharing and where the four optimisations act

### 四类计算优化 / Four classes of computational optimisation

The four classes change how a computation is organised and which intermediate results are kept. For each class, the target formula, input order, parameters and random process are fixed first, and the rewritten output is then checked.

这里的计算单位是公式实际读取的量。一次函数调用、一整份表达矩阵，或仅因调用而保存的中间数组，都不按这个单位计数。表达排序、一套均值与方差、一次网络准备，是公式已经写明、并会被多个基因集或多个方法再次读取的量。这样一份量只准备一次，供后续方法读取；各方法仍保留自己的并列秩处理与结果汇总。公式并不读取的数组不计入这个单位。

The unit of computation is the quantity the formula actually reads. A function call, an entire expression matrix, or an intermediate array kept only because a call was made does not count as that unit. An expression ranking, one set of means and variances, or one network preparation is a quantity the formula already names and that several gene sets or several methods read again. That quantity is prepared once and then read by the later methods, while each method keeps its own tie handling and aggregation. An array the formula does not read is not part of the unit.

**批量计算（A）。** 对象之间的运算相同时，批量计算成立。原始实现常在对象循环里重复同一种乘法或分解。这些步骤可以收成一次矩阵乘法或一次批量求解。每个对象读到的仍是自己那一块乘积，原来的代数关系不变 [16]。目的是去掉循环中的重复调用。预测变量、抽样下标或回归参数不同时，设计矩阵及其分解不能放进同一次批计算。CellOracle 的多个回归目标只在有序预测变量、抽样下标和回归参数一致时，才共用设计矩阵及其分解。Brunet 更新直接计算矩阵乘积，并用因子矩阵的行和与列和做归一化 [17,18]。浮点求和的次序可以改变，因此改写后用数值比较核对。公式层面的一致并不保证两次求值逐位相同。

**Batched computation (A).** Batched computation holds when the operation is the same across objects. The original implementations often repeat the same multiplication or factorisation inside a loop over objects. Those steps can be gathered into one matrix multiplication or one batched solve. Each object still reads its own block of that product, and the original algebraic relation is unchanged [16]. The aim is to remove the repeated calls inside the loop. When the predictors, the sampling indices or the regression parameters differ, the design matrix and its factorisation cannot enter the same batched computation. The regression targets in CellOracle share one design matrix and its factorisation only when the ordered predictors, the sampling indices and the regression parameters agree. The Brunet update computes the matrix product directly and normalises with the row and column sums of the factor matrices [17,18]. The order of floating-point summation can change, so the rewrite is checked by numerical comparison. Agreement at the level of the formula does not guarantee that the two evaluations produce bitwise identical results.

**只保留公式所读取的汇总量（B）。** 已发表输出只读取计数、和、平方和或方差时，汇总量成立。有些实现仍先构建并保存整份中间数组。原则是把该数组投影到这些量上，而不是为样本另找一个充分统计量。与 Fisher 充分性不同 [43]——后者要求给定统计量后样本的条件分布不再依赖参数——这里的汇总量不作这种主张：它们只对一条已发表公式是够用的。Gray 等人的数据立方用分组计数与合计支持后续汇总，树的分裂准则也可以由节点类别计数，或由样本量、和与平方和算出 [44]。基因集评分的相关步骤读取列矩。整数计数可以逐块相加并保持原值。CellChat 的置换检验读取有多少次置换超过观测概率，因此该输出不需要每一次置换概率 [19]。CellOracle 不返回抽样系数时，在计算过程中累加统计量。浮点平方和会随次序和溢出而改变，这时必须保持原来的求和次序。运行剖面（profile）可以定位公式并不读取的返回值，例如 singscore 中按集合的离散度估计（图 S1）。定位到这个未读值，并不表示当前实现已经把它去掉。当前 Fast 代码仍计算 MAD 并返回 dispersion。因此剖面度量的是核窗口中有多少时间落在公式不读取的准备上，而不是 Fast 代码去掉了多少这类准备。对 singscore，这两个量不同，运行时间与内存比较一节把它们分开。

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

上述四类优化即用于本节列出的常见算法。后文中的原算法名-Fast 都指由此得到的实现。主对照把该算法的官方实现与对应的 Fast 版本放在一起；第二轮和第三轮比较同一算法的不同 Fast 版本。

The four classes above are the optimisations applied to the common algorithms listed in this section. Each resulting implementation is named by the original algorithm followed by Fast. The main comparison places the official implementation of an algorithm beside the corresponding Fast version. The second and third rounds compare Fast versions of the same algorithm.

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

The experiments are organised under four baselines (Supplementary Table 1), each reported separately.

**Supplementary Table 1. Experiment series, compared objects and timing scope.**

| Experiment series | Compared objects | Environment and replicates | Timing scope |
| --- | --- | --- | --- |
| Original-implementation comparison (main) | Specified original functions vs. rewritten implementation | Linux, AMD EPYC 7543, 16 logical CPUs; three fresh processes per side, Fast first and original afterwards each time | From after the outer imports and expression reading to just before the final write-out; ranking/control reads and R-subprocess adaptation within this interval are included |
| Cross-method sharing | Independent vs. shared calls of the same Fast version | macOS arm64; three fresh processes per side, alternating order | Combined preparation and computation; imports, common input reading, common set/prior matching and write-out excluded |
| Second-round optimisation | Frozen earlier Fast vs. second-round implementation | macOS arm64; three fresh processes per side, alternating order | New preparation and computation; common reading and write-out excluded |
| Third-round optimisation | Complete second-round work tree vs. third-round implementation | macOS arm64; three fresh processes per side, alternating order | New preparation and computation; common reading, imports and write-out excluded; motif download recorded separately |

In these comparisons the BLAS, OpenMP and algorithm thread limits were set to 1. Performance is the median of three measurements. The original main comparison ran on Linux 5.15.0-113-generic and an AMD EPYC 7543 (16 logical CPUs), with MemTotal 96,806,260 kB. The R and Python versions were 4.5.3 and 3.12. The main original package versions were singscore 1.30, GSVA 2.4.4, AUCell 1.32, NMF 0.28 and CellOracle 0.18.0. Cross-method sharing and the second and third optimisation rounds were measured on macOS arm64 and are reported separately from the original main comparison. Three timing protocols are therefore in use, and their seconds are not comparable. Protocol 1 is the single-machine, single-thread original comparison in Figure 3. Extended Data Table 5 is the same-language transcription on that PBMC slice and thread limit; it does not separate language from algorithm. Protocol 2 is same-machine cross-method sharing and the optimisation rounds (Table 4 and Extended Data Tables 6–8). Protocol 3 is the cross-machine direction test of the section on reproducibility across machine configurations, where Fast uses every logical core of the machine and the original arm is usually limited to one. Table 9 uses the scaling censor below, and its Python side includes the algorithm import, so those seconds are not Protocol 1. Extended Data Table 9 is a rank-correlation reference. Extended Data Table 10 and Table 11 are the agent scoring kernel and the process wall. Each result below states which protocol it belongs to. The third-round environment was Python 3.12.14, NumPy 2.5.3, SciPy 1.18.1 and OpenBLAS 0.3.34. CellOracle also used pandas 3.0.6 and scikit-learn 1.9.1. Environments and every measurement are stored with the experiment records. As an order-sensitivity supplement, singscore, GSVA z-score and AUCell were each run as five fresh process pairs on the PBMC slice, with the Fast-first or original-first order randomised under seed 21. That group is reported on its own and does not replace the main comparison. For that group, a 95% interval was computed by resampling the five kernel times of each side with replacement, taking the ratio of the two medians on each draw, repeating this 10,000 times under seed 21, and reporting the 2.5 and 97.5 percentiles.

The time ratio is the baseline median kernel time of one comparison unit divided by the optimised median kernel time. Peak resident set size (RSS) in the main comparison is collected over the whole subprocess with `/usr/bin/time -v`. In the sharing experiments, Python RSS is read after the computation and before the results are serialised. It includes the interpreter, dependencies, inputs and result arrays. Linux KiB is divided by 1,024 and macOS bytes by 2^20, and both are reported in MiB. Extended Data Table 8 keeps the decimal GB of its source table so the two can be checked against each other.

The agent-call experiment compares per-method Fast calls, shared Fast calls and sequential calls to the original R implementations. Instrumented counts check whether sharing occurs, and scoring kernel time and process wall time are reported separately (Extended Data Table 10 and Table 11). The model version used to generate the analysis plans, the full request text, the skill text and the generated plans are not in the code repository and are not public; the measured workbooks for Extended Data Table 10 and Table 11 are in the repository. The available records therefore verify the execution of shared calls but do not independently establish whether the agent identified the sharing opportunities.

### 输出一致性与规模检验 / Output agreement and scaling tests

The element-wise criterion in the original main comparison is a maximum absolute error below 10^-6, fixed before that comparison was run. All CellOracle statistics also use the 2×10^-4 absolute tolerance from that package's tests. Signs are aligned before PLAGE is compared. AUCell uses one pre-generated R ranking, and the timing excludes ranking generation. AddModuleScore uses the same control genes generated by Seurat with `nbin=24` and `ctrl=50`. This checks the scoring computation under the same random inputs. The Brunet timing includes each side's own initialisation and 2,000 updates. The numerical check uses a shared R initial value. GENIE3 and the NicheNet multi-ligand forest are compared by the correlation of importance ranks, not element by element. Before that correlation, the original transcription-factor by target-gene matrix and the rewritten target-gene by transcription-factor matrix are aligned by transposition. GENIE3 uses 1,000 trees. GRNBoost2 uses a learning rate of 0.01, a subsample fraction of 0.9, a feature fraction of 0.1, a tree depth of 3, at most 5,000 rounds and a 25-round early-stopping window. The difference in the early-stopping quantity is analysed separately.

The sharing experiments check outputs, gene and cell identities, random sampling and the actual number of calls item by item. In the third round, the absolute and relative tolerances for cisTarget are both 10^-12, and those for the CellOracle coefficients and statistics tables are 10^-10 and 10^-8, respectively. Every threshold quoted in the Results was fixed before the corresponding comparison was run, and no threshold was chosen after seeing the difference.

The synthetic scale ladders use seed 21. Each rung keeps one or three independent processes per side and reports the median. The exact replicate count is in the per-rung workbook. On the original side, a run longer than 180 s, a non-zero exit or an out-of-memory stop is censored. The Fast limits are 900 s of kernel time and 1,020 s of wall-clock time for the full process. After the first original censoring, no higher rung is started. Python ladder timing includes importing the algorithm package. The original side is timed after `library`. Because the stopping thresholds and the timed intervals differ, whether a ladder finishes applies only to this timing protocol. The CSOmap ladder replicates the example cells and adds a small perturbation, and is reported on that extended input.

### 大语言模型的使用 / Use of a large language model

The wording of this manuscript was revised on 9 October 2026 with Grok 4.7 through Cursor. The model is not an author and does not meet authorship criteria. It did not design the study, take the measurements or compute the reported numbers. The authors are responsible for the final text.

## 数据与代码可用性 / Data and code availability

代码、图件和工作簿在仓库 https://github.com/E1-Exploer/Fast-algorithms 。写作时该仓库为私有，发表时公开；审稿期间，编辑和审稿人可向通讯作者索取访问。智能体调用所用的模型版本、请求全文、技能原文和生成的计划不在该仓库中，也不另行发布。计时存档的路径见在线方法，不在该仓库中。

The code, the figures and the workbooks are in the repository https://github.com/E1-Exploer/Fast-algorithms. The repository is private at the time of writing and will be made public on publication; during review, editors and reviewers can request access from the corresponding authors. The model version, the full request text, the skill text and the generated plans used for the agent calls are not in the repository and are not released separately. The paths of the timing archive are given in the Online Methods and are not in the repository.

下面各条按正文中图的出现顺序给出数据对象和获取途径。GSE131907 可从 GEO 获取。自测肺腺癌的计时存档不在仓库中；路径见在线方法，SHA-256 摘要在仓库 README 中。

The entries below follow the order of the figures in the text and give the data object and where to obtain it. GSE131907 is available from GEO. The in-house LUAD timing archive is not in the repository; its paths are given in the Online Methods and its SHA-256 digest in the repository README.

**Figure 1.** The data object is the schematic of cross-method sharing and of where the four optimisations sit. It contains no expression matrix. The files are `manuscript/figures/fig1_workflow.png` and `manuscript/figures/fig1_workflow.pptx`.

**Figure 2.** The data object is the four-slide operator figure. The file is `manuscript/figures/fig2_operators.pptx`, with `fig2_operators.png` and `fig2_operators.pdf` in the same directory.

**Figure 3.** The data object is the time ratio and the memory ratio of each task. The workbook is `manuscript/data/fig3_time_memory.xlsx`, and the figure file is `manuscript/figures/fig3_time_memory.png`. The expression subsets come from 10x Genomics peripheral-blood mononuclear cells [31], the stimulated peripheral-blood mononuclear cells of Kang et al. [32], the ovarian CD4 T-cell file `OV_scRNAseq_CD4.h5ad` (Zenodo 10.5281/zenodo.18520356), GSE39582, GSE17536, and the in-house lung adenocarcinoma dataset. The singscore and GSVA z-score results at thread limits of 1, 4 and 16 are in `manuscript/data/supplement_threads_singscore_gsva.xlsx`.

**Figure 4.** The data object is which of the four optimisations each computational step uses. The workbook is `manuscript/data/fig4_operator_occupancy.xlsx`, and the figure file is `manuscript/figures/fig4_operator_occupancy.png`.

**Figure 5.** The data object is the kernel time of the ablations. The workbook is `manuscript/data/fig5_ablation.xlsx`, and the figure file is `manuscript/figures/fig5_ablation.png`. singscore and PAGODA2 use the PBMC 800×2,000 slice of the pbmc3k dataset [31].

**Figure S1.** The data object is the six-class composition of original kernel-window time. The workbook is `manuscript/data/figS1_e3_profile.xlsx`, and the figure file is `manuscript/figures/figS1_e3_profile.png`. Extended Data Tables 1–3 are `manuscript/data/ed_tables1-3_e3_profile.xlsx`. The input is the profile at a thread limit of 1 on 800×2,000 with Hallmark.

**Figure 6.** The data object is the output difference on the measured inputs. The workbook is `manuscript/data/fig6_error.xlsx`, and the figure file is `manuscript/figures/fig6_error.png`. The CSOmap TPM and ligand–receptor tables are those of [21].

**Figure 7.** The data object is the kernel time of each rung on the synthetic scaling ladders. The workbook is `manuscript/data/fig7_scale.xlsx`, and the figure file is `manuscript/figures/fig7_scale.png`. The ladders use synthetic input under seed 21.

**Figure 8.** The data object is the historical cell-by-gene table in the scTenifoldNet and scTenifoldKnk READMEs. The workbook is `manuscript/data/fig8_tenifold_readme.xlsx`, and the figure file is `manuscript/figures/fig8_tenifold_readme.png`. The numbers are taken from those two READMEs in the repository above.

**Figure 9.** The data object is the scoring kernel time and peak memory on the in-house lung adenocarcinoma 800×2,000 slice. It excludes model inference and tool dispatch. The workbook is `manuscript/data/fig9_agent_e2e.xlsx`, which is Extended Data Table 10. The figure file is `manuscript/figures/fig9_agent_e2e.png`. This lung adenocarcinoma dataset is released with a later article.

**Table 11.** The data object is the process wall time of the same five requests. The workbook is `manuscript/data/table11_agent_process_wall.xlsx`. A and B were newly measured with `/usr/bin/time -v`. C is the Elapsed time of the original runs. Model inference is excluded. The R3 entry for C excludes the neighbour graph.

**Figure 10.** The data object is the large-tier direction in Extended Data Table 4 and, for the nine algorithms with usable records from multiple machines, each machine's Fast runtime divided by the shortest Fast runtime for that algorithm at the same tier. The workbook is `manuscript/data/fig10_cross_machine.xlsx`, and the figure file is `manuscript/figures/fig10_cross_machine.png`. The numbers are taken from `manuscript/data/ed_table4_cross_machine.xlsx`. No new measurement was added.

**Extended Data Table 4.** The data object is the per-machine direction and timing record, including the tier labels and the reduced-tier labels discussed in the reproducibility section. The workbook is `manuscript/data/ed_table4_cross_machine.xlsx`. GSE131907, used in Table 4 and Extended Data Tables 6 to 8, is available from GEO. The in-house LUAD slice is not yet deposited.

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
