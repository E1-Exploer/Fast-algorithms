# 用四个算子改写单细胞算法求值以降低时间与内存开销

**英文题目：** Rewriting single-cell algorithm evaluation with four operators to reduce time and memory

**短题：** 四个算子改写单细胞算法求值

（作者、单位与通讯作者待补）

---

## 摘要

**背景。** 在单细胞及相近的组学流程中，步骤编排和函数调用已经可以由面向生物学的智能体完成。一次分析里仍要等待的部分，落到这些函数内部的运行时间和内存占用。内存与整机价格上涨之后，个人研究者和经费有限的实验室更难按数据规模更换计算机，而单细胞矩阵仍在变大。本文用四个算子改写常用算法的求值，使它们继续计算已发表的估计量，同时缩短核时间、减少临时存储，从而减少算法运行期间的空等。

**方法。** 本文将同一估计量的求值改写归纳为四个算子：把逐对象的双线性运算写成矩阵乘，用计数、排序或低维投影代替估计量不读取的中间量，在分块上求值同一计算图，以及在多次查询之间复用已经算过的排名、随机计划和对照结构。对照以数据集 × 任务为单元。每个单元启动三个新进程，进程内先运行改写实现、再运行作者代码。核时间从矩阵进入内存且相应语言包完成导入之后开始，在结果写出之前结束。主对照将 BLAS、OpenMP 与算法线程上限均设为 1。测量机为 AMD EPYC 7543（16 个逻辑 CPU，MemTotal 96,806,260 kB）。预先规定的数值标准是最大绝对误差小于 \(1\times10^{-6}\)；软件包测试若写明了更宽的容差，则沿用该容差。随机数发生器不同的树模型改报 Spearman 相关。

**结果。** 在已计时的公开矩阵上，基因集分数和默认 `viper()` 与作者输出的最大绝对误差为 0，或落在约 \(1\times10^{-15}\) 至 \(1\times10^{-13}\)。Hallmark singscore 在四个约 800 细胞的子集上，作者中位核时间与改写实现之比为 29.0–31.1。共享初值的 Brunet 更新在 2000 步后，重构矩阵的最大绝对误差为 \(1.70\times10^{-13}\)。双方都调用 `irlba` 时，PAGODA2 第一主成分的改写实现更慢（PBMC 上中位数之比 0.28）。GENIE3 重要性的 Spearman 相关为 0.985；GRNBoost2 为 0.618，NicheNet 多配体森林的 Gini 重要性为 0.646。加速比只在单个任务内计算。

**结论。** 在已经完成作者对照的矩阵上，多数计算核的核时间缩短，输出仍对应原来的估计量，从而在现有机器上减少一部分空等。缩短的幅度随任务变化，也有个别路径更慢。本文不构成新的生物学发现。

---

## 引言

单细胞以及与之相近的组学分析里，流程编排和软件函数调用已经可以由面向生物学的智能体完成。化学实验中，Coscientist 与 ChemCrow 先让大语言模型调用仪器和化学工具，并执行多步操作 [1,2]。此后，Virtual Lab 用一组分工的智能体设计纳米抗体，再交由实验检验 [3]；Co-Scientist 用多个智能体提出研究假设并互相评审 [4]。单细胞和生信流程上，同一做法已经接到领域函数：CellAgent 用自然语言组织单细胞分析 [5]，GeneAgent 查询基因集数据库并核对自身注释 [6]，Biomni、BioMaster 与 BioAgents 把文献、数据库和生信软件连成可执行的工具链 [7–9]。2026 年 6 月发布的 Claude Science 把基因组、单细胞、蛋白质组和化学信息学的连接器与分析技能放进同一工作台，由协调智能体调用这些函数，并保存可回溯的运行记录 [10]。这些系统调用的仍是已发表软件里的函数。Scanpy 与 Bioconductor 的分析指南又把这些函数收成可重复的工作流 [11,12]。智能体按名称调用 GSVA、AUCell、singscore、VAM、模块分数或 VIPER 时，返回的仍是相应论文定义的估计量 [13–18]；配体活性、转录因子扰动、非负分解和基于树的调控网络也是如此 [19–23]。函数能够被正确调起之后，一次分析还要多久，取决于这些估计量在作者实现里如何求值：基因集要不要对每个集合重新排序，分解要不要对每个秩各做一次，树的每个节点要不要重新扫描全部样本。矩阵更大时，这些重复计算变成分析过程中的空等，也在内存里留下用过即弃的中间张量。

内存与整机涨价之后，个人和经费有限的课题组更难靠更换计算机来跟上数据规模。2026 年的行业预测把第一季度常规 DRAM 合同价上调 90%–95%，个人电脑用 DRAM 至少翻倍，全年个人电脑平均售价上调 17%；主流笔记本若要维持原毛利率，可比配置的售价约需上调 80% [24–27]。单细胞 RNA 测序出现后的十年里，单次实验能够测定的细胞数持续呈指数增长 [28]。到 2020 年，已发表的单细胞转录组研究超过 1000 项，鉴定出的细胞类型数与所分析的细胞数成比例 [29]。高通量转录组方法迄今已分析数亿个单细胞；CZ CELLxGENE Discover 在 2025 年报告，其收录的社区数据超过 9300 万个不重复细胞，并且仍在增加 [30]。2020 年的综述要求这些数据同时做到两件事：计算上高效，统计上可靠；并指出已有方法尚未把可扩展性完全解决，实验规模还会继续增加 [31]。分子结构计算遇到同一类开销。AlphaFold 将残基对的几何更新写成三角运算；AlphaFold 3 与 Boltz-2 仍把主要时间和显存花在随系统大小呈三次方增长的步骤上 [32–34]。2026 年 9 月，Claude 在 Claude Science 中改写了三十余个开源生物分子模型的推理：Exact 模式按逐位复现原输出设计，14 个结构预测模型的前向传播平均加快 1.6 倍；Fast 模式对 13 个模型平均加快 4.1 倍，合并接口基准上可接受预测所占比例的变化不到一个百分点 [35]。低内存模式使超过 10,000 个 token 的复合物能在单个 8 卡节点上预测。这些改写保留原来的模型权重。单细胞流程里与此对应的冲突是，作者实现把估计量并不读取的中间量展开之后，核时间与临时内存在个人计算机上先于生物学问题挡住分析。沿同一原则，本文把质量放在估计量本身：四个算子改写求值路径，使已发表的估计量在更短的核时间和更少的临时存储下完成。

本研究的目的，是用统一的四个算子改写这批已经常用的算法，在个人和经费有限的机器上缩短核时间、减少临时存储，从而把空等从分析流程里拿掉。四个算子都作用在原估计量的求值上。张量化把共享同一种双线性形式的逐对象乘法写成一次矩阵乘。充分统计量约化只保留估计量真正读取的计数、一次稳定排序或低维投影。流式与分块利用整数加法的可结合性，沿自举轴或基因轴累加，避免展开整份高阶张量。结构复用把对称亲和、共享排名和共享对照网络只算一次。线程数和计算设备属于实现，不另算一个算子。目的是否达到，用作者代码在同一批预先固定的公开矩阵上检验：记录核时间、进程峰值常驻内存和输出差。基因集评分、默认 VIPER、共享初值下的 Brunet 迭代 [21]、CellOracle 的系数 [20] 和 CSOmap 的亲和力 [36] 作逐元素比较。GENIE3、GRNBoost2 和 NicheNet 的多配体随机森林使用不同的随机数发生器，只比较排序。双方同用 `irlba` 时，PAGODA2 更慢，该结果仍予保留 [37]。全文不报告新的细胞类型、通讯关系或调控关系。

---

## 材料与方法

### 四个求值算子

#### 算子 A 张量化处理

张量化处理同一双线性形式被逐个对象重复套用的步骤。对象轴提升为矩阵的一维之后，这些乘法在同一次矩阵乘或同一次批处理中完成。第三级基本线性代数子程序把矩阵–矩阵乘列为基础运算，用来取代一串矩阵–向量乘 [38]。每个对象读到的仍是原来的乘积，估计量因此不变，变的是乘积的组织方式。CellOracle 的 bagging ridge 把各袋设计矩阵的 Gram 矩阵和 Cholesky 分解放进同一次批计算 [20]。Brunet 的乘法更新把 \(W^{\mathsf T}(V/WH)\) 与 \((V/WH)H^{\mathsf T}\) 写成矩阵乘，再用 \(W\) 的列和与 \(H\) 的行和归一化 [21]。回归树或分类树在提交一次分裂之前，先在当前节点上同时评估本轮抽到的全部候选特征。

#### 算子 B 充分统计量约化

充分统计量约化处理估计量只通过汇总量读取数据的步骤。若估计量只通过样本的一个函数读取数据，该函数即充分统计量 [39]；关系数据中的聚合算子也只保留分组后的汇总量 [40]。计数、和、平方和、一次稳定排序，以及打分实际使用的低维投影，就是本文这些估计量的充分统计量，估计量不读取的中间张量不再展开。基因集 z 分数、VAM 距离和 AddModuleScore 读取列均值与列方差，这组矩只需计算一次 [16,17]。分类树的 Gini 下降由节点内各类的计数决定，回归树的方差下降由样本量、和与平方和决定。Brunet 的归一化使用 \(W\) 的列和与 \(H\) 的行和，归一化因此不必再扫描因子矩阵。

#### 算子 C 流式与分块

流式与分块把同一计算图限制在内存能够容纳的块上，再把各块的部分结果合并为原估计量。面向高速缓存的分块算法把同一计算放进缓存能够容纳的块内，以减少对主存的访问 [41]。整数加法可结合，沿自举轴或基因轴分块累加与一次累加相同。浮点矩阵乘的分块只改变累加顺序：Brunet 更新按行分块时，与一次完整矩阵乘在相同初值上的因子最大绝对误差不超过 \(1\times10^{-10}\)。树节点保存样本下标的起止位置，分裂时按区间读取配体矩阵或表达矩阵。峰值内存随当前块和输出增长。

#### 算子 D 结构复用

结构复用只计算一次那些在多次查询中保持不变的对象，随后的查询直接读取这份结果。编译器中的公共子表达式消除同样把重复出现的同一计算只保留一次，再在各使用处读取结果 [42]。可复用的对象包括对称亲和、细胞内排名、一轮提升中的残差，以及更新过程中尚未改变的因子。singscore 在全部基因集之间共享同一次细胞内排名 [15]。深度为 1 的树桩在全部靶基因之间共享候选特征和阈值。Boosting 在一轮内部复用残差。Brunet 更新 \(H\) 时沿用当前的 \(W\)，\(H\) 改变后再计算新的 \(WH\)。线程数和计算设备决定上述算子如何执行，不另算一个算子。

### 矩阵与基因集

使用的数据为 10x Genomics 外周血单个核细胞 [43]、Kang 等的刺激后外周血单个核细胞 [44]、肺腺癌表达矩阵、卵巢 CD4 T 细胞矩阵、GSE39582 [45] 和 GSE17536 [46]。基因集与调控资源为 MSigDB Hallmark 7.5 [47]、KEGG [48]、DoRothEA [49]、NicheNet 配体–靶矩阵 [19] 和 CSOmap 的 TPM 与配体–受体表 [36]。

### Benchmark 设置

比较单元是一个预先固定的矩阵子集乘一个任务。子集在随机种子 21 下抽取。计数矩阵按选定细胞的全部父基因计算文库大小，变换为 \(\log(1+\mathrm{counts}/\mathrm{library}\times10^{4})\)，再按方差选取基因；已经标准化的矩阵保留其存储值。每个单元启动三个新进程，进程内先运行改写实现，再运行作者代码，三次时间全部保留并报告中位数。核时间从矩阵进入内存且相应软件包完成导入之后开始，在结果写出之前结束。进程峰值常驻内存由 `/usr/bin/time -v` 读取，包含解释器。主对照将 OpenBLAS、OpenMP、MKL 与算法线程上限设为 1。4 与 16 线程只用于 PBMC 800×2000 和卵巢 CD4 788×2000 上的 singscore 与 GSVA z-score，不与单线程对照合并；16 为本机逻辑 CPU 数。运行超过 180 秒或非零退出的进程记为删失，并保留在补充数据中。加速比取同一单元内作者中位核时间与改写实现中位核时间之比，不跨任务平均。规模阶梯使用种子 21 的合成矩阵。两侧核时间都短于 30 秒时取三个新进程的中位数，否则该档只保留一个进程。作者核时间超过 180 秒、进程非零退出或内存不足时只记一次删失；若删失前已经写下核时间，补充数据保留该时间，但不计算比值。改写实现的单进程墙钟上限为 1020 秒，核时间上限为 900 秒，超过则删失。作者臂已经删失之后，以及后来改为只测改写实现之后，不再启动作者进程。

作者臂、通过标准和树模型参数见表 1。树模型的改写实现使用线性同余发生器，与作者代码比较排序。

**表 1.** 作者软件、通过标准与树模型设置。

| 项目 | 设置 |
|---|---|
| R / Python | 4.5.3 / 3.12 |
| singscore | 1.30 |
| GSVA | 2.4.4 |
| AUCell | 1.32 |
| NMF | 0.28，`method="brunet"`，`seed="nndsvd"` |
| CellOracle | 0.18.0，`Net.fit_genes` |
| Arboreto | `genie3`，`grnboost2` |
| 逐元素通过标准 | 最大绝对误差 \(<1\times10^{-6}\) |
| CellOracle 全部统计量 | 该包测试的绝对容差 \(2\times10^{-4}\) |
| PLAGE | 比较前对齐符号 |
| PAGODA2 | Gram 主奇异值与 `irlba` 分开记录 |
| 无作者函数的任务 | 只记录改写实现 |
| 局部核 | 不与完整调用放在同一行 |
| GENIE3 | 1000 棵回归树，每次分裂的特征数为平方根 [22] |
| GRNBoost2 | 学习率 0.01，子样本比例 0.9，特征比例 0.1，树深 3，最多 5000 轮，早停窗口 25 轮 [23] |
| NicheNet，`single=FALSE` | 1000 棵分类树，`mtry` 取指数，默认 2 [19] |

表注. 规模阶梯的逐档核时间、峰值内存和删失记在补充数据的「规模阶梯」工作表。删失档不计算时间比。CellChat 与 WGCNA 早先的合成墙钟把改写实现的线程上限设为 16，不是本表的线程上限 1，也不进入图 2。85.7% 的内存削减比较的是两个改写版本，不是与作者 CellChat 的比较。

---

## 结果

各单元三次进程的核时间、峰值内存和误差列在补充数据 `data/results_source.xlsx`。下面五节用图比较这些记录。时间比和内存比都只在同一单元内计算：时间比取作者中位核时间除以改写实现中位核时间，内存比取两侧进程峰值常驻内存的中位数之比，不跨任务、也不跨机型平均。

### 时间与内存对比

图 2 按任务合并各数据集的比值，纵轴不标数据集。柱端是同一任务在各数据集上比值的中位数，线段是其中的最小值到最大值；只有一个数据集的任务没有线段。横轴是对数坐标，竖线是 1 倍；竖线右侧表示改写实现更短或更省内存，左侧表示更慢或占用更多。颜色按算法区分，各栏按中位数从高到低排列。这个中位数只在同一任务的数据集之间计算，不把不同任务收成一个加速比。Hallmark singscore 的时间比从 GSE17536 的 14.4 到约 800 细胞子集的 29.0–31.1。同一 PBMC 矩阵换成 154 个 KEGG 集合后，作者中位数由 2.725 秒增至 7.307 秒，改写实现由 0.094 秒增至 0.101 秒，时间比成为 72.6。GSVA z-score 的时间比从 GSE17536 的 13.7 到 GSE39582 的 131。同一 PBMC 矩阵上，ssGSEA 为 18.3，z-score 为 45.0。AUCell 在 PBMC 和肺腺癌上为 226 和 168。这些差异随集合定义和矩阵形状变化，不能收成一个评分加速比。

CellOracle 完整 `Net` 的时间比为 61.2（2.413 秒对 147.623 秒）。NicheNet `single=TRUE` 为 82.9，`single=FALSE` 为 1.27。Brunet 2000 步为 3.63。GENIE3 为 6.00，GRNBoost2 为 1.83。PAGODA2 的 Gram 路径在 PBMC 和卵巢 CD4 上为 11.0 和 13.0。双方都调用 `irlba` 时，时间比落到竖线左侧，为 0.28 和 0.24，改写实现更慢 [37]。scTenifoldNet 与 scTenifoldKnk 不进入图 2。它们各自 README 中的 Historical runtime / Runtime (historical) 细胞×基因阶梯画在图 7：每一档同时给出 Official (published) 与 Local Fast，不收成一个中位数。

图 2B 只画两侧都记录了峰值常驻内存的任务，内存含解释器。PBMC 800×2000 的 singscore 为 162 MiB 对 1060 MiB，内存比 6.54；GSVA z-score 为 68 MiB 对 1005 MiB，内存比 14.8。NicheNet 多配体森林为 241 MiB 对 1618 MiB，内存比 6.71。CellOracle 两侧都约为 290 MiB，内存比 1.00。`single=TRUE` 的 NicheNet 没有成对的峰值内存，因此只出现在时间比一栏。作者进程运行于 R 时，内存差同时包含解释器和数值临时量。

线程上限 1、4、16 只比较两个子集上的 singscore 与 GSVA z-score，记在补充数据里，不并入图 2。singscore 的改写实现保持在 0.093–0.105 秒，作者实现没有随线程上限下降。GSVA z-score 的作者时间随线程上限上升：PBMC 上 1、4、16 线程的中位数为 0.959、2.215 和 2.486 秒。这一组里更大的比值来自作者实现变慢，所以不与图 2 的单线程比值合并。

CellChat 与 WGCNA 不进入图 2。已保存的合成墙钟把改写实现的线程上限设为 16，不是上面的单线程核时间 [54,55]。CellChat 1,000 个细胞、200 个配体–受体、20 次自举为单次运行，墙钟 3.981 秒对 0.351 秒，时间比 11.3，峰值内存 646 MiB 对 152 MiB，内存比 4.24。5,000 个细胞、500 个配体–受体、100 次自举也是单次运行，墙钟 130.043 秒对 6.632 秒，时间比 19.6，峰值内存 958 MiB 对 1343 MiB，内存比 0.71，改写实现占用更多。20,000 个细胞、3,233 个配体–受体取种子 21、22、23 的中位数，作者墙钟 1579.741 秒，改写实现 59.206 秒，时间比 26.7，峰值内存 11,658 MiB 对 33,629 MiB，内存比 0.35。这三档通讯概率的最大绝对误差为 \(1.67\times10^{-16}\)，\(P\) 值最大绝对误差为 0。这些比值留在补充数据的「先前移除」工作表。只打开算子 A、A+B 或 A+B+C 的三组在约 10 秒时以代码 2 退出，没有可报告的时间。另一次记录只比较两个改写版本，对象不是作者包：100 次自举、500 个配体–受体、20 个簇上，物化整份自举立方的冷启动峰值内存中位数为 683,948 KiB，分块计数后为 98,004 KiB，削减 85.7%；预热后的核中位数由 0.199 秒到 0.110 秒。该组线程设置为 OpenMP 8、OpenBLAS 1。WGCNA 是 2,000 个基因的无符号拓扑重叠，作者包 1.74，种子 21、22、23 的墙钟中位数为 0.556 秒对 0.0878 秒，时间比 6.33。种子 21 保存的拓扑重叠矩阵最大绝对误差为 0，通过线为 \(1\times10^{-12}\)。这一组没有成对的峰值内存。UCell、ULM 和 CellPhoneDB 没有与作者实现成对的时间，图 2 里没有对应的行。图 6 中的 CellChat 与 WGCNA 是后来线程上限为 1、只测改写实现的规模阶梯，不把上述墙钟当作那些档的作者时间。

![图 2. 单线程时间比与内存比](figures/fig2_time_memory.png)

图 7 把 scTenifoldNet 与 scTenifoldKnk 各自 README 里的细胞×基因阶梯按档画出，不是图 2 那种按任务合并的比值。（A）Net 时间；（B）Knk 时间；（C）Net 内存。橙色方点是 Official (published)，蓝色圆点是 Local Fast。时间纵轴为秒的对数；内存纵轴为 GB，数字取自 README 表，未另测。Knk 的 README 未给出成对内存，故无内存面板。八档均有两侧数值，没有删失点。

![图 7. scTenifold README 历史阶梯](figures/fig7_tenifold_readme.png)

### 算子消融实验

图 3 标出各计算核的改写用到哪些算子。填色表示用到，空白表示未用，蓝、绿、橙、朱红分别对应四个算子，格子不表示时间或内存。深度为 1 的树桩单独成行。scTenifoldNet 对应一次 Gram、secular 秩一更新、不组装稠密流形块，以及缓存的度与共享因子。scTenifoldKnk 只标敲除路径本身：多个敲除共用野生型网络，只返回分数时不再保留每个敲除的稠密矩阵。

![图 3. 各计算核使用的算子](figures/fig3_operator_occupancy.png)

图 4 按算法分栏。深色柱是启用相应算子的路径，同色浅柱是关掉这一步之后的路径，柱从 0 起算。颜色按算法区分。singscore 每集合重新排名为 3.095 秒，共享一次排名为 0.094 秒；共享之后，逐集合循环为 0.088 秒，按细胞分块为 0.121 秒。在这个规模上，时间差主要来自排名是否重复。PAGODA2 的 Gram 路径为 0.023 秒；去掉共享列均值为 0.0351 秒，不按集合宽度分组为 0.0285 秒，用完整奇异值分解代替主特征值为 0.0930 秒。AddModuleScore、z-score 与 VAM 共用一次矩为 0.0664 秒，三次独立计算为 0.0704 秒，两者非常接近。NNDSVD 对秩 4、8、12 做一次 Gram 为 0.250 秒，三个秩各分解一次为 0.774 秒。深度为 1 的树桩在合成的 80×30 设计、20 棵树上，复用中心化为 0.0118 秒，每个块重新中心化为 0.0079 秒，输出差为 0。这一栏里复用没有缩短时间。scTenifoldKnk 在 128 个基因、3 个敲除上比较保留敲除矩阵和只返回分数，中位时间 0.01093 秒与 0.01089 秒。scTenifoldNet 的 2000 基因是单次运行：secular 路径 13.5 秒，换成直接奇异值分解为 7914 秒；该组测于距离下限加入之前，原始 Z 分数未达到 \(1\times10^{-8}\) [52,53]。

![图 4. 算子消融的核时间](figures/fig4_ablation.png)

### 真实数据误差分析

图 5A 是逐元素比较的最大绝对误差，纵轴为对数坐标。空心圆表示误差为 0，画在坐标下限，不表示 \(1\times10^{-16}\)。全部 singscore、两条 AUCell，以及 CSOmap 八个规模上的亲和力都是 0。AUCell 两侧使用同一次 R 排名。GSVA 的 z-score、PLAGE 与 ssGSEA，AddModuleScore 和默认 VIPER 落在 \(3.30\times10^{-15}\) 至 \(2.02\times10^{-14}\)。VAM 为 \(2.27\times10^{-13}\) 和 \(5.68\times10^{-13}\)。AddModuleScore 使用 Seurat 以 `nbin=24`、`ctrl=50` 抽出的同一组对照基因 [17]。`viper()` 取函数默认值：`method="none"`、`minsize=25`、`pleiotropy=FALSE`、`bootstraps=0`，DoRothEA 筛选后保留 30 个转录因子 [18,49]。多效性和自举次数大于 0 的设置未比较。

NicheNet `single=TRUE` 的 AUROC、AUPR、校正 AUPR 和 Pearson 相关，最大绝对误差为 \(2.11\times10^{-15}\) [19]。Brunet 在两侧共用同一个 R 种子时，2000 步后重构矩阵的最大绝对误差为 \(1.70\times10^{-13}\) [21]。计时所用的改写实现自行计算 NNDSVD，并把零元填为平均值；R 的种子保留零元。因此图 2 里的 Brunet 时间比的是完整调用，图 5 里的误差比的是更新公式。NNDSVD 一次分解与三次分解在三个秩上的最大绝对误差为 \(1.31\times10^{-14}\)、\(3.03\times10^{-14}\) 和 0。PAGODA2 的 Gram 主特征值相对作者 `irlba` 为 \(9.04\times10^{-9}\) 和 \(1.41\times10^{-9}\)，这是两种奇异值程序之间的差 [37]。双方同用 `irlba` 后为 \(8.70\times10^{-9}\) 和 \(2.05\times10^{-8}\)。

CellOracle 的系数均值为 \(2.38\times10^{-7}\)，低于 \(1\times10^{-6}\)。3392 个共享统计量的最大绝对误差为 \(9.94\times10^{-5}\)，高于 \(1\times10^{-6}\)，仍低于该包测试容差 \(2\times10^{-4}\) [20]。图中菱形是系数均值，圆点是全部统计量。8 个靶基因、20 个 bag 的局部核不与这次完整 `Net` 合并。

图 5B 是随机数不同的三组排序相关。GENIE3 重要性的 Spearman 相关为 0.985，按靶基因平均为 0.974。GRNBoost2 为 0.618 和 0.708。两侧使用同一早停窗口，改写实现平均约拟合 195 棵树，作者实现约 27 棵 [22,23]。NicheNet 多配体森林的 Spearman 相关为 0.646，前 20 个配体中有 16 个重叠，得分最高配体的 Gini 尺度之比为 1.21 [19]。这三组保留的是排序，不是逐元素相同的重要性向量。

scTenifoldNet 的现行 Z 分数在 40 个基因、其中 12 个全零基因上检验：两侧都把低于 \(1\times10^{-12}\) 的距离先取为该下限，再做 Box–Cox，取下限后的 Z 分数与作者距离相差约 \(1\times10^{-13}\) [52]。scTenifoldKnk 没有与作者包对照的三次中位核时间。在已保存输入的前 128 个基因和 3 个敲除上，只返回分数与保留网络使用同一 ARPACK 初值时调控分数逐位相同；中位时间由 0.01093 秒到 0.01089 秒，峰值内存由 102.36 MiB 到 105.86 MiB [53]。同一 800 个细胞、128 个基因上的默认三次敲除由 0.08827 秒到 0.08868 秒。这两次比较都在改写实现内部。

全量人类 hg38 mc9nr 顺式调控排名库下载超时，文件长度为 0，按删失记录 [50]。五 motif 测试库上恢复曲线 AUC 的最大绝对误差为 0，改写实现中位时间 \(4.63\times10^{-4}\) 秒，作者函数 4.762 秒；该库不代表全量排名，未画入图 5。VISION 只在合成的 15 近邻环上比较了 Geary 一致性，没有作者软件对象、经验 \(P\) 值和空间图 [51]。PAGODA2 的 `testPathwayOverdispersion` 只有作者臂。

![图 5. 真实数据上的输出差](figures/fig5_error.png)

### 大规模数据测试

图 6 把已有测量的优化算法画成同一套编码的小倍数。面板标题写明横轴是细胞数还是基因数，以及固定的另一维。纵轴是线程上限为 1 的核时间，取对数。蓝色圆点是改写实现，橙色方点是改为只测改写实现之前已经完成的作者实现。叉号是删失，不与前后档连成有时间的线段，也不计算时间比。超过 180 秒但已经写下核时间的作者进程，叉号标在该时间上。没有写下核时间的删失，叉号标在该面板对数坐标的顶端。种子为 21。公开矩阵到不了的档使用合成的非负或对数归一化矩阵。两侧都短于 30 秒的成对档是三个进程的中位数，更慢的档是一个进程。

基因集分数在 250 个基因上沿细胞轴上升。singscore 的改写实现完成 3,000,000 细胞，中位核时间 66.659 秒；10,000,000 细胞在分配输入时内存不足。1,000 细胞时改写实现为 0.417 秒，作者实现为 0.41 秒，改写实现并不更快。作者实现在 300,000 细胞为 116.969 秒；1,000,000 细胞的作者核时间为 381.439 秒，超过 180 秒，记为删失。GSVA z-score 的改写实现完成 10,000,000 细胞，16.831 秒。作者实现完成到 3,000,000 细胞的 109.943 秒；10,000,000 细胞的作者进程因读取长度的整数溢出退出，没有核时间。PLAGE 的改写实现完成 10,000,000 细胞，32.585 秒，作者进程在该档内存不足。ssGSEA 的改写实现完成 10,000,000 细胞，261.887 秒；作者实现在 100,000 细胞的核时间为 206.998 秒，超过 180 秒。AUCell 与 VAM 的改写实现都完成 10,000,000 细胞，分别为 71.338 秒和 19.867 秒。作者实现在 1,000,000 细胞的核时间分别为 377.413 秒和 219.535 秒，都超过 180 秒；此前最后一档成对时间是 300,000 细胞的 126.099 秒与 57.89 秒。VIPER 的改写实现完成 10,000,000 细胞，219.610 秒。1,000 细胞时作者实现更短，0.104 秒对 0.424 秒。作者实现最后完成的成对档是 1,000,000 细胞的 72.805 秒；3,000,000 细胞的作者核时间为 215.3 秒，超过 180 秒。AddModuleScore 固定 2,000 个基因。改写实现完成 1,000,000 细胞，27.945 秒，作者进程在该档内存不足；3,000,000 细胞的改写实现也内存不足。

PAGODA2 的 Gram 路径固定 400 个基因。改写实现完成 10,000,000 细胞，345.566 秒，作者进程在该档内存不足。两侧都完成的最大档是 3,000,000 细胞，改写实现 60.500 秒，作者实现 111.917 秒。1,000 细胞时 Gram 为 0.230 秒，作者 `irlba` 为 0.114 秒，改写实现更慢。双方都调用 `irlba` 的阶梯停在 1,000,000 细胞，改写实现 57.723 秒，作者实现 49.436 秒，改写实现在这一阶的每一档都更慢，与图 2 的 0.28 和 0.24 一致。NNDSVD 固定 2,000 个基因，改写实现完成 1,000,000 细胞，84.125 秒；作者实现在 300,000 细胞的核时间为 321.702 秒，超过 180 秒。Brunet 为秩 8、2,000 次迭代、基因固定 2,000。作者实现在 4,000 细胞的核时间为 205.73 秒，超过 180 秒。改写实现完成 16,000 细胞，531.423 秒；32,000 细胞在 1020 秒墙钟处被终止，没有写下核时间。

NicheNet `single=TRUE` 的轴是靶基因，配体 24 个。这一阶只测了改写实现，10,000,000 基因的核时间为 71.660 秒。`single=FALSE` 为 32 个配体，阶梯停在 20,000 基因，370.707 秒，没有新的作者时间。图 2 里的 82.9 和 1.27 仍是公开矩阵上的成对核时间，不由这条阶梯平均得到。WGCNA 的轴是基因，无符号拓扑重叠。只测改写实现时，32,000 基因完成，616.272 秒，峰值常驻内存中位数 23,519 MiB。这不是时间比 6.33 的那次 16 线程墙钟。CellChat 的这条阶梯是 80 个基因、40 对单基因配体–受体、4 个簇、20 次自举、种子 21，线程上限 1，并且 `CELLCHATFAST_BOOT_WORKERS=1`。改写实现完成 1,000,000 细胞，305.282 秒；3,000,000 细胞的核时间为 919.232 秒，超过 900 秒，记为删失。它不使用 11.3、19.6 和 26.7。

GENIE3 固定 12 个基因、1,000 棵树。改写实现完成 12,000 细胞，775.472 秒；30,000 细胞在墙钟处被终止，没有核时间。GRNBoost2 用同一基因数和最多 5,000 棵树，完成 5,000 细胞，432.245 秒；15,000 细胞同样在墙钟处被终止，没有核时间。CellOracle 的合成设计是 40 个基因、8 个靶、200 个 bag，完成 3,000,000 细胞，699.806 秒；10,000,000 细胞在墙钟处被终止，没有核时间。这些是改写实现自己的阶梯，不替代图 5 里随机数不同的排序相关，也不把图 2 的 61.2、6.00 和 1.83 收成一个数。

scTenifoldNet 的轴是基因：两个条件各 500 个细胞、10 个网络，用的是现行 secular 定义。改写实现完成 5,120 基因，69.477 秒。scTenifoldKnk 是一个 500 细胞的矩阵、敲除 g0、10 个网络，完成 5,120 基因，25.912 秒。这两条都只测了改写实现。它们与距离下限加入之前的 2,000 基因单次运行分开：那次作者包 7365 秒、峰值内存 2.490 GB，当时的实现 13.5 秒、峰值内存 1.356 GB，原始 Z 分数未达到 \(1\times10^{-8}\)，不是这条阶梯的中位数 [52]。CSOmap 早先八档仍是成对核时间，核为 `getAffinityMat(denoise=20)` 与 `runExactTSNE_R(max_iter=50, seed=0)`。300×1000 为 0.021 秒对 0.322 秒，7500×7500 为 23.848 秒对 120.247 秒，八档亲和力的最大绝对误差都是 0；该实验没有组织坐标，不解释为空间迁移 [36]。新的档只跑安装版本，基因取演示矩阵中方差最高的 1,000 个。30,000 细胞完成，402.609 秒，峰值常驻内存中位数 31,283 MiB。没有为 10,000,000 细胞分配 \(N\times N\) 亲和矩阵。PBMC 上 GSVA z-score 的嵌套子集仍是早先的成对核时间：从 800×2000 到 2700×10000，改写实现由 0.021 秒增至 0.129 秒，作者实现由 0.959 秒增至 5.054 秒，误差仍在 \(10^{-15}\) 至 \(10^{-14}\)。2700×10000 的峰值内存中位数为 649 MiB 与 2599 MiB。这组不画进图 6。

![图 6. 各优化算法的规模阶梯](figures/fig6_scale.png)

### 不同机器型号上的时间比与内存比

这一节比较同一任务在不同处理器和内存配置上的时间比与内存比。比值的定义与图 2 相同：时间比是作者中位核时间除以改写实现中位核时间，内存比是两侧进程峰值常驻内存中位数之比。每个机型都沿用 Benchmark 设置里的三个新进程、核时间边界和线程上限 1，不把不同机型的比值平均成一个数。

目前只完成一台机器，AMD EPYC 7543，16 个逻辑 CPU，MemTotal 为 96,806,260 kB。这台机器上的时间比和内存比就是图 2。笔记本、台式机和其他服务器型号尚未按同一协议计时。后补的机型将使用同一批预先固定的矩阵和任务，分别报告时间比与内存比；在那些测量写入之前，这一节不填写其他型号的数字。

---

## 讨论

时间比的方向由算子 A 与第三级基本线性代数子程序的同一条恒等决定：作者代码把乘法留在逐对象循环里时，一次矩阵–矩阵乘取代这一串矩阵–向量乘，每个对象读到的乘积保持不变 [38]。CellOracle 的 bagging ridge 把各袋设计矩阵的 Gram 与 Cholesky 分解放进同一次批计算 [20]。同一恒等也把多个秩上重复的分解收成一次 Gram。双方都调用 `irlba` 时，PAGODA2 两侧已经共享同一种因子分解，作者循环里没有可替换的矩阵–向量层，改写实现因此更慢 [37]。图 6 里这条双方 `irlba` 的阶梯在已测各档仍然更慢；1,000 细胞的合成 VIPER 也是作者实现更短，0.104 秒对 0.424 秒。这些档不收成一个总加速比。比值随矩阵形状和基因集定义变化，并按任务保留。

算子 B 留下的计数、一次稳定排序或低维投影，就是 Fisher 所说的充分统计量：估计量只通过样本的这一函数读取数据 [39]。Gray 等的数据立方把分组后的计数与合计定义为聚合算子，后续计算读取的是聚合 [40]。基因集分数读取一次细胞内排名、一组列矩，或打分实际使用的低维投影。作者实现按集合重复构造这份统计量，集合增多时代价沿集合轴增加；改写只构造一次。CellChat 已发表的 \(P\) 值读取自举计数 [54]。沿自举轴的分块累加与一次累加相同，整份概率立方对这个 \(P\) 值是可选的物化。树的分裂准则读取的也是节点计数或矩。

充分图如何驻留，由算子 C 与算子 D 决定。缓存分块把同一计算放进能够容纳的块，再合并为原来的估计量 [41]，可合并的临时量留在当前块内。公共子表达式消除把重复子式只留一份，使用处改为读取 [42]，对称亲和、共享排名和共享对照网络因此只计算一次。85.7% 的内存削减来自两个改写版本的比较：一版物化整份立方，一版改为分块计数。在相同输入上，恒等变形与充分统计量替换保持已发表的估计量，所用参数属于该估计量自己的定义。Lähnemann 等要求单细胞方法同时可扩展、统计上可靠 [31]，前者由求值路径承担，后者由这一估计量承担。

智能体已经在接管单细胞分析中的流程编写与函数调用 [5–10]。AlphaFold、AlphaFold 3 与 Boltz-2 以权重定义模型 [32–34]。快速路径可以坐在精确路径旁边：Exact 模式按原输出复现，Fast 模式改写实现并保留权重 [35]。智能体写出或改写一条单细胞分析流程，或在精确路径旁为结构模型交付一条快速路径时，原先耗在逐对象循环、重复统计量与临时立方中的时间从分析中移出。流程返回的量保持为已发表的估计量，分析本身因此加速。四个算子完成这一缩短：映射成批，只保留估计量读取的统计量，累加分块，共享子式只计算一次。Scanpy 与 Seurat 一类接口可以保持稳定 [11,17]，其下由智能体维护的路径可以移动。

设计一种新算法时，设计者应先询问过程本身是否含有重复计算，或含有结果并不读取的步骤：对同一对象重复施加的映射，按每个集合重建的统计量，已发表的量只读取计数时仍被物化的整份立方，以及在每次使用处重新计算的共享子式。它们在过程初次写成时就可以用同样的四个操作去掉。智能体提出一种新的单细胞方法，或在结构模型旁提出一条快速路径时，生物学上的新意旁边还有这一项核对。

---

## 图注

**图 1. 四个求值算子。** 示意图，没有测量数据。四个算子改写求值的组织方式，估计量保持为已发表的那个量。（A）张量化：同一双线性形式沿对象轴收成同一次矩阵乘。（B）充分统计量：估计量只保留计数、一次排序或低维投影。（C）流式与分块：同一计算图在行块或节点区间上累加，再合并为原来的估计量。（D）结构复用：排名、随机计划或对照网络计算一次，供后续查询读取。图中不编码核时间或进程峰值常驻内存。

**图 2. 按任务合并的加速比与内存比。** 线程上限为 1，机器为 AMD EPYC 7543。加速比 = 作者实现核时间中位数 / 改写实现核时间中位数；内存比 = 作者进程峰值常驻内存中位数 / 改写实现进程峰值常驻内存中位数。峰值常驻内存以 MiB 计，MiB = rss_kb/1024，含解释器。大于 1 表示改写实现更快或峰值更低，小于 1 表示更慢或峰值更高。横轴为比值的对数，竖线为 1 倍基线。每个数据集的比值由该单元三个新进程的中位数相除得到。每一行是一个任务。条的端点是该任务各数据集比值的中位数，线段是这些比值的最小到最大，不是置信区间，也不是三个进程的范围，并且不跨任务平均；只有一个数据集的任务不画线段。（A）加速比。（B）内存比。PAGODA2 的 Gram 与双方 irlba、NicheNet 的 single=TRUE 与 single=FALSE、singscore 的 KEGG 各自成行。scTenifoldNet 与 scTenifoldKnk 不进入本图，其 README 历史阶梯见图 7。颜色按算法族：蓝为基因集分数，浅蓝为 VIPER，黄为 PAGODA2，绿为 Brunet，橙为 NicheNet，粉为 CellOracle，酒红为 GENIE3 与 GRNBoost2。各面板内按中位数从高到低排列。NicheNet single=TRUE 没有成对的峰值常驻内存，未绘入 B。图中坐标轴与图例为英文。

**图 3. 各计算核的算子占用。** 行是计算核，列是四个算子。（A）张量化，蓝；（B）充分统计量，绿；（C）流式与分块，橙；（D）结构复用，朱红。填色表示该核的改写使用该算子，空白表示未使用。格子不表示核时间或内存。线程不是算子。深度为 1 的树桩单独成行。

**图 4. 算子消融的核时间。** 七栏，每栏一个算法，颜色按算法区分。横轴为核时间（秒），柱从 0 起。深色为相应算子开启，同色浅色为关闭该步骤后的路径。有三次进程的栏，线段是这三次核时间的最小到最大，不是置信区间。singscore 与 PAGODA2 为 PBMC 800×2000。Shared moments 一栏是 AddModuleScore、GSVA z-score 与 VAM，深色为共用一次矩，浅色为分别计算。NNDSVD 一栏的秩为 4、8 与 12，深色为三个秩共用一次 Gram，浅色为各秩分别分解。Stumps 一栏为合成的 80×30 设计、20 棵树。scTenifoldKnk 是改写实现内部的 128 个基因、3 个敲除：浅色保留敲除矩阵，深色只返回分数。scTenifoldNet 是 2000 基因的单次运行，深色为 secular 路径，浅色为直接奇异值分解，测于距离下限加入之前，原始 Z 分数未达到 \(1\times10^{-8}\)。图中文字为英文。

**图 5. 真实数据上的输出差。** 颜色按算法族：基因集分数为蓝，VIPER 为浅蓝，PAGODA2 为黄，Brunet 为绿，NicheNet 为橙，CellOracle 为粉，CSOmap 为黑。（A）逐元素最大绝对误差，纵轴为对数。实心圆是一次成对比较的最大绝对误差；同一任务上的多个点来自不同比较单元。空心圆表示误差为 0，画在坐标下限，不表示 \(1\times10^{-16}\)；CSOmap 八个规模的亲和力都是 0，空心圆叠在下限。灰色虚线为逐元素通过标准 \(1\times10^{-6}\)，橙色点线为 CellOracle 全部统计量的容差 \(2\times10^{-4}\)。CellOracle 的圆点是共享统计量的最大绝对误差，菱形是系数均值。（B）随机数发生器不同时的 Spearman 相关，横轴从 0 到 1。酒红两条为 GENIE3 的全部条目和按靶基因平均，浅紫两条为 GRNBoost2 的同样两个量，橙色为 NicheNet 多配体森林。图中文字为英文。

**图 6. 各优化算法的规模阶梯。** 小倍数，同一套编码。横轴为细胞数或基因数，面板标题写明轴和固定的另一维；纵轴为线程上限 1 的核时间（秒），对数坐标。蓝色圆点为改写实现，橙色方点为改为只测改写实现之前已经完成的作者实现。点是该档保留的进程中位数。叉号为删失，不与相邻点相连，也不表示时间比。作者核时间超过 180 秒但已经写下时间的，叉号标在该时间上；没有核时间的删失标在该面板对数坐标的顶端。CellChat 与 WGCNA 的蓝色曲线是线程上限 1 的改写实现，不是此前线程上限 16 的墙钟。CSOmap 在 1,000、5,000 和 7,500 细胞上各有两个基因数，故同一横坐标有两个点。图中文字为英文。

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
10. Anthropic. Claude Science, an AI workbench for scientists, is now available. 2026 Jun 30. https://www.anthropic.com/news/claude-science-ai-workbench. Accessed 2026 Sep 28.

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
24. Reuters. TrendForce sees chip prices surging 90–95% in Q1 from previous quarter. 2026 Feb 2. https://www.reuters.com/technology/trendforce-sees-chip-prices-surging-90-95-q1-previous-quarter-2026-02-02/. Accessed 2026 Sep 28.
25. TrendForce. Memory price outlook for 1Q26 sharply upgraded; QoQ increases of all product categories to hit record highs. 2026 Feb 2. https://www.trendforce.com/presscenter/news/20260202-12911.html. Accessed 2026 Sep 28.
26. IDC. PC market enters volatile territory as memory shortage persists through 2027. 2026 Jun 2. https://www.idc.com/resource-center/blog/pc-market-enters-volatile-territory-as-memory-shortage-persists-through-2027/. Accessed 2026 Sep 28.
27. TrendForce. Improved CPU supply narrows 2026 global notebook shipment decline to 9.4%, but brands still face heavy cost pressure. 2026 Sep 4. https://www.trendforce.com/presscenter/news/20260904-13217.html. Accessed 2026 Sep 28.
28. Svensson V, Vento-Tormo R, Teichmann SA. Exponential scaling of single-cell RNA-seq in the past decade. Nat Protoc. 2018;13:599–604. doi:10.1038/nprot.2017.149.
29. Svensson V, da Veiga Beltrame E, Pachter L. A curated database reveals trends in single-cell transcriptomics. Database (Oxford). 2020;2020:baaa073. doi:10.1093/database/baaa073.
30. CZI Cell Science Program, Abdulla S, Aevermann B, et al. CZ CELLxGENE Discover: a single-cell data platform for scalable exploration, analysis and modeling of aggregated data. Nucleic Acids Res. 2025;53(D1):D886–D900. doi:10.1093/nar/gkae1142.
31. Lähnemann D, Köster J, Szczurek E, et al. Eleven grand challenges in single-cell data science. Genome Biol. 2020;21:31. doi:10.1186/s13059-020-1926-6.
32. Jumper J, Evans R, Pritzel A, Green T, Figurnov M, Ronneberger O, et al. Highly accurate protein structure prediction with AlphaFold. Nature. 2021;596:583–589. doi:10.1038/s41586-021-03819-2.
33. Abramson J, Adler J, Dunger J, Evans R, Green T, Pritzel A, et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. Nature. 2024;630:493–500. doi:10.1038/s41586-024-07487-w.
34. Passaro S, Corso G, Wohlwend J, Reveiz M, Thaler S, Somnath VR, et al. Boltz-2: towards accurate and efficient binding affinity prediction. bioRxiv. 2025. doi:10.1101/2025.06.14.659707.
35. Claude Science, Shuai R, Badkundri R, Fan V, Fatras K, Jarosch L, Shanehsazzadeh A. Accelerating open-source biomolecular models with Claude. Anthropic technical report. 2026 Sep 17 (updated 2026 Sep 21). https://www.anthropic.com/research/claude-uplifts-biomolecular-modeling. Accessed 2026 Sep 28.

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