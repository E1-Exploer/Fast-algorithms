# 通过批量计算、分块执行与中间结果复用降低单细胞分析的计算开销

**英文题目：** Reducing the computational cost of single-cell analysis through batching, blocking and reuse of intermediate results

**短题：** 单细胞分析中的计算优化与复用

（作者、单位与通讯作者待补）

## 摘要

单细胞分析通常在同一表达矩阵上反复计算基因集分数、调控活性和网络结构。不同任务重复进行排序、统计和矩阵分解，并保存最终输出不再需要的中间数组，增加了运行时间与内存需求。本文以现有方法的计算公式为基础，将优化归纳为批量计算、按公式保留汇总量、流式与分块、以及中间结果复用四类，并将其从单个算法扩展到多个方法的组合计算。

实验分为作者实现对照和 Fast 实现内部对照，分别报告计算时间、进程峰值内存和输出差异。在作者实现对照中，Hallmark singscore 在四个约 800 细胞的子集上加快 29.0–31.1 倍；读取同一份预生成排名时，AUCell recovery-AUC 评分在 PBMC 和肺腺癌子集上分别加快 226 和 168 倍。上述评分在共享必要随机输入的设置下与作者输出逐元素相同。在固定 GSE131907 的 800 个细胞上，跨方法共享将 AUCell、ssGSEA 和 aREA 的完整基因向量排序数量由 2,400 降至 800；10,000 基因时，相对独立 Fast 调用加快 1.53 倍，峰值内存由 466.20 降至 249.41 MiB，四份评分输出完全相同。评分与固定细胞图连接后，315 项 VISION 一致性统计量也全部相同。使用真实 cisTarget 排名数据库时，49 个集合的批量评分相对冻结旧 Fast 版本加快 1.76 倍，峰值内存由 323.61 降至 156.31 MiB，AUC 与 NES 均保持相同。

这些结果表明，在明确输入、随机过程和输出范围的条件下，减少重复计算和中间数组可以同时改善部分任务的时间与内存。收益依赖任务和规模：PAGODA2 经 R 子进程调用相同奇异值求解器的路径更慢，scTenifoldNet 的分块 PCR 以时间增加换取内存下降。随机树模型和改变早停规则的实现单独报告，不能据此主张所有方法均与上游软件等价。

## 引言

单细胞转录组数据规模持续增长，使同一数据上的多方法分析成为常见需求 [1,2,3,4]。研究者往往需要先评价基因程序，再估计转录因子或配体活性，并进一步比较调控网络或模拟基因敲除。Scanpy、Bioconductor 和 Seurat 为这些任务提供了成熟的软件基础 [5,6,7]；CellAgent、GeneAgent 和 Biomni 等系统又将自然语言与分析工具连接起来 [8,9,10]。流程的组织和调用因此更加方便，但函数被正确调用之后，计算成本仍取决于内部如何处理数据。

许多分析共享相同的输入，却分别完成相似的准备。例如，多个基因集在同一细胞中读取相同的表达排名，多个评分方法使用相同的基因均值或方差，多个回归目标可能具有相同的预测变量和抽样下标。另一方面，一些实现为了得到计数、均值或方差，先生成并保存完整中间数组。随着细胞数、集合数、抽样次数或网络大小增加，重复准备和临时存储会逐渐成为主要开销。

这种共同结构为计算优化提供了机会，也规定了复用的边界。AUCell、ssGSEA 与 aREA 都使用排名，但并列值和归一化规则并不相同；cisTarget 使用 motif 数据库排名，不能以表达排名替代；VISION 在细胞之间比较程序得分，其排名方向又不同于基因集评分 [11,12,13,14,15]。因此，复用应发生在输入和定义相同的步骤上，并保留后续方法各自的统计规则。

本研究从两个层面减少这些开销。首先，在单个方法内部，用批量计算、汇总量、分块执行和中间结果复用改写已有计算。其次，通过 CellWorkflow 在多种方法之间共享兼容的统计、排序和网络结果，再将不同尺度的评分交给同一张细胞状态图。我们分别用作者实现对照、同版本独立与共享调用对照、以及冻结旧 Fast 版本对照评价这些改动，同时记录实际减少的计算次数。研究重点是计算实现及其输出一致性；各方法的生物学解释仍由原方法及其适用条件决定。

## 材料与方法

### 四类计算优化

四类优化作用于计算的组织和中间结果。其共同前提是先明确目标公式、输入顺序、参数和随机过程，再验证改写后的输出。

**批量计算（A）。** 将多个对象上的同类运算合并为矩阵乘法或批量求解 [16]。CellOracle 的多个回归目标可以共用设计矩阵及其分解；Brunet 更新可以直接计算矩阵乘积，并使用因子矩阵的行和、列和完成归一化 [17,18]。这类改写保持对应的代数关系，浮点求和次序变化则通过数值比较评价。

**按公式保留汇总量（B）。** 当输出只读取计数、和、平方和或方差时，直接保留这些量。CellChat 的置换检验读取超过观测概率的计数，无需为该输出保存全部置换概率 [19]；CellOracle 不返回抽样系数时，可以在计算过程中汇总统计量。这里的“汇总量”仅指足以计算指定公式的信息，不对其主张一般的统计充分性。

**流式与分块（C）。** 沿细胞、基因、抽样或目标轴分块处理，使可释放的中间数组只在当前块内保留 [20]。整数计数可以直接累加；浮点归约需要检查舍入和极值。分块限制临时数组大小，但输入、输出及不可分块部分仍会占用内存。例如，CSOmap 若返回完整细胞亲和矩阵，输出空间仍随细胞数的平方增长 [21]。

**中间结果复用（D）。** 相同输入和参数下，统计量、排序、分解或网络只计算一次，供后续使用。这与消除公共子表达式的基本思路一致 [22]。共享对象在一次组合调用中显式传递；改变细胞集合、基因顺序、表达层或参数后，需要重新准备。

**表 1. 典型共享对象及其使用条件。**

| 共享对象 | 使用方法 | 必须保留的条件 |
|---|---|---|
| 基因均值、方差与标准化表达 | AddModuleScore、VAM、GSVA z-score/PLAGE | 相同细胞、表达层和基因顺序；各方法保留常数基因与对照抽样规则 |
| 一次表达排序 | AUCell、ssGSEA、aREA | 相同基因背景；分别派生随机并列秩、整数平均秩和浮点平均秩 |
| 网络构建与张量去噪结果 | scTenifoldNet 与多个 scTenifoldKnk 敲除 | 在各自对称化、方向与转置处理之前共享，参数显式一致 |
| 回归设计矩阵及 Cholesky 分解 | CellOracle 多目标回归 | 有序预测变量、抽样下标和回归参数相同 |
| 固定先验的排序及截断准备 | NicheNet、cisTarget 各自的重复查询 | 各自保持原基因背景与先验含义；两种先验不互相替代 |
| 固定图的权重、度与稀疏表示 | VISION 多列得分的一致性计算 | 细胞顺序与图权重相同；得分在细胞轴上另行排名 |

一次改写可以同时涉及多类操作，例如共享排序并按细胞分块消费排名。

### 实现与对照的范围

基因集评分对照覆盖 singscore、AUCell、AddModuleScore 以及 GSVA 的 z-score、PLAGE 和 ssGSEA [7,11,12,23,24]。VAM 仅评价对角平方距离，不含 Gamma 拟合、CDF 转换或显著性检验 [24]。VIPER-Fast 实现 aREA 内核；作者对照包含在过滤后基因背景上的 `viper()` 调用，参数为 `method="none"`、`minsize=25`、`pleiotropy=FALSE`、`bootstraps=0`，不延伸到其他 VIPER 流程 [13]。

NMF-Fast 包含 NNDSVD 初始化和固定步数的 Brunet KL 更新，不替代 R `nmf()` 的全部算法及对象流程 [18]。PAGODA2 对照限定于各基因集的领先奇异值、相应缩放量及同宽随机对照，不输出每个细胞的 PC1 得分；Gram 路径和双方采用 `irlba` 的路径分别记录 [25]。Arboreto-Fast 的共享单层树桩、GENIE3 随机森林和 GRNBoost2 分别报告。后两者使用不同于作者实现的随机数发生器，其中 GRNBoost2 还存在早停评价量的差异 [26,27]。

CellChat 的对象为通讯概率与置换 P 值计算，WGCNA 为指定类型的拓扑重叠矩阵 [19,28]。CellOracle 的完整 `Net` 调用与回归适配层、scTenifoldNet 的单次网络构建与完整网络比较、CSOmap 的亲和矩阵与空间嵌入分别界定 [17,21,29]。scTenifoldKnk 的网络准备、固定网络后的虚拟敲除和批量复用也分别记录 [30]。cisTarget 仅评价 recovery AUC/NES；VISION 仅评价给定图上的 Geary 一致性，不含随机程序、经验 P 值或完整分析对象 [14,15]。

### 数据与输入准备

作者实现对照使用 10x PBMC、Kang 等的刺激后 PBMC、肺腺癌表达矩阵、卵巢 CD4 T 细胞矩阵，以及 GSE39582 和 GSE17536 [31,32,33,34]。基因集与先验包括 MSigDB Hallmark 7.5、KEGG、DoRothEA 和 NicheNet 的配体–靶基因资源 [35,36,37,38]。计数矩阵先按选定细胞的完整父基因背景计算文库大小，再进行 $\log(1+10^4\,\mathrm{counts}/\mathrm{library})$ 变换；已经标准化的矩阵保留存储值。主要表达子集在种子 21 下抽取细胞，再按方差选取基因。

肺腺癌矩阵来自三名患者的六份自测、未发表的 10x 3′ 肿瘤与癌旁文库，无 GEO 登录号。样本为 `LC_1A/B`、`LC_2A/B` 和 `LC_3A/B`；42,227 个注释细胞经过格式化后保留 42,187 个，其中肿瘤 22,382 个、癌旁 19,805 个。计时前去掉 scAgeClock 格式矩阵中的四列元数据，保留已存表达值，抽取 800 个细胞和 2,000 个高方差基因。该材料与下述公开 GSE131907 数据分别记录。

卵巢数据为 SecActPy 0.2.0 示例 `OV_scRNAseq_CD4.h5ad`（Zenodo：10.5281/zenodo.18520356），含 788 个细胞和 27,157 个基因。保留全部细胞，标准化后选择 2,000 个高方差基因。其标签包括 402 个 `CD4_central_memory`、358 个 `CD4_Th1_like` 和 28 个 `CD4_naive`；记录未另附上游样本登录号。

跨方法共享及第二、第三轮优化统一沿用 GSE131907、种子 21 的原 800 个细胞，保持保存的细胞顺序，不重新抽样或复制扩充。2,000/10,000 基因切片按选定细胞中的原始 UMI 均值选择，不能与作者对照的高方差选基因规则混用。表达先计算 `log1p(counts / library_size × 10000)`，其中文库大小来自全部 29,634 个父基因，再除以各完整切片最大值；需要计数的方法读取保存的 counts。Hallmark 匹配后分别保留 49/50 个集合。aREA 的共享实验使用 DoRothEA A/B/C、`likelihood=1`、`minsize=20`，分别留下 21/156 个调控子，与前述 `viper()` 对照参数不同。

评分到图的组合使用同一张 PCA 20 维、排除自身的 28 近邻细胞状态图，并采用 VISION 的距离权重公式。网络组合使用保存切片的前 128 个基因，将 800 个细胞按顺序分成两组各 400 个，并对 MALAT1、FTL、TMSB4X 做三次虚拟敲除。这些分组用于计算验证，不代表生物条件比较。

真实 cisTarget 实验保留 hg38/refseq-r80/mc9nr 数据库全部 24,453 个 motif 和原 27,015 基因背景，仅载入 49 个 Hallmark 集合涉及的 897 个成员基因列。原始排名和截断阈值的背景不变。800 是定义成员来源的细胞数，不是该排名矩阵的 motif 轴长度。

### 测量协议与基线

实验按四种基线分别组织（表 2），各自报告结果，不把不同机器或不同基线的倍率合并，也不将多轮倍率相乘。

**表 2. 实验系列、比较对象与计时范围。**

| 实验系列 | 比较对象 | 环境与重复 | 核时间范围 |
|---|---|---|---|
| 作者实现主对照 | 指定作者函数与改写实现 | Linux、AMD EPYC 7543、16 个逻辑 CPU；每侧三个新进程，每次先 Fast 后作者 | 外层导入和表达读入后至最终写出前；区间内的排名/对照读取及 R 子进程适配计入 |
| 跨方法共享 | 同版本 Fast 独立调用与共享调用 | macOS arm64；每侧三个新进程，交替顺序 | 组合准备与计算；排除导入、公共输入读取、公共集合/先验匹配及写出 |
| 第二轮优化 | 冻结旧 Fast 与第二轮实现 | macOS arm64；每侧三个新进程，交替顺序 | 新增准备与计算；公共读取和写出排除 |
| 第三轮优化 | 完整第二轮工作树与第三轮实现 | macOS arm64；每侧三个新进程，交替顺序 | 新增准备与计算；公共读取、导入和写出排除；motif 下载另记 |

上述对照将 BLAS、OpenMP 和算法线程上限设为 1，性能取三次测量的中位数。作者主对照机器的 MemTotal 为 96,806,260 kB，系统为 Linux 5.15.0-113-generic，R/Python 为 4.5.3/3.12；主要作者版本为 singscore 1.30、GSVA 2.4.4、AUCell 1.32、NMF 0.28 和 CellOracle 0.18.0。第三轮的记录环境为 Python 3.12.14、NumPy 2.5.3、SciPy 1.18.1、OpenBLAS 0.3.34，CellOracle 另使用 pandas 3.0.6 和 scikit-learn 1.9.1。相应环境与每次测量保存在各实验记录中。

时间比定义为同一比较单元的基线中位核时间除以优化后中位核时间。主对照的峰值常驻内存（RSS）由 `/usr/bin/time -v` 在整个子进程生命周期中采集；共享实验的 Python RSS 在计算完成、结果序列化之前读取，包含解释器、依赖、输入和结果数组。Linux KiB 除以 1,024，macOS 字节除以 $2^{20}$，统一报告 MiB。RSS 不等于算法临时数组大小；不同语言的进程比较还包含运行时差异。CSOmap 的 R 进程内存覆盖后续嵌入和写出，单独说明。

第三轮基线包含第二轮结束时尚未提交的源码改动，须按该轮 README 的导出与补丁步骤重建。不能只取其基础提交而省略补丁。三轮比较均以当时冻结的输入和实现为单位。

### 输出一致性与规模测试

作者主对照的一般逐元素标准为最大绝对误差小于 $10^{-6}$；CellOracle 全部统计量另采用其测试中的 $2\times10^{-4}$ 绝对容差。PLAGE 比较前对齐符号。AUCell 使用同一次预先生成的 R 排名，其时间比较不含排名生成；AddModuleScore 使用 Seurat 以 `nbin=24`、`ctrl=50` 生成的同一组对照基因。由此验证的是相同随机输入下的评分计算。Brunet 的时间包括各自初始化和 2,000 步更新，数值验证另使用共享 R 初值。GENIE3 与 NicheNet 多配体森林比较重要性排序相关，不将相关性当作逐元素等价。GENIE3 使用 1,000 棵树；GRNBoost2 使用学习率 0.01、子样本比例 0.9、特征比例 0.1、树深 3、最多 5,000 轮和 25 轮早停窗口，早停评价量的实际差异另行分析。

共享实验逐项检查输出、基因与细胞身份、随机抽样及实际调用次数。第三轮 cisTarget 的绝对/相对容差均为 $10^{-12}$；CellOracle 系数与统计表分别为 $10^{-10}$、$10^{-8}$。这些是不同实验的预设判定标准，不以单一误差线替代。

合成规模阶梯使用种子 21。各档每侧保留一次或三次独立进程测量，并取保留测量的中位数；具体重复次数见逐档工作簿。作者侧超过 180 秒、非零退出或内存不足记为删失；Fast 核时间上限为 900 秒、完整进程墙钟上限为 1,020 秒。作者侧首次删失后不再启动更高档。Python 阶梯计时包含算法包导入，作者侧在 `library` 后计时。因停止阈值和计时范围不同，规模完成情况只描述该测试协议，不作为等时间预算下的能力比较。CSOmap 阶梯含对示例细胞的复制与微小扰动，按扩展输入报告。

## 结果

### 单个方法的收益随任务和实现路径变化

图 1 汇总作者主对照中同一任务在不同矩阵上的时间比和内存比。Hallmark singscore 在四个约 800 细胞的子集上加快 29.0–31.1 倍，在 GSE17536 上为 14.4 倍。PBMC 上由 Hallmark 改为 154 个 KEGG 集合后，作者中位时间由 2.725 增至 7.307 秒，Fast 由 0.094 增至 0.101 秒，时间比为 72.6。随着重复评分的集合增多，共享排名的成本得以分摊。

同一 PBMC 矩阵上，GSVA z-score 和 ssGSEA 的时间比分别为 45.0 和 18.3；共享预生成排名的 AUCell recovery-AUC 阶段在 PBMC 和肺腺癌上分别为 226 和 168。CellOracle 完整 `Net` 调用由 147.623 降至 2.413 秒，为 61.2 倍；NicheNet 单配体评分为 82.9 倍，多配体森林为 1.27 倍。Brunet 初始化与 2,000 步迭代合计为 3.63 倍。不同输出与任务不合并成统一加速比。

PAGODA2 揭示了求解路径的重要性。Gram 路径在 PBMC 和卵巢 CD4 上的时间比分别为 11.0 和 13.0；双方均采用 `irlba` 后则为 0.28 和 0.24，Fast 更慢。Fast 的 `irlba` 路径需要写临时文件、启动 R 子进程并读回结果，核时间包含这些适配成本。因此，该对照既不能隔离求解器本身的性能，也不能将 Gram 路径的收益全部归因于通用的批量组织。

内存收益也并非一致。PBMC singscore 的 Fast/作者进程峰值为 162/1,060 MiB，GSVA z-score 为 68/1,005 MiB，NicheNet 多配体森林为 241/1,618 MiB；CellOracle 两侧都约为 290 MiB。NicheNet 单配体评分缺少成对 RSS，不进入内存面板。GENIE3 的 6.00 倍时间比保留在性能图中，其输出证据为排序相关，见下文。

![图 1. 作者主对照中的时间比与内存比](figures/fig2_time_memory.png)

### 消融实验区分各项优化的收益来源

图 2 记录每个计算步骤采用的优化类别，图 3 展示选定步骤的消融。PBMC singscore 对每个集合重新排名耗时 3.095 秒，共享一次排名后为 0.094 秒；在已经共享排名的条件下，逐集合循环为 0.088 秒、按细胞分块为 0.121 秒。该规模下，主要收益来自避免重复排名。

NNDSVD 对秩 4、8、12 共用一次 Gram 分解耗时 0.250 秒，分别分解为 0.774 秒。PAGODA2 的 Gram 路径为 0.023 秒，去掉共享均值后为 0.0351 秒，用完整奇异值分解替代主特征值求解后为 0.0930 秒。相反，合成 80×30 设计上的单层树桩复用中心化后为 0.0118 秒，每块重新中心化为 0.0079 秒，复用在此规模并未缩短时间。

图 3 还保留了两项有范围限制的内部比较。scTenifoldKnk 在 128 基因、三个敲除上仅返回分数与保留完整敲除网络的时间基本相同。scTenifoldNet 的 2,000 基因单次比较中，secular 路径为 13.5 秒、直接奇异值分解为 7,914 秒，但该测量发生在评分距离下限修正之前，原始 Z 分数未达到 $10^{-8}$ 的误差要求。因此，该时间差不能单独作为原始输出等价加速的证据。

![图 2. 各计算步骤使用的四类优化](figures/fig3_operator_occupancy.png)

![图 3. 选定计算步骤的消融](figures/fig4_ablation.png)

### 跨方法共享进一步减少排序与网络构建

在同版本 Fast 独立调用的基础上，CellWorkflow 进一步省去了方法之间的重复准备（表 3）。统计组合将均值、方差和标准化函数调用分别从 4、3、2 次降至各 1 次；排名组合将参与完整基因排序的向量由 2,400 个降至 800 个。排名共享后仍分别恢复 AUCell、ssGSEA 和 aREA 的并列秩规则。

**表 3. GSE131907 同一批 800 细胞上的独立与共享调用。** 时间和 RSS 为每侧三个新进程的中位数；箭头表示独立 Fast → 共享 Fast。

| 工作负载 | 实际规模 | 时间（秒） | 时间比 | RSS（MiB） |
|---|---|---:|---:|---:|
| 基因统计共享 | 2,000 基因 | 0.07308 → 0.06626 | 1.10 | 142.45 → 140.14 |
| 基因统计共享 | 10,000 基因 | 0.35210 → 0.30435 | 1.16 | 523.16 → 521.50 |
| AUCell、ssGSEA、aREA 排序共享 | 2,000 基因 | 0.16423 → 0.11905 | 1.38 | 185.36 → 163.52 |
| AUCell、ssGSEA、aREA 排序共享 | 10,000 基因 | 0.66253 → 0.43337 | 1.53 | 466.20 → 249.41 |
| 网络比较与三个虚拟敲除 | 128 基因；两组各 400 细胞 | 0.12098 → 0.09232 | 1.31 | 116.58 → 114.81 |
| 七类评分到固定 VISION 图 | 2,000 基因；315 列得分 | 0.25063 → 0.19904 | 1.26 | 211.72 → 202.91 |

10,000 基因排名组合的峰值内存下降 46.5%，来自共享排序与分块派生、消费排名的共同作用。统计组合的 RSS 差异较小，单次运行范围重叠，不能据此主张稳定内存下降。减少计算次数与降低进程峰值是不同结果。

网络组合的独立基线已经采用批量敲除，三个敲除本来就共用野生型网络。在此基础上，共享又省去了网络比较与敲除之间的重复 X 组构建：CPM、建网和张量分解各由三次降至两次，PCR 子网络由九次降至六次。比较网络、敲除网络、流形及差异调控结果共 48 个数组全部相同。

排名组合的 AUCell、ssGSEA、aREA ES/NES 全部逐元素相同。统计组合中 VAM 在 2,000/10,000 基因上的最大绝对差为 $2.27\times10^{-13}$ 和 $4.55\times10^{-13}$，其余评分相同。连接同一张图后，全部 315 项 VISION 一致性结果相同。两条路径都只准备一张图；1.26 倍的时间收益来自评分与组合计算，不包括 PCA 或近邻搜索，也不表示完整 VISION 工作流的加速。

### 重复查询的准备成本仍可继续减少

第二轮在已共享表达排序的旧 Fast 版本上，继续减少集合成员准备、对照抽样准备和固定先验处理（表 4）。AddModuleScore 与 AUCell/ssGSEA/aREA 组合由 0.16617 降至 0.11498 秒；五份得分及随机对照成员全部相同。这一轮并未再次减少完整表达排序次数，收益来自排序后的成员处理与归约。

**表 4. 第二轮优化相对冻结旧 Fast 版本的结果。** 输入均来源于原 800 个细胞；RSS 为进程峰值，箭头表示旧 → 新。

| 工作负载 | 时间（秒） | 时间比 | RSS（MiB） |
|---|---:|---:|---:|
| AMS 与已共享的 AUCell/ssGSEA/aREA，2,000 基因 | 0.16617 → 0.11498 | 1.45 | 194.52 → 126.39 |
| CellOracle，274 目标、200 次抽样 | 0.93370 → 0.64760 | 1.44 | 302.81 → 308.88 |
| NicheNet，800 细胞一次评分 | 2.44119 → 1.33561 | 1.83 | 199.59 → 142.69 |
| NicheNet，同一先验、49 个观测响应集合 | 1.31376 → 0.17562 | 7.48 | 167.02 → 120.36 |
| scTenifoldNet PCR，2,000 基因 | 0.52358 → 0.56136 | 0.93 | 284.09 → 227.94 |

CellOracle 在相同预测变量和抽样下合并目标求解，Cholesky 分解由 54,800 降至 39,600 次，系数与统计量的最大绝对差分别为 $1.53\times10^{-15}$ 和 $6.54\times10^{-13}$。峰值内存增加约 2%，反映了保存共享结果的成本。

NicheNet 使用与切片匹配的 1,895 个靶基因、157 个配体及固定真实先验。49 个响应集合来自前 49 个细胞各自的观测表达，不代表 49 个实验条件。重复单响应调用中的先验排序向量由 15,386 降至 157，AUROC、AUPR 和 Pearson 相关全部相同。单批 800 细胞的收益则主要来自将累计数组由三维改为二维小块，而非进一步减少先验排序。

scTenifoldNet 分块 PCR 的系数和阈值后网络完全相同，RSS 下降 19.8%，耗时增加 7.2%。CSOmap 亲和阶段的 R 累计分配量由 31.92 降至 10.22 MiB，一张 800×800 双精度矩阵大小的分配由四次降至一次；这是累计分配量，不是峰值内存。该实验使用 CPM 输入和 105 条真实配体–受体记录，默认 50 次嵌入的数值传播相同，但没有验证收敛的空间重建。

### 真实排名库与跨批次共享扩展了优化范围

第三轮使用完整第二轮实现作基线，评价 cisTarget 集合批处理、CellOracle 跨目标批次共享，以及 scTenifoldNet 稀疏先验（表 5）。

**表 5. 第三轮相对完整第二轮 Fast 基线的结果。** 每侧三个新进程的中位数；箭头表示旧 → 新。不同输出模式分别计时。

| 工作负载 | 时间（秒） | 时间比 | RSS（MiB） |
|---|---:|---:|---:|
| cisTarget，49 集合、24,453 motif | 0.21386 → 0.12167 | 1.76 | 323.61 → 156.31 |
| CellOracle，274 目标×200 抽样，不保存完整系数 | 0.64910 → 0.61790 | 1.05 | 312.56 → 269.50 |
| CellOracle，相同输入，保存完整系数 | 0.63152 → 0.53040 | 1.19 | 317.80 → 310.95 |
| scTenifoldNet，2,000 基因×800 细胞，完整单次 pcnet | 0.59536 → 0.59817 | 1.00 | 295.61 → 266.73 |
| scTenifoldNet，2,000 基因，三次各抽 400 细胞的网络重采样 | 0.78232 → 0.74978 | 1.04 | 321.50 → 286.27 |

cisTarget 对重叠集合的成员并集分块截断，再分别完成各集合的加权归约。实际参与截断的排名值由 44,088,759 降至 21,934,341，AUC 和 NES 的最大绝对差均为 0。真实数据库按所需列读取的成功准备过程用时 56.82 秒，读取 45,036,193 字节；下载及准备不包含在表中评分时间内。该结果补充了作者主基准中只有五个 motif 的小型库测试，但其基线是旧 Fast，不能替代完整数据库上的作者实现对照。

CellOracle 跨目标批次继续共享相同设计矩阵，Cholesky 分解由 39,600 降至 22,000 次。不保存完整系数时，按抽样块汇总，RSS 下降 13.8%；保存系数时加快 1.19 倍，但 RSS 仅下降约 2.2%。保存模式的系数最大绝对差为 $1.28\times10^{-15}$，两种模式统计表的最大差为 $7.96\times10^{-13}$，目标顺序、预测变量顺序、抽样和缺失位置均相同。

scTenifoldNet 将 460 条先验边保存为行、列和重复次数，不再展开为完整稠密掩码。单份先验数值数组由 32,000,000 降至 11,040 字节；名称及其他运行开销另包含在 RSS 中。完整单次 pcnet 耗时略增约 0.5%，峰值下降 9.8%；三次重采样各从原 800 个细胞有放回抽取 400 列，峰值下降 11.0%，输出逐元素相同。先验存储明显缩小，并不意味着整个网络构建会按同一比例加速。

### 单包版本更新显示额外收益，但单次测量需单独报告

各包 README 还记录了同一 GSE131907 切片上的版本更新（表 6）。这组对照每侧仅测一次，线程按各包协议设置；CellChat 使用本机逻辑核心数的置换线程。它们作为指定版本和输入上的观察，与三次单线程中位数分开。

**表 6. GSE131907 单包版本更新的单次测量。** 均为 800 细胞，箭头表示旧 Fast → 新 Fast；内存沿用源表十进制 GB。

| 计算步骤与版本 | 基因/目标数 | 核时间（秒） | 进程峰值 RSS（GB） |
|---|---:|---:|---:|
| CellChat 0.3.1 → 0.3.2，100 次置换 | 2,000 基因 | 2.756 → 0.191 | 0.955 → 0.080 |
| CellChat 0.3.1 → 0.3.2，100 次置换 | 10,000 基因 | 136.872 → 0.314 | 1.223 → 0.337 |
| WGCNA 0.2.1 → 0.2.2，unsigned/min TOM | 10,000 基因 | 18.73273 → 18.51287 | 2.3949 → 2.1649 |
| Arboreto 单层树桩 0.2.1 → 0.2.2 | 10,000 目标 | 1.05377 → 0.46674 | 0.3054 → 0.2576 |

CellChat 只汇总实际需要的 35/364 个基因，同时保留全部 32/430 对配体–受体，并去掉辅助因子路径中的重复基因字典构建。两档相对旧 Fast 的时间比分别为 14.44 和 435.71，完整概率和 P 值与旧版相同；相对作者 CellChat，概率最大绝对差为 $1.39\times10^{-17}$，P 值相同。较大倍率对应旧版在这两份输入上的重复开销，不能外推为完整 CellChat 或其他数据集的倍率。

WGCNA 的 10,000 基因档峰值内存下降 9.6%，约 1.2% 的时间差不足以表明稳定提速，新旧输出完全相同。单层树桩则以原始逐目标 `np.var` 公式为数值参照：新版最大差为 $2.31\times10^{-14}$，旧 Fast 的未中心化求和路径仍有误差，因此该行同时涉及数值修正，不能解读为对旧输出的等价加速。这些结果进一步强调了分别报告版本、参照公式和测量重复数的必要性。

### 输出一致性需要按比较对象判断

图 4 汇总作者对照的数值误差与随机模型排序相关。singscore 和两条 AUCell 记录的最大绝对误差为 0；GSVA 的 z-score、PLAGE、ssGSEA、AddModuleScore 与指定默认 VIPER 设置为 $3.30\times10^{-15}$ 至 $2.02\times10^{-14}$。VAM 距离在两组主对照中分别为 $2.27\times10^{-13}$ 和 $5.68\times10^{-13}$。

NicheNet 单配体评分的 AUROC、AUPR、校正 AUPR 和 Pearson 相关最大差为 $2.11\times10^{-15}$。Brunet 在共享 R 初值后，2,000 步重构矩阵的最大差为 $1.70\times10^{-13}$；该误差验证更新计算，不能代替不同初始化规则下完整调用的比较。CellOracle 系数均值最大差为 $2.38\times10^{-7}$，全部 3,392 个共享统计量最大差为 $9.94\times10^{-5}$，达到该包 $2\times10^{-4}$ 容差，但没有达到通用 $10^{-6}$ 标准。

GENIE3 的重要性 Spearman 相关为 0.985，按靶基因平均为 0.974。NicheNet 多配体森林为 0.646，前 20 个配体重叠 16 个。GRNBoost2 的整体相关为 0.618，且差异不仅来自随机数：作者侧的早停使用相邻轮次、各自袋外样本上的损失差，改写侧使用当前树在自身袋外样本上的均方误差下降。PBMC 80×40 上，作者平均使用 27.4 棵树，Fast 使用 195 棵。两侧评价的树集成已不同，因此其 1.83 倍时间比不进入图 1 的加速汇总。

scTenifoldNet 的 Z 分数验证也需要明确处理阶段。含 12 个全零基因的 40 基因测试中，先对 Fast 与作者输出的距离共同施加 $10^{-12}$ 下限，再计算 Box–Cox 和 Z 分数；所得 Z 分数之差约为 $10^{-13}$。这里比较的是同一距离处理规则下的 Z 分数，不是将 Z 与距离比较，也不证明未经该处理的作者原始 Z 相同。

VISION 的作者主基准只测了合成近邻环上的 Fast 内核；另有 GSE131907 固定图上与原版 C++ 的短基准，排名加 Geary 计算为 7.800 对 1.776 毫秒，最大差 $6.33\times10^{-15}$。该短基准使用预热测量，与表 3 的新进程组合实验分别记录，均不涵盖完整 VISION。PAGODA2 官方完整流程另有运行记录，而 Fast 比较仍限于 PC1 阶段。

![图 4. 已测输入上的输出差异与排序相关](figures/fig5_error.png)

### 规模阶梯与历史结果分别解释

图 5 的 22 条阶梯中，在各自双方最后一个成功档上，16 条的 Fast 核时间更短，时间比为 1.03–156。排除已改变早停评价量的 GRNBoost2 后，仍为 21 条中的 16 条。其余较慢的路径包括 PAGODA2 双方 `irlba`、GENIE3、CellChat、NicheNet 多配体森林和 CellOracle，说明小规模主对照中的优势不必然保留到最大成对档位。

按既定停止规则，18 条阶梯的 Fast 到达了更大的非删失档。但两侧时间预算不同，且部分作者运行已产生核时间、只是因超过阈值记为删失。例如 GENIE3 的 5,000 细胞档记录作者 193.959 秒、Fast 267.984 秒；不能把前者解释为“作者无法完成”。因此，完成档位用于记录测试覆盖，不能推出 Fast 在同等预算下支持 2–333 倍数据规模。

![图 5. 合成及扩展输入上的规模阶梯](figures/fig6_scale.png)

CellChat 和 WGCNA 的早期多线程墙钟结果，以及 scTenifoldNet/Knk README 的历史规模表，保留其原测量口径。CellChat 的 20,000 细胞历史测量加快 26.7 倍，但 Fast/作者 RSS 为 33,629/11,658 MiB，Fast 占用更高；另一次两个 Fast 版本的分块计数比较降低冷启动峰值内存 85.7%，其基线与线程设置均不同。WGCNA 2,000 基因无符号拓扑重叠的历史墙钟时间比为 6.33，保存的种子 21 输出差为 0，但没有成对 RSS。这些结果不混入图 1。

图 6 单独展示 scTenifoldNet 与 scTenifoldKnk README 中的八档历史数据。Official (published) 与 Local Fast 的标签沿用源表，未将其改称本研究统一协议下的三次进程中位数；Knk 没有成对内存。当前共享实验的 128 基因结果也不能据此扩展为已重新验证全部历史规模。

![图 6. scTenifoldNet 与 scTenifoldKnk 的历史规模记录](figures/fig7_tenifold_readme.png)

## 讨论

本研究将单个算法中的计算优化进一步延伸到多方法组合。单个方法内部，共享排名、批量矩阵计算和减少中间数组可以降低计算成本；多个方法处理同一表达对象时，均值、排序和建网结果还可以再次复用。GSE131907 上的调用计数表明，这些收益伴随实际重复工作减少，并非只来自计时波动。排名评分与 315 项下游图一致性同时保持相同，也说明共享可以跨越函数边界而保留已测输出。

复用的有效单位是定义相同的中间结果。AUCell、ssGSEA 和 aREA 可以共享排序过程，但仍需要各自的排名表示；cisTarget 保留完整 motif 轴和原基因背景；CellOracle 只在有序预测变量及抽样一致时共享分解。显式描述这些条件，使跨方法组合能够减少重复计算，同时保留各方法的含义。表达图、调控先验、配体先验和空间亲和也因此保持独立，不因都能表示成矩阵就互相替代。

输出要求直接决定可以释放哪些中间量。CellChat 仅需置换计数时可以不保留整份概率数组，CellOracle 只返回统计表时可以流式处理系数，稀疏先验也不必展开成稠密掩码。相应收益需要在完整进程中测量：PCR 的分块版本节省内存但更慢，单次 pcnet 的时间基本持平，Knk 在小规模上少返回网络也未降低峰值。这些结果说明，应把时间、RSS 和单个数组大小作为不同指标报告。

数值一致性还要求保留控制流程及浮点计算中的边界行为。GRNBoost2 的结果表明，即使学习率、树深和早停窗口长度相同，替换窗口内读取的损失序列仍会改变模型。CellOracle 流式统计的边界检查也发现，常数系数和极大有限系数可能因求和顺序或平方和溢出改变统计量；最终实现保留原均值次序，并对受影响目标回退到旧统计路径。这些检查与真实数据对照相互补充，不能以平均误差很小代替。

本研究的证据范围仍受数据、任务和测量协议限制。作者对照以 EPYC 机器上的指定函数为主，共享实验以 macOS arm64 上同一批 800 个细胞为主，尚未完成相同工作负载和协议的跨机型成对测试。各实现的局部内核不能替代完整生物学流程，随机模型的相关性也不能代替等价性。规模阶梯包含合成和复制扩展输入，两侧计时边界与停止阈值存在差异。后续扩大真实数据及硬件覆盖时，应沿用明确的任务边界，并同时报告输出、时间和内存。

现有结果支持一条具体的实现原则：先识别结果真正依赖的计算，再让相同准备只执行一次，并按输出需求控制中间数组的保留范围。这样可以为既有单细胞方法和自动化分析流程提供更高效的计算实现，同时将性能收益与数值、统计及生物学验证各自对应。

## 数据与代码可用性

代码按根目录 README 和各算法包 README 组织。作者主对照的现有逐图工作簿位于 `manuscript/data/fig2_time_memory.xlsx` 至 `fig7_tenifold_readme.xlsx`；本文重新连续编排为图 1–6，文件名保留原编号。各包的 `paper-benchmark` 段落补充参数和单次测量。原稿提及的统一 `results_source.xlsx` 及完整 `benchmarks/paper_benchmark/` 驱动未包含在当前仓库中，现有工作簿不等同于全部原始运行日志。图表和补充结果的对应关系见 `manuscript/README.md`。

跨方法共享及第二、第三轮的复现脚本、紧凑 JSON 和基线重建说明分别位于 `CellWorkflow/benchmarks/`、`CellWorkflow/benchmarks/round2/`、`CellWorkflow/benchmarks/round3/`。原始表达矩阵、数据库、大型结果数组和当时的运行环境保存在仓库外；复现需按对应 README 配置输入。本文报告已有测量，不将可选 R/GPU 测试的跳过视为完成验证。第二轮记录中的 CSOmap 既有逐位回归检查在旧、新版本均存在约 $1.39\times10^{-17}$ 的成本差，此检查未计为通过。

## 图注

**图 1. 作者主对照的时间比与内存比。** 来源为原 `fig2_time_memory`。时间比为作者中位核时间/Fast 中位核时间，内存比为作者中位进程 RSS/Fast 中位进程 RSS；大于 1 表示 Fast 相应指标更低。每个比较单元两侧各三个新进程、单线程。条端为同一任务跨数据集比值的中位数，线段为这些比值的最小至最大，不是置信区间。不同任务不平均。GENIE3 和 NicheNet 多配体森林仅有排序相关证据；GRNBoost2 不进入本图。NicheNet 单配体评分缺少成对 RSS。

**图 2. 四类计算优化与各步骤的对应。** 来源为原 `fig3_operator_occupancy`。A 为批量计算，B 为按公式保留汇总量，C 为流式与分块，D 为中间结果复用。填色表示实现采用该类操作，不表示收益大小。单层树桩与 GENIE3/GRNBoost2 分开；网络行的操作范围见材料与方法。

**图 3. 选定步骤的消融。** 来源为原 `fig4_ablation`。深色表示启用对应优化，浅色表示关闭；有三次进程测量时，线段为最小至最大核时间。singscore/PAGODA2 为 PBMC 800×2,000；Shared moments 为 AddModuleScore、z-score 与 VAM；NNDSVD 为秩 4、8、12；Stumps 为合成 80×30、20 棵单层树；Knk 为 128 基因、三个敲除。Net 的 2,000 基因结果仅一次测量，且测于距离下限修正之前，不作为原始 Z 分数等价验证。

**图 4. 输出差异与随机模型排序相关。** 来源为原 `fig5_error`。A 为最大绝对误差，空心圆表示误差为 0，仅放置在对数坐标下限；B 为 Spearman 相关。CellOracle 菱形为系数均值，圆点为全部共享统计量。CSOmap 包含示例及复制扰动后的扩展输入，不能将全部点统称为独立真实样本。GRNBoost2 还存在早停评价量变化；各点的比较对象和容差见正文。

**图 5. 规模阶梯。** 来源为原 `fig6_scale`。蓝色为 Fast、橙色为作者；点为该档保留测量的中位数，叉号为删失。两侧均为单线程，但 Python 计时含算法导入，作者侧不含。作者/Fast 核时间阈值分别为 180/900 秒；已有时间的删失点保留其位置。CSOmap 部分横坐标对应两个基因规模，并含复制扰动输入。该图不用于推导同等时间预算下的最大处理规模。

**图 6. scTenifoldNet 与 scTenifoldKnk README 历史阶梯。** 来源为原 `fig7_tenifold_readme`。八档细胞×基因规模按源表绘制，A/B 为 Net/Knk 时间，C 为 Net 内存；无 Knk 成对内存。Official (published) 与 Local Fast 标签沿用 README，这些历史值不并入图 1 的统一主对照。

## 参考文献

1. Svensson V, Vento-Tormo R, Teichmann SA. Exponential scaling of single-cell RNA-seq in the past decade. Nat Protoc. 2018;13:599–604. doi:10.1038/nprot.2017.149.
2. Svensson V, da Veiga Beltrame E, Pachter L. A curated database reveals trends in single-cell transcriptomics. Database (Oxford). 2020;2020:baaa073. doi:10.1093/database/baaa073.
3. CZI Cell Science Program, Abdulla S, Aevermann B, et al. CZ CELLxGENE Discover: a single-cell data platform for scalable exploration, analysis and modeling of aggregated data. Nucleic Acids Res. 2025;53(D1):D886–D900. doi:10.1093/nar/gkae1142.
4. Lähnemann D, Köster J, Szczurek E, et al. Eleven grand challenges in single-cell data science. Genome Biol. 2020;21:31. doi:10.1186/s13059-020-1926-6.
5. Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. Genome Biol. 2018. doi:10.1186/s13059-017-1382-0.
6. Amezquita RA, Lun ATL, Becht E, Carey VJ, Carpp LN, Geistlinger L, et al. Orchestrating single-cell analysis with Bioconductor. Nat Methods. 2020. doi:10.1038/s41592-019-0654-x.
7. Stuart T, Butler A, Hoffman P, Hafemeister C, Papalexi E, Mauck WM, et al. Comprehensive integration of single-cell data. Cell. 2019. doi:10.1016/j.cell.2019.05.031.
8. Xiao Y, Liu J, Zheng Y, Jiao S, Hao J, Xie X, et al. CellAgent: LLM-driven multi-agent framework for natural language-based single-cell analysis. bioRxiv. 2024. doi:10.1101/2024.05.13.593861.
9. Wang Z, Jin Q, Wei CH, Tian S, Lai PT, Zhu Q, et al. GeneAgent: self-verification language agent for gene-set analysis using domain databases. Nat Methods. 2025;22:1677–1685. doi:10.1038/s41592-025-02748-6.
10. Huang K, Zhang S, Wang H, Qu Y, Lu Y, Roohani Y, et al. Biomni: a general-purpose biomedical AI agent. bioRxiv. 2025. doi:10.1101/2025.05.30.656746.
11. Hänzelmann S, Castelo R, Guinney J. GSVA: gene set variation analysis for microarray and RNA-seq data. BMC Bioinformatics. 2013. doi:10.1186/1471-2105-14-7.
12. Aibar S, González-Blas CB, Moerman T, Huynh-Thu VA, Imrichová H, Hulselmans G, et al. SCENIC: single-cell regulatory network inference and clustering. Nat Methods. 2017. doi:10.1038/nmeth.4463.
13. Alvarez MJ, Shen Y, Giorgi FM, Lachmann A, Ding BB, Ye BH, Califano A. Functional characterization of somatic mutations in cancer using network-based inference of protein activity. Nat Genet. 2016. doi:10.1038/ng.3593.
14. Imrichová H, Hulselmans G, Atak ZK, Potier D, Aerts S. i-cisTarget 2015 update: generalized cis-regulatory enrichment analysis in human, mouse and fly. Nucleic Acids Res. 2015. doi:10.1093/nar/gkv395.
15. DeTomaso D, Jones MG, Subramaniam M, Ashuach T, Ye CJ, Yosef N. Functional interpretation of single cell similarity maps. Nat Commun. 2019;10:4376. doi:10.1038/s41467-019-12235-0.
16. Dongarra JJ, Du Croz J, Hammarling S, Duff IS. A set of level 3 basic linear algebra subprograms. ACM Trans Math Softw. 1990;16:1–17. doi:10.1145/77626.79170.
17. Kamimoto K, Stringa B, Hoffmann CM, Jindal K, Solnica-Krezel L, Morris SA. Dissecting cell identity via network inference and in silico gene perturbation. Nature. 2023. doi:10.1038/s41586-022-05688-9.
18. Brunet JP, Tamayo P, Golub TR, Mesirov JP. Metagenes and molecular pattern discovery using matrix factorization. Proc Natl Acad Sci U S A. 2004. doi:10.1073/pnas.0308531101.
19. Jin S, Guerrero-Juarez CF, Zhang L, et al. Inference and analysis of cell-cell communication using CellChat. Nat Commun. 2021;12:1088. doi:10.1038/s41467-021-21246-9.
20. Lam MS, Rothberg EE, Wolf ME. The cache performance and optimizations of blocked algorithms. ACM SIGPLAN Notices. 1991;26(4):63–74. doi:10.1145/106973.106981.
21. Ren X, Zhong G, Zhang Q, Zhang L, Sun Y, Zhang Z. Reconstruction of cell spatial organization from single-cell RNA sequencing data based on ligand-receptor mediated self-assembly. Cell Res. 2020;30:763–778. doi:10.1038/s41422-020-0353-2.
22. Cocke J. Global common subexpression elimination. In: Proceedings of a symposium on Compiler optimization. 1970. p. 20–24. doi:10.1145/800028.808480.
23. Foroutan M, Bhuva DD, Lyu R, Horan K, Cursons J, Davis MJ. Single sample scoring of molecular phenotypes. BMC Bioinformatics. 2018. doi:10.1186/s12859-018-2435-4.
24. Frost HR. Variance-adjusted Mahalanobis (VAM): a fast and accurate method for cell-specific gene set scoring. Nucleic Acids Res. 2020. doi:10.1093/nar/gkaa582.
25. Fan J, Salathia N, Liu R, Kaeser GE, Yung YC, Herman JL, et al. Characterizing transcriptional heterogeneity through pathway and gene set overdispersion analysis. Nat Methods. 2016. doi:10.1038/nmeth.3734.
26. Huynh-Thu VA, Irrthum A, Wehenkel L, Geurts P. Inferring regulatory networks from expression data using tree-based methods. PLoS One. 2010. doi:10.1371/journal.pone.0012776.
27. Moerman T, Aibar Santos S, Bravo González-Blas C, Simm J, Moreau Y, Aerts J, et al. GRNBoost2 and Arboreto: efficient and scalable inference of gene regulatory networks. Bioinformatics. 2019. doi:10.1093/bioinformatics/bty916.
28. Langfelder P, Horvath S. WGCNA: an R package for weighted correlation network analysis. BMC Bioinformatics. 2008;9:559. doi:10.1186/1471-2105-9-559.
29. Osorio D, Zhong Y, Li G, Huang JZ, Cai JJ. scTenifoldNet: a machine learning workflow for constructing and comparing transcriptome-wide gene regulatory networks. Patterns. 2020. doi:10.1016/j.patter.2020.100139.
30. Osorio D, Zhong Y, Li G, Xu Q, Yang Y, Tian Y, Chapkin RS, Huang JZ, Cai JJ. scTenifoldKnk: an efficient virtual knockout tool for gene function predictions via single-cell gene regulatory network perturbation. Patterns. 2022;3:100434. doi:10.1016/j.patter.2022.100434.
31. Zheng GXY, Terry JM, Belgrader P, Ryvkin P, Bent ZW, Wilson R, et al. Massively parallel digital transcriptional profiling of single cells. Nat Commun. 2017. doi:10.1038/ncomms14049.
32. Kang HM, Subramaniam M, Targ S, Nguyen M, Maliskova L, McCarthy E, et al. Multiplexed droplet single-cell RNA-sequencing using natural genetic variation. Nat Biotechnol. 2018. doi:10.1038/nbt.4042.
33. Marisa L, de Reyniès A, Duval A, Selves J, Gaub MP, Vescovo L, et al. Gene expression classification of colon cancer into molecular subtypes. PLoS Med. 2013. doi:10.1371/journal.pmed.1001453.
34. Smith JJ, Deane NG, Wu F, Merchant NB, Zhang B, Jiang A, et al. Experimentally derived metastasis gene expression profile predicts recurrence and death in patients with colon cancer. Gastroenterology. 2010. doi:10.1053/j.gastro.2009.11.005.
35. Browaeys R, Saelens W, Saeys Y. NicheNet: modeling intercellular communication by linking ligands to target genes. Nat Methods. 2020. doi:10.1038/s41592-019-0667-5.
36. Liberzon A, Birger C, Thorvaldsdóttir H, Ghandi M, Mesirov JP, Tamayo P. The Molecular Signatures Database (MSigDB) hallmark gene set collection. Cell Syst. 2015. doi:10.1016/j.cels.2015.12.004.
37. Kanehisa M, Furumichi M, Sato Y, Ishiguro-Watanabe M, Tanabe M. KEGG: integrating viruses and cellular organisms. Nucleic Acids Res. 2021;49:D545–D551. doi:10.1093/nar/gkaa970.
38. Garcia-Alonso L, Holland CH, Ibrahim MM, Turei D, Saez-Rodriguez J. Benchmark and integration of resources for the estimation of human transcription factor activities. Genome Res. 2019. doi:10.1101/gr.240663.118.
