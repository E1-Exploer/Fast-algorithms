# VIPER-Fast：aREA 低内存计算原型

本包接收同一批细胞的表达矩阵和带方向、可信度的调控网络，输出调控活性 ES/NES。实现范围为 **aREA 的有限值、无额外观测权重计算**，不包含完整 VIPER 的表达签名生成、bootstrap、pleiotropy 校正或 metaVIPER。

## 这次改了什么

- 将变长调控靶基因及两组权重保存为稀疏矩阵，按给定基因顺序准备一次。
- 按细胞分块排名，保留完整基因背景和平均并列秩；正态变换只处理参与网络的基因。
- 所有方向都是 ±1 时，无方向分量严格为零，跳过这部分变换及乘法。
- `matrix` 分支的全局尾部校正从两端并列值数量求出，不保留全量排名，也不重复排序。

这些是执行和内存安排的改变，没有发明新的调控活性统计量。当前 [pyVIPER](https://github.com/alevax/pyviper) 已有批处理、矩阵运算和 GPU 实现；因此本包必须同时与它及 R aREA 比较。实测和限制见 [OPTIMIZATION_REPORT.md](OPTIMIZATION_REPORT.md)。


## 本机 paper-benchmark 实测

**机器：** `AMD EPYC 7543 32-Core Processor`，16 个逻辑 CPU，`MemTotal` 96806260 kB（读自 `/proc/cpuinfo` 与 `/proc/meminfo`）。

**协议：** 三个新进程；每个重复内先 Fast 再官方；`OPENBLAS` / `OMP` / `MKL` / 算法线程 = 1；核时间在 import 完成、数据已在内存之后、写盘之前。报告中位数与三次取值；有记录时给出进程峰值 RSS（`/usr/bin/time -v`，含解释器）。

**参数：** 冻结 `pbmc3k__c800_g2000`；DoRothEA A/B/C；官方为默认 `viper()`（`method="none"`，`eset.filter=TRUE`，`minsize=25`，`nes=TRUE`；pleiotropy / bootstrap 保持函数默认关闭）。与 VIPER-Fast 在过滤后的基因宇宙上比较。

| 臂 | 三次核时间（s） | 中位（s） | 峰值 RSS |
|---|---|---:|---|
| Fast | 0.070272, 0.069592, 0.118114 | 0.070272 | 199652, 200008, 199728 kB（中位约 195 MB） |
| 官方 | 0.889, 0.846, 0.934 | 0.889 | 422332, 422116, 421828 kB |

**数值：** max abs `1.4876988529977098e-14`，**pass**。

这不是完整 VIPER（无 bootstrap / pleiotropy）；也不是早先全 2000 基因背景上的裸 `aREA` 行。

## 使用

```bash
python -m pip install -e ./VIPER-Fast
```

```python
from viperfast import AreaPlan, Regulon

# expression: genes × cells；genes 必须与其行顺序一致。
regulons = {"TF1": Regulon(["G1", "G2"], [1.0, -0.5], [1.0, 0.8])}
plan = AreaPlan(genes, regulons, minsize=2)
result = plan.score(expression, block_size=64, method="auto")
# result.es/result.nes: regulators × cells；result.names 给出行名。
```

支持 NumPy 与 SciPy 稀疏表达输入；CSR 会转换为 CSC，转换本身可能占用额外内存。不能改变基因顺序后继续使用旧 plan。匹配后少于 `minsize` 的调控者会被移除。重复基因/重复靶基因、无效权重、缺失表达不在支持范围内。

R 原版的 `matrix` 使用全体细胞的一个尾部校正量，`loop` 使用每个细胞各自的校正量；有并列值时两者可能不同。`auto` 保留原版规则：靶基因并集超过 1000 时用 `loop`。本包只复现两者各自的公式，不把不同分支强行认定为相同结果。pyVIPER 对应全局校正，但定向分量恰为零时的符号处理与 R 存在差异，报告单独说明。

## 固定数据验证

继续使用 GSE131907 seed 21 的现有 800 细胞、2000/10000 基因切片，不重新抽样。网络取 DoRothEA human A/B/C 边，`likelihood=1` 是显式等权设置；A/B/C 没有被转换成虚构的概率。每个调控者至少匹配 20 个靶基因。

这里只检验算术和性能，不把通用网络当作已验证的肺癌细胞特异网络，也不据此断言调控关系有因果效应。完整基因背景与两档截取背景的结果可能不同。

原作者 R `aREA` 与 `filterRowMatrix` 函数由本地源码原样载入；不是自行改写的慢循环。pyVIPER 基线也直接执行作者计算函数；基线包装的范围与依赖隔离见基准脚本。原始数据、调控数据库和上游源码保存在仓库外的工作目录。下载地址、可复现实验命令见 [实验计划.md](实验计划.md)。

## 来源

- [R viper](https://bioconductor.org/packages/release/bioc/html/viper.html)，本次源码版本 1.47.0；[aREA 源码](https://github.com/bioconductor-source/viper/blob/master/R/viper.r)。
- [pyVIPER 作者源码](https://github.com/alevax/pyviper/blob/main/pyviper/_aREA/aREA_classic.py)及[论文](https://link.springer.com/article/10.1186/s12859-026-06524-x)。
- [DoRothEA](https://saezlab.github.io/dorothea/)，本次资源版本 1.25.0。

上游软件与数据库各自的许可适用于其源码和资源；本包不捆绑 VIPER/pyVIPER 源码或数据库。运行上游对照时应使用自己的合法副本。
