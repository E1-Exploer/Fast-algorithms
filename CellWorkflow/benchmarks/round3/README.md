# 第三轮复现：同一批 800 细胞上的三项后续优化

总结果、尝试记录和适用范围见[第三轮优化记录](../../../第三轮优化记录.md)。
本轮旧代码是第三轮开始前冻结的第二轮完整工作树，包含当时未提交的改动。
不能用裸 `adb0d82` 替代本轮对照。

| 分项 | 脚本 | 最终测量 | 方法、检查和边界 |
|---|---|---|---|
| CisTarget 多集合共享 | [benchmark_cistarget.py](benchmark_cistarget.py) | [cistarget.json](results/cistarget.json) | [cistarget.md](cistarget.md) |
| CellOracle 分解共享、系数汇总 | [benchmark_celloracle.py](benchmark_celloracle.py) | [不保存系数](results/celloracle_summary.json)、[保存系数](results/celloracle_saved.json) | [celloracle.md](celloracle.md) |
| scTenifoldNet 稀疏先验 | [benchmark_prior.py](benchmark_prior.py) | [prior.json](results/prior.json) | [prior.md](prior.md) |

每项每臂三个新进程，单线程，轮换旧/新次序；不同分项串行运行。
最终表采用中位数，不挑最好的一次。时间包括算法新增准备，不包括公共输入读取、
导入和输出写盘；峰值 RSS 则包含导入、输入和计算，在写出数组前记录。
macOS 的 `ru_maxrss` 单位为字节，Linux 的 KiB 在脚本中转换为字节。

## 1. 重建本轮基线

在当前仓库根目录执行，创建独立临时目录，不改当前工作树：

```sh
ROUND3_REPO="$PWD"
ROUND3_BASELINE="$(mktemp -d)"
git archive adb0d82 | tar -x -C "$ROUND3_BASELINE"
git -C "$ROUND3_BASELINE" apply "$ROUND3_REPO/CellWorkflow/benchmarks/round3/baseline-round2.patch"
```

该[补丁](baseline-round2.patch)保留第二轮所有已跟踪差异，包括运行时源码。
不含当时未跟踪的新测试和实验文件；基线臂只导入算法源码，实验驱动使用当前版。
已实际重建并逐文件核对 62 个运行时源文件，与冻结副本完全一致；结果见
[baseline_reconstruction.json](results/baseline_reconstruction.json)。
测量时的原始完整副本仍在仓库外 `work/shared-optimization-round3/baseline/`。

## 2. 依赖与输入

本次实际解释器是工作区已有的
`work/cellchat-optimization/runtime/env/bin/python`。核心运行环境：
Python 3.12.14、NumPy 2.5.3、SciPy 1.18.1、OpenBLAS 0.3.34；CellOracle 使用
pandas 3.0.6、scikit-learn 1.9.1，测试用 pytest，线程记录用 threadpoolctl。
本机可选依赖从 `work/new-methods/runtime` 追加到模块搜索路径，避免替换解释器
自身的 NumPy/SciPy。各 Python 包可按自己的 `pyproject.toml` 独立安装。

输入全部沿用已有 GSE131907、seed 21 的 800 个细胞：

- 切片：`outputs/cellchat-validation/_slices/gse131907_seed21_g2000_c800.npz`。
- 通用人类 DoRothEA A/B/C 先验：`work/new-methods/source/dorothea_abc.tsv`。
- Hallmark 7.5：`work/multi-algorithm-optimization/resources/h.all.v7.5.symbols.gmt`。

上述路径以仓库的父目录为工作区根。脚本接受显式输入路径，缺失真实数据时
不会替换为随机数据。CellOracle 使用保存的 `expression`，Net 使用 `counts`；
各自适用的归一化和先验含义写在分项记录中。

## 3. 准备真实 motif 排名

CisTarget 准备脚本需 PyArrow；本次将 PyArrow 25.0.1 装在仓库外
`work/shared-optimization-round3/runtime`。评分本身不依赖 PyArrow。

```sh
python CellWorkflow/benchmarks/round3/prepare_cistarget.py \
  --slice ../outputs/cellchat-validation/_slices/gse131907_seed21_g2000_c800.npz \
  --gmt ../work/multi-algorithm-optimization/resources/h.all.v7.5.symbols.gmt \
  --output ../outputs/shared-optimization-round3/cistarget-input \
  --runtime-extra ../work/shared-optimization-round3/runtime
```

默认读取作者的 hg38/refseq-r80/mc9nr、500 bp 上游及 100 bp 下游数据库，
通过 HTTP 字节范围读取原始列；也可用 `--database /path/to/complete.feather`
指定完整本地文件。本次输出 `rankings.npy`、`inputs.json`、`cell_identity.npz`。
完整 24,453 个 motif、27,015 基因的原始背景、原始排名保持不变；只加载所需
897 个成员基因。`inputs.json` 保存来源 URL、文件元信息、成员策略、版本、
读取字节及准备时间。800 是定义基因来源的细胞数，不是 motif 轴的长度。

下载和准备时间不计入评分加速比。此前中止的整文件下载与首次评分测量也有
记录，见总报告；不使用 `.partial` 文件评分。

## 4. 依次运行对照

仍在仓库根目录、使用依赖已就绪的 `python`。继承第一步的基线路径：

```sh
python CellWorkflow/benchmarks/round3/benchmark_cistarget.py \
  --baseline "$ROUND3_BASELINE"
python CellWorkflow/benchmarks/round3/benchmark_celloracle.py \
  --baseline-root "$ROUND3_BASELINE" --no-save-coefs
python CellWorkflow/benchmarks/round3/benchmark_celloracle.py \
  --baseline-root "$ROUND3_BASELINE" --save-coefs
python CellWorkflow/benchmarks/round3/benchmark_prior.py \
  --baseline "$ROUND3_BASELINE"
```

每个脚本的 `--help` 可查看输入、结果和数组目录参数。重跑前如需保留当前结果，
显式指定不同输出路径；默认紧凑 JSON 会覆盖对应最终报告。每次调用及原始
数组存放位置记录在 JSON 中，本次正式数组保留在
`outputs/shared-optimization-round3/`，不提交大矩阵。

## 5. 检查与未覆盖范围

最终包测试：CisTarget 28 通过；CellOracle 87 通过、5 CUDA 跳过；
scTenifoldNet 63 通过、3 跳过。包源码路径需可导入；可独立安装相关包，
也可像本次一样从当前源码导入。最后组合检查使用以下形式：

```sh
python - <<'PY'
import os
import sys
from pathlib import Path
for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
             'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[name] = '1'
repo = Path.cwd()
sys.path[:0] = [str(p) for p in repo.glob('*/src') if p.is_dir()]
sys.path.insert(0, str(repo / 'NicheNet-Fast/inst/python'))
extra = repo.parent / 'work/new-methods/runtime'
if extra.exists():
    sys.path.append(str(extra))
import pytest
raise SystemExit(pytest.main(['-q', 'CellWorkflow/tests', 'scTenifoldKnk-Fast/tests']))
PY
```

组合检查结果为 65 通过、4 跳过。跳过项、历史官方对照不算本轮新完成的上游
验证；没有在本轮执行完整 ctxcore、CellOracle 或 GPU 流程。实际输入比较的是
冻结旧 Fast 与新 Fast，边界测试另覆盖独立公式及特殊输入。

`cistarget_attempt1.json` 为修复常量 NES 之前的归档结果，不用于最终表。
CellOracle 两种模式在修复极值平方和溢出后完整重测，最终结果和数组来自
`attempt2`；`celloracle_attempt1_*.json` 与原数组保留首次测量，不能将两轮
混合后挑选最优值。最终真实输入的极值重算计数均为 0。不同包的通过数不累加
为独立测试总数。
