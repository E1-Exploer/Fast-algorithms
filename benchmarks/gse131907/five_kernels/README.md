# GSE131907：AddModuleScore 与 CisTarget 真实任务

**历史范围说明**：下文 CisTarget 项使用真实细胞表达生成排名，验证的是
recovery AUC 的通用计算公式，**不是使用 motif 数据库的 cisTarget 富集分析**。
不得据此声明完成了真实 motif 富集或 motif 数据库读取验证。
使用作者真实 motif 排名、保留完整排名背景的后续对照见
[第三轮优化记录](../../../第三轮优化记录.md)。下文保留原实验定义和测量结果。

本目录保留 **AddModuleScore / CisTarget** 两个核。`five_kernels` 路径和内部
`FIVE_KERNEL_*` 环境变量沿用原名，便于已有调用继续使用。合成 7500×7500 梯子
属于另一组实验，不应与这里的真实数据切片结果混报。

## 输入数据

优先复用实验机器上已有的同一批切片，不重新抽细胞或重选基因：

- `gse131907_seed21_g2000_c800.npz` 和同名 `.json`
- `gse131907_seed21_g10000_c800.npz` 和同名 `.json`
- Hallmark **7.5** GMT：`h.all.v7.5.symbols.gmt`，与该机器已有 GSVA 结果使用同一文件。

切片 NPZ 的必要字段如下；其他字段可以保留，但两核不读取它们。

| 字段 | 内容 |
|---|---|
| `expression` | 数值矩阵，形状为基因 × 细胞；2000/10000 基因 × 800 细胞；归一化口径见下文 |
| `gene_names` | 长度等于基因数的一维字符串数组，与矩阵行顺序一致；应能用 `allow_pickle=False` 读取 |

同名 JSON 必须是一个对象。`data_path`（原始 RDS 路径）、`bytes`（源文件字节数）
和 `normalization`（归一化说明）用于来源记录；缺失字段会读为 `null`，不会自动补造。
运行记录中的 `source_rds` 和 `source_bytes` 来自前两项。JSON 不需要交互对或数据库字段。

原始数据文件是 `GSE131907_Lung_Cancer_raw_UMI_matrix.rds`。原始提取主机记录为
**642624916 字节**，`data.frame`，**29634 基因 × 208506 细胞**，整数列。
RDS 与切片应使用实验机器上的数据副本，不把其他主机的矩阵当作该机重新提取的结果。

## 切片口径与准备

共享准备脚本位于本目录上一级：[`extract_rds.py`](../extract_rds.py) 和
[`prepare_slices.py`](../prepare_slices.py)。已有切片时直接跳过准备。

- 细胞：`numpy.random.default_rng(21).choice(..., 800, replace=False)`，只抽样一次。
- 基因：在同一批 800 细胞上按原始 UMI 均值降序，稳定处理并列；2000 档嵌套在 10000 档中。
- 归一化：按全部 29634 基因计算 library size，`log1p(counts / library * 10000)`，再按切片最大值缩放，保存为 `expression`。
- 基因集：Hallmark 7.5 与切片基因取交集，至少保留 2 个基因。

没有切片时，先复制 [`config.env.example`](config.env.example) 为 `config.env` 并填写路径：

```bash
set -a && source config.env && set +a
mkdir -p "$SLICE_DIR" "$TMPDIR"
"$PY" "$FAST_ROOT/benchmarks/gse131907/extract_rds.py" \
  --input "$GSE_RDS" --out "$SLICE_DIR" --memory-bytes "$MEMORY_BYTES"
"$PY" "$FAST_ROOT/benchmarks/gse131907/prepare_slices.py" \
  --slice-dir "$SLICE_DIR"
```

提取脚本流式保留 800 列。原始整数载荷约 24.7 GB，不使用 `readRDS` 将全表展开到内存。

## 两个任务与对照

| 包 | 输入 | 任务 |
|---|---|---|
| AddModuleScore-Fast | `expression` 转细胞 × 基因 + Hallmark | `nbin=24`，`ctrl=100`，`seed=1` |
| CisTarget-Fast | 每个细胞内按表达从高到低生成 0-based 秩；Hallmark 成员为 hits | `auc_threshold=0.05`，计算 recovery AUC |

AddModuleScore 对照保留逐集合均值差计算，使用同一 NumPy 随机数流程，**不是 Seurat R 的实际运行**。
CisTarget 优先调用 `ctxcore==0.2.0` 的 `recovery.aucs`；无法调用时回退到本包的
`recovery_auc`，结果 JSON 的 `note` 会记录回退原因。回退不能作为独立官方实现的验证。
保留原有误差比较和计时范围：CisTarget 快速侧包含排名，对照侧复用预先生成的排名；
两者时间不能解释为相同端到端流程的直接加速比。

## 环境与运行

| 因素 | 要求 |
|---|---|
| Python | ≥ 3.10，`numpy>=1.23`；CisTarget 还需要 `scipy>=1.10` |
| 可选官方库 | `ctxcore==0.2.0` + `pandas` |
| 切片准备 | 共享准备脚本还使用 `scikit-learn`、`networkx` |
| BLAS 线程 | `OPENBLAS/OMP/MKL/NUMEXPR/VECLIB=1`，保持已有 GSE 口径 |
| 机器记录 | 保存系统、CPU、Python/NumPy/SciPy/ctxcore 版本和线程变量 |
| 运行方式 | 每个快速侧与对照侧使用新子进程，避免同时运行其他基准 |

```bash
set -a && source config.env && set +a
mkdir -p "$OUT_ROOT"
export PYTHONPATH="$FAST_ROOT/AddModuleScore-Fast/src:$FAST_ROOT/CisTarget-Fast/src${PYTHONPATH:+:$PYTHONPATH}"

"$PY" "$FAST_ROOT/benchmarks/gse131907/five_kernels/run_suite.py" \
  --python "$PY" \
  --fast-root "$FAST_ROOT" \
  --slice-dir "$SLICE_DIR" \
  --gmt "$HALLMARK_GMT" \
  --output-root "$OUT_ROOT" \
  --packages "$PACKAGES" \
  --scales "$SCALES"
```

默认运行两包、2000/10000 两档；例如 `PACKAGES=AddModuleScore` 可以只运行一包。
沿用已有输出保护：目录包含 `suite.lock.json` 时程序退出，应使用新的 `OUT_ROOT`。
保存 `suite.lock.json`、`RESULTS.md`、每个运行侧的 JSON/NPZ、环境配置和源数据文件信息。
`official.json` 文件名沿用原名，实际对照实现应以其中的 `note` 为准。
