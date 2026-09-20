# GSE131907：AddModuleScore / CisTarget 在对方机器上的真实任务

本目录给 **AddModuleScore / CisTarget** 在
**对方机器上的 GSE131907** 上布置与 GSVA 相同口径的切片任务。
合成 7500×7500 梯子仍只写在各包 README 的 Runtime 表里，不要和本任务混报。

## 数据（必须用对方机器上的文件）

1. `GSE131907_Lung_Cancer_raw_UMI_matrix.rds`  
   原始提取主机记录为 **642624916 字节**，`data.frame`，**29634 基因 × 208506 细胞**，整数列，不是 `dgCMatrix`。
2. 若该机器已经做过 GSVA 验证，**直接复用**已有切片，禁止重新抽细胞或重选基因：
   - `gse131907_seed21_g2000_c800.{npz,json}`
   - `gse131907_seed21_g10000_c800.{npz,json}`
3. Hallmark **7.5** GMT：与该机器 GSVA-Fast 使用的是**同一文件**（`h.all.v7.5.symbols.gmt`）。
4. 不要把本机 NPZ / 表达矩阵拷到对方机器再当“真实数据”。RDS 与切片都必须是对方磁盘上的副本或对方按下面步骤抽出的结果。

## 固定抽样

与仓库 `benchmarks/gse131907` 切片脚本相同：

- 细胞：`numpy.random.default_rng(21).choice(..., 800, replace=False)`，只执行一次。
- 基因：同一批 800 细胞上按原始 UMI 均值降序，稳定并列；2000 档嵌套在 10000 档里。
- 归一化：按全部 29634 基因算 library size，`log1p(counts / library * 10000)`，再按该切片最大值缩放（切片 NPZ 的 `expression`）。
- 聚类：2000 基因切片做标准差缩放、截断 [-10,10]、30 个完整 SVD 主成分、无向 15NN、`networkx.louvain_communities(seed=21)`；两档共用标签。
- 基因集方法：Hallmark 7.5 与切片基因取交集，集合至少 2 个基因（与 GSVA 准备脚本相同）。

## 真实任务

| 包 | 输入 | 任务 |
|---|---|---|
| AddModuleScore-Fast | 切片 `expression` 转 **细胞×基因** + Hallmark | `nbin=24`，`ctrl=100`，`seed=1` |
| CisTarget-Fast | 按细胞把基因按表达从高到低排成 0-based 秩；Hallmark 成员为 hits | `auc_threshold=0.05`（与 pySCENIC cisTarget 核相同，不是 GENIE3） |

官方对照：AddModuleScore 为同一 Φ 的嵌套循环；CisTarget 优先 `ctxcore==0.2.0` `recovery.aucs`。缺官方包时 JSON 的 `note` 会写明回退，不能冒充 PyPI/R 墙钟。

## 环境（全部必要因素）

复制 [`config.env.example`](config.env.example) 为 `config.env`，改成对方路径。

| 因素 | 要求 |
|---|---|
| OS | Linux 或 macOS；记录 `platform` 与 CPU `model name` |
| Python | ≥ 3.10，与 `numpy>=1.23`；CisTarget 对照还要 `scipy>=1.10` |
| 可选官方库 | `ctxcore==0.2.0` + `pandas` |
| BLAS 线程 | **1**（`OPENBLAS/OMP/MKL/NUMEXPR/VECLIB=1`）。这是 GSE 共享口径（与 GSVA 子进程一致）。合成梯子用过 8 线程，**不要混进本表** |
| TMPDIR | 大磁盘；不要用小的 `/tmp` |
| 内存 | 全表 RDS 整数载荷约 24.7 GB。若对方没有现成切片，必须用 `extract_rds.py` **流式只留 800 列**，禁止 `readRDS` 全表 dense |
| 空闲机器 | 每个 arm 新子进程；不要并行跑其它基准 |
| 源码 | 当前 `Fast-algorithms` checkout；用 `PYTHONPATH` 指向各包 `src/`，或 `pip install -e` |

若对方还没有切片：

```bash
set -a && source config.env && set +a
mkdir -p "$SLICE_DIR" "$TMPDIR"
"$PY" "$FAST_ROOT/benchmarks/gse131907/extract_rds.py" \
  --input "$SOURCE_RDS" --out "$SLICE_DIR" --memory-bytes "$HW_MEMSIZE"
"$PY" "$FAST_ROOT/benchmarks/gse131907/prepare_slices.py" \
  --slice-dir "$SLICE_DIR"
```

`extract` / `prepare` **拒绝覆盖**。已有文件则跳过这两步。

## 运行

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

只跑其中一包时把 `PACKAGES` 改成例如 `AddModuleScore`。结果目录已存在 `suite.lock.json` 时程序退出，换新的 `OUT_ROOT`。

提交对方结果时同时保留：`suite.lock.json`、`RESULTS.md`、各 arm 的 `fast.json`/`official.json`/`*.npz`、`config.env`（可打码绝对路径但保留文件名与字节数）、Python/NumPy/SciPy/ctxcore 版本、CPU、线程变量、RDS 路径与字节数、GMT 字节数。

## 和已有数字的关系

- GSVA / Arboreto / Net 的 GSE 表仍以它们自己的 `RESULTS.md` 为准。
- 本套件对齐的是 **同一批细胞、基因、归一化、Louvain、Hallmark**，不是把合成梯子时间抄到 GSE 表里。
- AddModuleScore 对照使用 NumPy RNG，**不是** Seurat `sample()`；与 Seurat 逐位相同需要另给 R 对照或共享 control 下标。
