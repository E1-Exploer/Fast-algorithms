# scTenifoldKnk-Fast

[scTenifoldKnk](https://github.com/cailab-tamu/scTenifoldKnk) 1.1 虚拟敲除管线，建立在 **scTenifoldNet-Fast** 核上。

## 加速方法与效果

### 方法

- 不重写 secular PCR；`makeNetworks` 调用 Fast `pcNet`
- 向量化 `strictDirection` / 行置零 KO
- **0.2.0**：CSR 稀疏网络；缓存流形 degree；`sc_tenifold_knk_many` **共享 WT**

### 效果（`pytest` 11 passed）

| 任务 | v0.1 | v0.2 | 加速 |
|---|---:|---:|---:|
| 单 KO 200 基因 | 0.164 s | 0.104 s | **1.57×** |
| 8 KO 批量 @200 | 1.176 s | 0.251 s | **4.68×** |
| 相对 R `makeNetworks`（小规模） | — | — | ~**7×**（v1 报告） |

WT/KO vs v1 误差 **0**。

## 与原方法的差异

| 项目 | 原 scTenifoldKnk 1.1 | 本仓库 |
|---|---|---|
| KO / direction / 流形 / dRegulation 语义 | R | **相同**（固定网络下游已测） |
| pcNet | scTenifoldNet 1.4 | **scTenifoldNet-Fast**（secular 等） |
| 细胞重抽样 | `set.seed` + `sample.int` | NumPy；**非逐比特**；用 `cell_indices=` 回放 R 抽样 |
| CP 初值 | `rnorm` | 同 Net-Fast：需共享因子才逐迭代对齐 |
| QC | `scQC` | 近似 fivenum 铰链；默认示例常 `qc=False` |
| `plotKO` 等 | 有 | **未实现** |
| 依赖 | 单独 R 包 | **先安装**同目录 `scTenifoldNet-Fast` |
| Newton secular | — | **不**重写；遵循 Net-Fast 既有路径 |

---

## Installation

Python ≥ 3.10. Install **scTenifoldNet-Fast** first, then this package. From PowerShell (Windows) or bash (Linux/macOS):

```bash
python -m pip install -e "../scTenifoldNet-Fast"
python -m pip install -e ".[test]"
python -m pytest
```

Optional R golden tests: `Rscript` on `PATH` or `RSCRIPT`, plus scTenifoldKnk / scTenifoldNet.

## Usage

```python
from sctenifoldknkfast import sc_tenifold_knk, sc_tenifold_knk_many
result = sc_tenifold_knk(counts, gene_ko="GATA1", gene_names=ids, qc=False)
batch = sc_tenifold_knk_many(counts, ["GATA1", "SPI1"], gene_names=ids)
```

Cite Osorio / Cai et al. 细节见 `OPTIMIZATION_REPORT.md`。
