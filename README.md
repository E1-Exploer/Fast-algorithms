# Fast-algorithms

Monorepo of exact-equivalent acceleration packages under [`E1-Exploer`](https://github.com/E1-Exploer). Each subdirectory is a standalone installable package with its own history.

## Packages

The repository currently contains 13 standalone packages in the table below.

| Directory | Language | Role |
|---|---|---|
| [AUCell-Fast](AUCell-Fast) | Python | Recovery-AUC / pySCENIC-style AUCell |
| [AddModuleScore-Fast](AddModuleScore-Fast) | Python | Seurat AddModuleScore |
| [Arboreto-Fast](Arboreto-Fast) | Python | Shared-plan depth-1 stump importance (limited GRN kernel) |
| [CellOracle-Fast](CellOracle-Fast) | Python | GRN / perturbation |
| [CisTarget-Fast](CisTarget-Fast) | Python | ctxcore cisTarget recovery AUC / NES |
| [CSOmap-Fast](CSOmap-Fast) | R / C++ | 3D t-SNE / affinity (package name `CSOmapR`) |
| [GSVA-Fast](GSVA-Fast) | Python | Gene-set variation analysis |
| [NMF-Fast](NMF-Fast) | Python | Non-negative matrix factorization |
| [NicheNet-Fast](NicheNet-Fast) | R + Python | Ligand activity / PPR (`nichenetfast`) |
| [CellChat-Fast](CellChat-Fast) | Python | Cell–cell communication probability |
| [WGCNA-Fast](WGCNA-Fast) | Python | Weighted topological overlap |
| [scTenifoldKnk-Fast](scTenifoldKnk-Fast) | Python | Virtual knockout |
| [scTenifoldNet-Fast](scTenifoldNet-Fast) | Python | Tensor-based GRN |

Each package has `README.md` and `OPTIMIZATION_REPORT.md` for methods, numbers, and caveats versus the original tools.

## Experimental additions, 2026-09-21

The retained packages above are joined by three **experimental numerical
kernels**, selected along the same cell–gene analysis workflow:

| Directory | Added analysis | Implemented scope |
|---|---|---|
| [VAM-Fast](VAM-Fast) | Gene-program distance with variance weighting | Diagonal squared distances; excludes Gamma calibration |
| [VIPER-Fast](VIPER-Fast) | Regulator activity from signed targets | Finite, unweighted aREA ES/NES; excludes full VIPER preprocessing/corrections |
| [VISION-Fast](VISION-Fast) | Program consistency across cell neighborhoods | Average ranks + Geary C on a supplied graph; excludes full VISION workflow |

See the [candidate review](候选方法调研.md),
[measured results and limitations](新增方法优化结果.md), and
[shared workflow entry point](benchmarks/gse131907/new_methods/README.md).
The entry point reads one saved cell–gene object and connects AddModuleScore,
VAM, aREA and a shared neighborhood graph. It does not imply every method uses
the same normalization or tie handling, or that partial kernels replace the
complete upstream software. CellChat-Fast and WGCNA-Fast are in the repository
again because the manuscript reports them. UCell-Fast, ULM-Fast, and
CellPhoneDB-Fast remain excluded.

## Shared computations across methods

[CellWorkflow](CellWorkflow) combines compatible preparation steps across
packages: gene statistics, expression sorting, and GRN construction/denoising.
It also connects program and regulator scores to one supplied VISION graph.
The independent execution baseline calls the current optimized packages with
the same inputs and parameters.

See the [14-method computation map](统一计算方法图谱.md),
[800-cell validation results](共享计算验证结果.md), and
[reproduction scripts](CellWorkflow/benchmarks/README.md). The map distinguishes
identical reusable intermediates from merely similar computations; real motif
rankings, ligand priors, expression ranks, and cell-state graphs keep their
separate meanings. These comparisons measure additional cross-method savings,
not historical speedups against the original upstream software.

The [second optimization round](第二轮优化验证.md) measures further gene-set
preparation, shared regression/prior work and network-memory changes against
the frozen previous Fast version, again using only the same 800 cells.
It reports both speedups and tradeoffs, including slower memory-saving PCR,
optional CP reuse, and the existing CSOmap regression-check limitation.
[Reproduction scripts and raw measurements](CellWorkflow/benchmarks/round2/README.md)
also document the remaining optimization opportunities in the current code.

The [third optimization round](第三轮优化记录.md) completes shared cisTarget
recovery, CellOracle sharing across target batches with streamed summaries,
and sparse internal scTenifoldNet priors. The same 800-cell selection is retained;
cisTarget uses a real motif-ranking database and its original gene background.
Measurements include unchanged/slightly slower full-network timing as well as
memory savings. [Reproduction instructions](CellWorkflow/benchmarks/round3/README.md)
include the patch needed to reconstruct the complete second-round baseline,
all individual measurements, boundary fixes, and failed attempts.

The [GSE131907 results summary](benchmarks/gse131907/RESULTS.md) records the
historical changes and validation status, including results for packages
that have since been removed. AddModuleScore and CisTarget reuse the same
seed-21 slices on the test machine; see the
[shared benchmark instructions](benchmarks/gse131907/five_kernels/README.md).
This update includes code, tests, experiment scripts and summaries; raw data
and generated experiment arrays remain outside the repository.

For additional real-data validation, see the [dataset guide](实验数据源.md).
It lists four reusable public datasets, download links, brief preparation
steps and module-specific input requirements. These datasets have not yet
been downloaded in full or benchmarked in this project.

## CPU and memory optimization, 2026-09-18

The six packages AUCell, NMF, NicheNet, CellOracle,
scTenifoldKnk and CSOmap include CPU/memory changes, short correctness
checks and per-package `实验计划.md` files. See the
[analysis and validation summary](CPU内存优化汇总.md).
Large experiments have not been run; current checks and known limitations
are listed separately from historical performance results.

## Install one package

Python (from this repo root):

```bash
python -m pip install -e "./AUCell-Fast"
```

R:

```r
# local
devtools::install_local("CSOmap-Fast")
devtools::install_local("NicheNet-Fast")

# from GitHub
remotes::install_github("E1-Exploer/Fast-algorithms", subdir = "CSOmap-Fast")
remotes::install_github("E1-Exploer/Fast-algorithms", subdir = "NicheNet-Fast")
```

Do not `pip install .` at the monorepo root — there is no umbrella Python package.

## Layout

```text
Fast-algorithms/
  AUCell-Fast/
  Arboreto-Fast/
  ...
  README.md          # this file
```
