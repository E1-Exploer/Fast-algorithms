# Fast-algorithms

Monorepo of exact-equivalent acceleration packages under [`E1-Exploer`](https://github.com/E1-Exploer). Each subdirectory is a standalone installable package with its own history.

## Packages

| Directory | Language | Role |
|---|---|---|
| [AUCell-Fast](AUCell-Fast) | Python | Recovery-AUC / pySCENIC-style AUCell |
| [AddModuleScore-Fast](AddModuleScore-Fast) | Python | Seurat AddModuleScore |
| [Arboreto-Fast](Arboreto-Fast) | Python | Shared-plan depth-1 stump importance (limited GRN kernel) |
| [CellChat-Fast](CellChat-Fast) | Python | Cell–cell communication |
| [CellOracle-Fast](CellOracle-Fast) | Python | GRN / perturbation |
| [CellPhoneDB-Fast](CellPhoneDB-Fast) | Python | CellPhoneDB statistical scores |
| [CisTarget-Fast](CisTarget-Fast) | Python | ctxcore cisTarget recovery AUC / NES |
| [CSOmap-Fast](CSOmap-Fast) | R / C++ | 3D t-SNE / affinity (package name `CSOmapR`) |
| [GSVA-Fast](GSVA-Fast) | Python | Gene-set variation analysis |
| [NMF-Fast](NMF-Fast) | Python | Non-negative matrix factorization |
| [NicheNet-Fast](NicheNet-Fast) | R + Python | Ligand activity / PPR (`nichenetfast`) |
| [UCell-Fast](UCell-Fast) | Python | UCell Mann–Whitney signature scores |
| [ULM-Fast](ULM-Fast) | Python | decoupler univariate linear model |
| [WGCNA-Fast](WGCNA-Fast) | Python | Weighted gene co-expression |
| [scTenifoldKnk-Fast](scTenifoldKnk-Fast) | Python | Virtual knockout |
| [scTenifoldNet-Fast](scTenifoldNet-Fast) | Python | Tensor-based GRN |

Each package has `README.md` and `OPTIMIZATION_REPORT.md` for methods, numbers, and caveats versus the original tools.

The [GSE131907 results summary](benchmarks/gse131907/RESULTS.md) records the
latest WGCNA, GSVA, Arboreto and scTenifoldNet changes and validation status.
CellPhoneDB, AddModuleScore, CisTarget, UCell and ULM reuse the same seed-21
slices on the test machine; see [five_kernels](benchmarks/gse131907/five_kernels/README.md).
This update includes code, tests, experiment scripts and summaries; raw data
and generated experiment arrays remain outside the repository.

## CPU and memory optimization, 2026-09-18

The remaining six packages (AUCell, NMF, NicheNet, CellOracle,
scTenifoldKnk and CSOmap) now include CPU/memory changes, short correctness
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
