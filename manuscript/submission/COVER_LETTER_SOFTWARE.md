Dear Editors,

Please consider our Original Paper manuscript, “scLazy: an exact-equivalent Python package for accelerating and sharing intermediate computations across single-cell scoring, graph, and network analyses,” for publication in *Bioinformatics Advances* (or as a Software Article if formatted for *BMC Bioinformatics*).

Single-cell transcriptomic workflows routinely chain multiple complementary downstream analyses—gene-set scoring, manifold autocorrelation, and gene regulatory network (GRN) perturbation—on the same expression matrix. Because existing packages execute independently, identical gene moments, cell expression rankings, sparse KNN graphs, and network priors are recomputed per method while large intermediate matrices are materialized in full. Although GPU frameworks and approximate estimators exist, many clinical and academic laboratories operate on CPU-only hardware and require exact mathematical equivalence to published statistical definitions.

We present **scLazy**, an open-source, pure-CPU, pip-installable Python package (`AnnData`-compatible) that unifies and accelerates **14 core single-cell algorithms** across three shared-intermediate families while matching every published mathematical estimator to machine precision (maximum absolute error `0` to `1.53 × 10^-13`; clustering ARI `= 1.0000`). Through a unified `Session` interface, scLazy shares:
1. **Gene moments**: `AddModuleScore`, `GSVA z-score`, `GSVA PLAGE`, and complete Gamma-calibrated `VAM`;
2. **Expression rankings**: `AUCell`, `GSVA ssGSEA`, `singscore`, `VIPER/aREA`, and `JASMINE` (via an exact $O(1)$ zero-shift rank identity);
3. **Cell-neighborhood graphs & GRN priors**: `VISION` Geary's C, `Hotspot`, Cliff–Ord `Moran's I`, `scTenifoldNet`, and `scTenifoldKnk` (with `cisTarget` maintained separately as an optional companion module).

All evaluations use 100% public benchmarks—including `10x Genomics pbmc3k`, `paul15` mouse hematopoiesis, real non-resampled `10x PBMC-10k v3` (11,537 cells) and `PBMC-68k` (68,551 cells), human MSigDB Hallmark pathways, human `CollecTRI` regulons (188 TFs), and CZ CELLxGENE human NK cells—with strict single-threaded Protocol 1 parity against official R packages, faithful same-language Python baselines, `Scanpy`, `decoupler`, `pyVIPER`, and `pyucell`:
- **3.8×–10.8×** single-threaded speed-up over official R packages (`Seurat`, `GSVA`, `AUCell`), **6.3×–7.8×** over `decoupler` on `PBMC-10k` (`110.0×` on `CollecTRI VIPER`), **1.23×–1.65×** over `pyVIPER` with **27.4×** lower memory, **1.23×–1.40×** over `pyucell` on `PBMC-10k` without approximate Spearman drift (`0.318` vs. `AUCell`), and up to **42.4×** over `scanpy.tl.score_genes` (while candidly reporting bounded `1.06×` gain on permutation-bound full Gamma `VAM`);
- **224.9× (1-core) to 468.5× (8-core)** speed-up over same-machine official R `scTenifoldKnk` on real `pbmc3k` gene slices (`scTenifoldNet` **148.5×**), plus **1.48×–1.57×** additional end-to-end gain from shared GRN construction;
- **94.3%–97.2% peak working-memory reduction** via cell-blocked streaming (`Session.run_rank_family`), cutting three-method theoretical dense rank storage from `7.38 GiB` to **`210.5 MiB`** on 68,551 real cells (`PBMC-68k`), and executing a 10-method NK-cell workflow in `2.39 s` plus a batched `CD226` virtual knockout in `0.43 s` (`JUN`, FDR `9.82 × 10^-5`);
- Cross-platform portability verified across 14 heterogeneous Windows, macOS (`arm64`/`x86_64`), and Linux machines (303 paired records, intentionally excluding unstable `CellOracle` regression until cross-OS BLAS variance is resolved).

The installable software (`pip install sclazy`, https://pypi.org/project/sclazy/), GitHub Actions CI unit tests (`pytest tests/`), and public benchmark reproduction scripts are openly available under the MIT license at https://github.com/E1-Exploer/Fast-algorithms and permanently archived at Zenodo (`DOI: 10.5281/zenodo.24834628`). This manuscript has not been published elsewhere and is not under consideration by another journal. All authors have read and approved the submission and declare no competing interests.

Sincerely,

Yongli Hou (hylyt222qb@fmmu.edu.cn)  
Lihua Chen (chenlh@fmmu.edu.cn)  
Department of Immunology, School of Basic Medical Sciences  
Air Force Medical University (The Fourth Military Medical University), Xi'an, China
