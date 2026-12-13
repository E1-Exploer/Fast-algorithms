Dear Editors,

Please consider our Original Paper manuscript, “scLazy: an exact-equivalent Python package for accelerating and sharing intermediate computations across single-cell scoring, graph, and network analyses,” for publication in *Bioinformatics Advances* (or as a Software Article if formatted for *BMC Bioinformatics*).

Single-cell transcriptomic workflows routinely chain multiple complementary downstream analyses—gene-set scoring, manifold autocorrelation, and gene regulatory network (GRN) perturbation—on the same expression matrix. Because existing packages execute independently, identical gene moments, cell expression rankings, sparse KNN graphs, and network priors are recomputed per method while large intermediate matrices are materialized in full. Although GPU frameworks and approximate estimators exist, many clinical and academic laboratories operate on CPU-only hardware and require exact mathematical equivalence to published statistical definitions.

We present **scLazy**, an open-source, pure-CPU, pip-installable Python package (`AnnData`-compatible, including `backed='r'` out-of-core `.h5ad` streaming) that unifies and accelerates **14 core single-cell algorithms** across three shared-intermediate families while matching every published mathematical estimator to machine precision (maximum absolute error `0` to `1.96 × 10^-13` against official R `GSVA 2.4.4` and reference formulas; clustering ARI `= 1.0000`). Through a unified `Session` interface, scLazy shares:
1. **Gene moments**: `AddModuleScore`, `GSVA z-score`, `GSVA PLAGE`, and complete Gamma-calibrated `VAM`;
2. **Expression rankings**: `AUCell`, `GSVA ssGSEA`, `singscore`, `VIPER/aREA`, and `JASMINE` (via an exact $O(1)$ zero-shift rank identity);
3. **Cell-neighborhood graphs & GRN priors**: `VISION` Geary's C, `Hotspot`, Cliff–Ord `Moran's I`, `scTenifoldNet`, and `scTenifoldKnk` (with `cisTarget` maintained separately as an optional companion module).

All evaluations use 100% public benchmarks—including `10x Genomics pbmc3k`, `paul15` mouse hematopoiesis, real non-resampled `10x PBMC-10k v3` (11,537 cells), `PBMC-68k` (68,551 cells), a real 108,717-cell `.h5ad` atlas, `10x Visium V1_Human_Lymph_Node` spatial transcriptomics, human MSigDB Hallmark pathways, human `CollecTRI` regulons, and CZ CELLxGENE human NK cells—with strict single-threaded Protocol 1 parity and explicit JIT warmup against official R packages (`GSVA`, `AUCell`, `UCell`, `Seurat`), faithful same-language Python baselines, `Scanpy`, `decoupler`, `pyVIPER`, and `pyucell`:
- **3.8×–10.8×** single-threaded speed-up over official R packages (`Seurat`, `GSVA`, `AUCell`), **5.71×–7.89×** over native sparse R `AUCell`/`UCell` on `PBMC-10k`, **2.08×–2.86×** over warmed `decoupler` (`110.0×` on `CollecTRI VIPER`, with 3-method streaming `6.06 s` running faster than warmed single-method `decoupler AUCell` `6.21 s`), **1.23×–1.65×** over `pyVIPER` with **27.4×** lower memory, and up to **42.4×** over `scanpy.tl.score_genes` (while candidly reporting bounded `1.06×` gain on permutation-bound full Gamma `VAM`);
- **224.9× (1-core) to 468.5× (8-core)** speed-up over same-machine official R `scTenifoldKnk` on real `pbmc3k` gene slices (`scTenifoldNet` **148.5×**), plus **1.48×–1.57×** additional end-to-end gain from shared GRN construction;
- **Controlled 4-method shared-sorting ablation & out-of-core scaling**: on `PBMC-68k`, unifying `AUCell + ssGSEA + JASMINE + VIPER/aREA` cuts cell sorts by **75%** (`274,204 → 68,551`), speeding up execution by **2.68×** (1t) to **4.26×** (4t) with exact `0.0` error; on a real `108,717 × 21,648` `.h5ad` atlas, `backed='r'` out-of-core streaming completes all four rank methods in `1.75 GiB` peak OS RSS (`53–66 MiB` ΔRSS for backed moment scorers) versus `52.6 GiB` full dense materialization;
- **Cross-modality spatial & NK-cell applications**: a single physical spatial graph drives Visium lymph-node `Moran's I`, `Hotspot`, and `VISION` simultaneously (error `≤ 4.33 × 10^-15`, recovering germinal-center, T-zone, and plasma microanatomy), and a 10-method NK-cell workflow completes in `2.39 s` plus a `CD226` virtual knockout in `0.43 s`;
- Cross-platform portability verified across 14 heterogeneous Windows, macOS (`arm64`/`x86_64`), and Linux machines (303 paired records, intentionally excluding unstable `CellOracle` regression until cross-OS BLAS variance is resolved).

The installable software (`pip install sclazy`, https://pypi.org/project/sclazy/), GitHub Actions CI unit tests (`pytest tests/`), and public benchmark reproduction scripts are openly available under the MIT license at https://github.com/E1-Exploer/Fast-algorithms and permanently archived at Zenodo (`DOI: 10.5281/zenodo.24834628`). This manuscript has not been published elsewhere and is not under consideration by another journal. All authors have read and approved the submission and declare no competing interests.

Sincerely,

Yongli Hou (hylyt222qb@fmmu.edu.cn)  
Lihua Chen (chenlh@fmmu.edu.cn)  
Department of Immunology, School of Basic Medical Sciences  
Air Force Medical University (The Fourth Military Medical University), Xi'an, China
