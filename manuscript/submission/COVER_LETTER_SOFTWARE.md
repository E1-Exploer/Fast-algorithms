Dear Editors,

Please consider our Original Paper manuscript, “scLazy: an exact-equivalent Python package for accelerating and sharing intermediate computations across single-cell scoring, graph, and network analyses,” for publication in Bioinformatics Advances.

Single-cell transcriptomic workflows routinely run multiple complementary downstream methods—gene-set scoring, manifold autocorrelation, and gene regulatory network (GRN) analysis—on the same expression matrix. Existing tools execute independently, recomputing identical gene moments, cell expression rankings, and sparse cell graphs per method while materializing unread intermediate arrays. Although GPU frameworks and approximate alternatives exist, many laboratories rely on CPU workstations and require exact numerical agreement with published estimators.

We developed **scLazy**, an open-source, pip-installable Python package (`AnnData`-compatible) that accelerates 13 established single-cell algorithms while keeping every published statistical estimator mathematically unchanged (maximum absolute error $0$ to $1.53 \times 10^{-13}$). Through a unified `Session` interface, scLazy shares three intermediate families: (i) gene moments (`AddModuleScore`, `GSVA z-score/PLAGE`, complete Gamma-calibrated `VAM`), (ii) expression rankings (`AUCell`, `GSVA ssGSEA`, `singscore`, `VIPER/aREA`, and `JASMINE` via an exact $O(1)$ zero-shift identity), and (iii) cell-neighborhood graphs and GRN priors (`VISION Geary's C`, `Hotspot`, `Moran's I`, `scTenifoldNet`, `scTenifoldKnk`, `cisTarget`).

All benchmarks use 100% public data (`10x Genomics pbmc3k`, `paul15` hematopoiesis, and scaling ladders up to 20,000 cells and 500 gene sets) with single-threaded three-way comparisons (official R packages, faithful same-language `naive-py` baselines, and `scanpy.tl.score_genes`) to separate language effects from algorithmic gains. Highlights include:
- **3.8×–10.8×** speed-up over official R packages (`Seurat`, `GSVA`, `AUCell`) and up to **42.4×** over `scanpy.tl.score_genes`;
- **1.42×–22.8×** same-language acceleration at 50 sets (rising to **47.9×** for `AUCell` and **26.4×** for `JASMINE` at 500 sets), with transparent reporting of modest 1.06× gain on permutation-bound full VAM and **1.0000** downstream Spearman, Top-K Jaccard, and clustering ARI concordance;
- **2.57×** additional cross-method speed-up and **94.3% peak memory reduction** (`1,068 MiB → 61 MiB` at 20,000 cells) via blocked streaming (`Session.run_rank_family`);
- **71.6×** (`scTenifoldNet`) and **59.9×** (`scTenifoldKnk`) single-threaded same-machine speed-ups at 320 genes, reducing published 7,500 × 5,000 runtimes from 10.3 h to **122.1 s (303×)** and **18.65 s (1,980×)**, plus an additional **1.48×–1.57×** gain from shared GRN construction;
- Cross-platform portability verified across 14 hardware configurations.

The software, unit tests, and one-command benchmark reproduction scripts are available at https://github.com/E1-Exploer/Fast-algorithms. This manuscript has not been published elsewhere and is not under consideration by another journal. All authors have approved the manuscript and declare no competing interests.

Sincerely,

Yongli Hou (hylyt222qb@fmmu.edu.cn)  
Lihua Chen (chenlh@fmmu.edu.cn)  
Department of Immunology, School of Basic Medical Sciences  
Air Force Medical University (The Fourth Military Medical University), Xi'an, China
