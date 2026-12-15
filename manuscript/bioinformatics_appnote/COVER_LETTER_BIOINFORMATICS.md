Dear Editors,

Please consider our **Application Note** manuscript, “scLazy: an exact-equivalent Python package for accelerating and sharing intermediate computations across single-cell scoring, graph, and network analyses,” for publication in *Bioinformatics* (Subject area: **Gene Expression** / **Systems Biology**).

Single-cell and spatial transcriptomics workflows routinely chain multiple complementary downstream algorithms—gene-set scoring, manifold/spatial autocorrelation, and gene regulatory network (GRN) perturbation—on the same expression matrix. Because existing tools run independently, identical gene moments, cell expression rankings, sparse neighbor graphs, and denoised network priors are repeatedly recomputed while large dense intermediates are materialized in full.

We present **scLazy** (`v1.1.0`), a pure-CPU, pip-installable, `AnnData`-compatible Python package that unifies and accelerates **14 established single-cell algorithms** across three shared-intermediate families while keeping every published statistical estimator mathematically unchanged (`0` to `1.96 × 10^-13` max error vs. official R `GSVA 2.4.4` and reference kernels; `VAM` fixed-permutation distance `2.36 × 10^-11`, Gamma CDF `5.88 × 10^-15`; downstream clustering ARI `= 1.0000`). Key contributions validated on 100% public data include:
- **Controlled 4-method shared-sorting ablation on `PBMC-68k` (68,551 cells)**: unifying `AUCell`, `ssGSEA`, `JASMINE`, and `VIPER/aREA` cuts cell sorts by **75%** (`274,204 → 68,551`), yielding **2.68×** same-thread sharing speed-up (`4.26×` at 4 threads) with exact `0.0` error across all 68,551 cells, alongside native sparse CSR moment scoring (`< 1 s`, `< 30 MiB` ΔRSS);
- **Out-of-core `backed='r'` streaming on a real `108,717 × 21,648` `.h5ad` atlas**: streams all four rank-family methods via `memmap_dir` in **`1.71 GiB`** peak OS RSS (`53–66 MiB` ΔRSS for backed moment scorers) versus `52.6 GiB` full dense materialization;
- **Competitive single-method CPU speed**: **3.8×–10.8×** over official R scorers (`5.71×–7.89×` over sparse R `AUCell`/`UCell`), **2.08×–2.86×** over warmed `decoupler` (`110.0×` on `CollecTRI VIPER`), **1.23×–1.65×** over `pyVIPER` (`27.4×` less memory), and **224.9×–468.5×** over same-machine R `scTenifoldKnk`;
- **Cross-modality spatial and immunological utility**: single-graph sharing on `10x Visium` human lymph node (`4,035 × 19,813` genes, error `≤ 4.33 × 10^-15`) and a 10-method human NK-cell workflow (`2.39 s`) plus `CD226` virtual knockout (`0.43 s`).

The package (`pip install sclazy`, https://pypi.org/project/sclazy/), GitHub Actions CI tests, and full benchmark reproduction scripts are openly available under the MIT license at https://github.com/E1-Exploer/Fast-algorithms and archived on Zenodo (`DOI: 10.5281/zenodo.24834628`). This manuscript is formatted strictly within the *Bioinformatics* 4-page Application Note limits, is not under consideration elsewhere, and has been approved by all authors.

Sincerely,  
Yongli Hou (hylyt222qb@fmmu.edu.cn)  
Lihua Chen (chenlh@fmmu.edu.cn)  
Department of Immunology, School of Basic Medical Sciences  
Air Force Medical University, Xi'an, China
