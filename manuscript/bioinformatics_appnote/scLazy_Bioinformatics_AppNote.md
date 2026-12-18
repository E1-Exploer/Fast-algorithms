# scLazy: an exact-equivalent Python package for accelerating and sharing intermediate computations across single-cell scoring, graph, and network analyses

Yuen Zeng^1,2,#, Ruiyan Liu^1,#, Huijie Zhang^3,#, Ling Liu^4,#, Hongjie Xie^5, Zhangchi Feng^6,7, Yangyifei Luo^6, Yongli Hou^1,* and Lihua Chen^1,2,*

^1 Department of Immunology, School of Basic Medical Sciences, Air Force Medical University, Xi'an, China  
^2 State Key Laboratory of Holistic Integrative Management of Gastrointestinal Cancers, The Fourth Military Medical University, Xi'an, China  
^3 Department of Cell Biology, Air Force Medical University, Xi'an, China  
^4 Department of Plastic Surgery, Xijing Hospital, Fourth Military Medical University, 127 Changle West Road, Xi'an, 710032, China  
^5 WSE Laboratory, Beihang University, Beijing, China  
^6 SpeedAI  
^7 Beihang University, Beijing, China  

^# These authors contributed equally.  
^* Corresponding authors: Yongli Hou (hylyt222qb@fmmu.edu.cn); Lihua Chen (chenlh@fmmu.edu.cn).

---

## Abstract

**Summary:** Single-cell and spatial transcriptomic workflows routinely chain gene-set scoring, graph autocorrelation, and gene regulatory network (GRN) analyses on one expression matrix, repeatedly recomputing identical gene moments, cell rankings, sparse graphs, and network priors. We present **scLazy**, a pure-CPU, `AnnData`-compatible Python package accelerating 14 established algorithms across three shared-intermediate families while preserving published estimators (`0` to `1.96 × 10^-13` max error vs. R `GSVA` and reference kernels; `VAM` distance `2.36 × 10^-11`, Gamma CDF `5.88 × 10^-15`; ARI $= 1.0000$). Through `Session`, `scLazy` unifies blocked shared-rank streaming (`AUCell`, `ssGSEA`, `JASMINE`, `VIPER/aREA`), native sparse/backed moment scoring (`AddModuleScore`, `GSVA z-score/PLAGE`, `VAM`), and shared graph/GRN kernels (`VISION`, `Hotspot`, `Moran's I`, `scTenifoldNet/Knk`). Across public `pbmc3k`, `paul15`, `PBMC-10k`, `PBMC-68k`, a 108,717-cell `.h5ad` atlas, and `10x Visium` lymph-node data, `scLazy` cuts 4-method `PBMC-68k` cell sorts by 75% (`2.68×` 1-thread, `4.26×` 4-thread; `0.0` error), streams 108,717 × 21,648 cells out-of-core in `1.71 GiB` peak OS RSS, and accelerates same-machine R `scTenifoldKnk` by `224.9×–468.5×`.

**Availability and implementation:** `pip install sclazy` (https://pypi.org/project/sclazy/); source, CI tests, and benchmarks at https://github.com/E1-Exploer/Fast-algorithms (MIT license) and archived on Zenodo (`DOI: 10.5281/zenodo.24834628`).

**Contact:** hylyt222qb@fmmu.edu.cn; chenlh@fmmu.edu.cn

**Supplementary information:** Supplementary data are available at *Bioinformatics* online.

---

## 1. Introduction

Single-cell RNA sequencing (scRNA-seq) and spatial transcriptomics studies routinely run multiple complementary downstream tools on the same expression matrix to cross-validate pathway activity, transcription factor (TF) enrichment, spatial/manifold autocorrelation, and gene-network perturbation [1–4]. Typical analyses combine rank-based scorers (`AUCell`, `GSVA ssGSEA`, `singscore`, `VIPER/aREA`, `JASMINE`), moment-based scorers (`Seurat AddModuleScore`, `GSVA z-score/PLAGE`, Gamma-calibrated `VAM`), graph autocorrelation statistics (`VISION`, `Hotspot`, `Moran's I`), and tensor GRN frameworks (`scTenifoldNet`, `scTenifoldKnk`) [5–14].

Because these algorithms were released as independent R or Python packages, multi-method workflows incur two dominant computational penalties: (i) **redundant preparation**, where identical gene means/variances, cell expression rankings, sparse neighbor graphs, or denoised networks are recomputed per gene set or per method; and (ii) **unnecessary dense materialization**, where full cell × gene arrays are allocated even when the target statistic only reads a compact summary. Existing acceleration strategies target distinct niches: GPU engines (`rapids-singlecell` [15]) require CUDA hardware; disk-backed layers (`BPCells` [16]) focus on storage primitives; alternative estimators (`UCell` [17]) define new statistics; and single-method ports (`pyVIPER` [18], `FastSCODE` [19]) or multi-method wrappers (`decoupleR` [20]) execute preparations independently per call.

Here, we introduce **scLazy**, a pure-CPU Python package operating at a complementary systems layer: **cross-method intermediate reuse** paired with **cell-blocked and out-of-core streaming**. Requiring only `NumPy` [21] and `SciPy` [22] (with optional `AnnData` [23] and `Numba` [24]), `scLazy` accelerates 14 core algorithms while preserving every published mathematical formula, tie-breaking rule, and normalization convention to machine precision.

---

## 2. Implementation and architecture

The primary entry point is `sclazy.Session(data, layer=None)`, which binds to a dense array, sparse CSR/CSC matrix, or disk-backed `AnnData(..., backed='r')` object and lazily constructs and tracks three compatible intermediate families via transparent reuse counters (`session.stats`; Fig. 1 and Supplementary Table S1):

1. **Shared gene moments (Family A):** Computes per-gene means and sample variances ($n-1$ denominator) once. For sparse CSR/CSC and `backed='r'` inputs, `AddModuleScore` and `GSVA z-score` execute directly via chunked sparse matrix multiplications without densifying the full matrix. Full standardized expression is materialized only when `GSVA PLAGE` reads it and released immediately in `Session.run_moment_family()`.
2. **Shared expression rankings (Family B):** Performs a single stable descending sort per cell chunk and derives method-specific tie conventions in $O(G)$ linear passes without re-sorting: randomized 0-based ties (`AUCell`), ascending average ranks (`VIPER/aREA`, `ssGSEA`), and expressed-only ranks (`JASMINE`). On nonnegative expression chunks, zeros are strictly smaller than all expressed ($x_{gc} > 0$) entries, recovering JASMINE's expressed-only average rank in $O(1)$ time as $r_{\text{exp}}(g, c) = r_{\text{full}}(g, c) - Z_c$ (where $Z_c$ is the per-cell zero count; chunks containing negative values automatically fall back to exact positive-only ranking).
3. **Shared cell/spatial graph and GRN priors (Family C):** `SharedCellGraph` constructs the sparse CSR adjacency matrix $W$ once—accepting KNN indices/distances or any arbitrary physical spatial graph (`set_graph(sparse_matrix=W)`)—and precomputes degrees and Cliff–Ord invariants ($S_0, S_1, S_2$ [25]) shared by `VISION`, `Hotspot`, and `Moran's I`. For GRN analyses, `scTenifoldNet` and `scTenifoldKnk` share CPM normalization, principal-component regression (`pcnet_backend="secular"`), and CP tensor denoising, with `sc_tenifold_knk_many` reusing one wild-type network across multiple knockouts.

To resolve the time–memory trade-off of naive in-memory caching, `Session.run_rank_family(..., area_plan=plan, sample_chunk=256, memmap_dir=...)` streams cells in blocks, sharing one sort across `AUCell`, `ssGSEA`, `JASMINE`, and `VIPER/aREA` while bounding temporary rank memory to $O(G \times \text{chunk})$. Cross-cell normalizations (`ssGSEA` global range `ptp` and `JASMINE` per-set `min–max`) accumulate in `float64` across all chunks and rescale in a second linear pass, maintaining algebraic equivalence with full in-memory execution.

**Listing 1. Unified multi-family `Session` workflow supporting `backed='r'` and spatial graphs.**
```python
import sclazy

sess = sclazy.Session(adata)  # in-memory AnnData, sparse CSR, or backed='r' .h5ad
sess.set_graph(indices=knn_idx, distances=knn_dist)  # or sparse_matrix=W_spatial
rank_res = sess.run_rank_family(
    gene_sets, area_plan=plan, sample_chunk=256, n_jobs=4, memmap_dir="scores_tmp"
)
z_scores, hs_res, mi_res = sess.gsva_zscore(gene_sets), sess.hotspot(), sess.morans_i()
```

![](../figures/fig1_workflow.png)

**Figure 1.** Overall architecture of `scLazy`: three shared-intermediate families (`Moments`, `Rankings`, `Graph & GRN`) and four exact-equivalent execution operators (batched evaluation, summary retention, blocked/out-of-core streaming, and cross-method reuse).

---

## 3. Benchmarks and applications

All single-threaded benchmarks pinned BLAS, OpenMP, Numba, and PyTorch to 1 thread with explicit JIT warmup (Protocol 1; full details in Supplementary Methods). Large-scale 68k/108k benchmarks measured pure wall-clock time and independent child-process OS peak RSS / ΔRSS via `psutil`. Table 1 summarizes key performance and exactness results across six public datasets.

**Table 1. Summary of `scLazy` exactness, speed-up, and memory performance across public single-cell and spatial benchmarks.**

| Benchmark & Dataset | Comparison / Mode | Speed-up | Memory / Resource | Max abs. error |
|---|---|---:|---:|---:|
| `pbmc3k` (2,700 × 2,000, 50 sets) | Official R `Seurat`/`GSVA`/`AUCell` (1t) | **3.8×–10.8×** | — | `0` to `1.96e-13` (vs R `GSVA`) |
| `pbmc3k` (50 sets; 500 graph genes) | `Scanpy` / `naive-py` (1t) | **3.55×–36.75×** (`VAM` `1.06×`) | — | `0` to `1.53e-13` (`VAM` dist `2.36e-11`, CDF `5.88e-15`) |
| `pbmc3k` `scTenifoldKnk` (320 genes) | Same-machine R `scTenifoldKnk` (1c / 8c) | **224.9× / 468.5×** | Sub-second (`0.56 / 0.25 s`) | `< 1e-15` WT / `< 1e-8` KO (fixed input) |
| `PBMC-10k` (11,537 × 5,154, 50 Hallmark) | Warmed `decoupler` / sparse R `AUCell`,`UCell` (1t) | **2.08×–2.86×** / **5.71×–7.89×** | `72.8 MiB` (3-method stream) | `0` (stream vs standalone) |
| `PBMC-10k` `CollecTRI` (188 TFs) | `pyVIPER` (avg / ord) / `decoupler` (1t) | **1.23×–1.65×** / **110.0×** | `68.6 MiB` (**27.4×** lower vs `pyVIPER`) | `8.88e-14` vs `pyVIPER` (avg) |
| `PBMC-68k` CSR (68,551 × 4,817, 4-method) | 4 separate chunked vs shared-sort (1t / 4t) | **2.68×** (1t) / **4.26×** (4t) | **-75%** sorts; sparse moments `< 30 MiB` ΔRSS | **`0.0`** (all 68,551 cells, 5 outputs) |
| `human_108k` `.h5ad` (108,717 × 21,648) | `backed='r'` + `memmap_dir` (4 rank / 2 moment) | `285.1 s` (1t) / `2.38–3.90 s` | **`1.71 GiB`** OS RSS (`53–66 MiB` moment ΔRSS) | **`0.0`** (512-cell slice vs in-memory) |
| `10x Visium` Lymph Node (4,035 × 19,813) | Single physical 6-NN graph (`Moran`+`Hotspot`+`VISION`) | `3.46 / 2.56 / 10.08 s` | 1 graph build, 4 reuses | `1.19e-15` to `4.33e-15` |

### 3.1 Single-method acceleration, numerical equivalence, and portability
On `pbmc3k` (2,700 × 2,000 HVGs, 50 sets), three-way decomposition separates language effects from algorithmic optimization: `scLazy` accelerates official R `Seurat` (`3.8×`), `GSVA` (`6.0×–7.1×`), and `AUCell` (`10.8×`), while outperforming same-language `naive-py` by `3.55×–22.76×` and `scanpy.tl.score_genes` by `36.75×` (up to `42.4×` at 500 sets; Supplementary Figs. S1–S4 and Table S2). Under exact per-gene null sampling, Gamma-calibrated `VAM` is dominated by random permutation loops (`1.06×`). Direct score comparisons against official R `GSVA 2.4.4` yield maximum absolute errors of `2.94 × 10^-15` (`ssGSEA`), `5.15 × 10^-14` (`z-score`), and `1.96 × 10^-13` (`PLAGE`, sign-aligned), with downstream clustering ARI $= 1.0000$.

On `scTenifoldKnk` (320 real `pbmc3k` genes), same-machine benchmarks against official R reach **224.9×** at 1 core (`125.83 s → 0.559 s`) and **468.5×** at 8 cores (`115.12 s → 0.246 s`), completing 640 genes in `0.428 s` while R exceeds 240 s (`scTenifoldNet`: `148.5×` at 320 genes; cross-method GRN sharing adds `1.48×–1.57×`; Supplementary Fig. S2). Fixed-input unit tests confirm `< 10^-15` WT-network error and `< 10^-8` KO agreement against R. Replicating on `paul15` [26] (2,730 × 2,000) reproduces all speed-ups (errors $\le 2.66 \times 10^{-14}$), and 14-machine cross-OS tests (Windows, macOS `arm64`/`x86_64`, Linux; 303 paired records) confirm consistent direction across platforms (Supplementary Figs. S4–S5).

### 3.2 Competitor breadth, 68k shared-sorting ablation, and 108k out-of-core streaming
On non-resampled `10x PBMC-10k` (11,537 × 5,154) with all 50 human MSigDB Hallmark pathways [27] (Fig. 2A), `scLazy` outperforms warmed `decoupler 2.1.4` [20] by **2.08×** on `AUCell` (`6.21 s → 2.99 s`) and **2.86×** on `z-score` (`1.53 s → 0.54 s` dense; `0.57 s` sparse), `pyucell 0.8.0` by `1.27×–1.29×`, native sparse R `AUCell` by **5.71×** (`17.06 s`), and native sparse R `UCell 2.16.0` [17] by **7.89×** (`23.57 s`). Notably, 3-method `Session.run_rank_family` (`6.06 s`, `72.8 MiB`) runs faster than warmed `decoupler` computing `AUCell` alone. Per-pathway across-cell Spearman concordance between R `UCell` and `pyucell` is `1.0000`, versus `0.318` against `AUCell` and `0.642` against `JASMINE`, highlighting that `UCell` is an alternative Mann–Whitney U estimator rather than a drop-in substitute. On 188 human `CollecTRI` [28] TFs (Fig. 2B), blocked `scLazy AreaPlan` (`3.02 s`, `68.6 MiB`) matches `pyVIPER` (`SciPy` average ties) to `8.88 × 10^-14` while running **1.23×** faster with **27.4×** less memory, and **110.0×** faster than `decoupler.mt.viper`.

On `10x PBMC-68k` [29] (`68,551 × 4,817` CSR, 50 Hallmark sets + 173 `CollecTRI` TFs; Fig. 2C), full `SharedRanks` (`1 float64 + 2 uint32`) would require `4.92 GiB` (`7.38 GiB` with dense `X`). Running `AUCell`, `ssGSEA`, `JASMINE`, and `VIPER/aREA` as four separate 256-cell chunked passes requires `274,204` cell sorts and **90.89 s** (`1,152.3 MiB` peak RSS). Unifying all four consumers in `Session.run_rank_family(..., area_plan=plan)` cuts cell sorts by **75%** (`68,551` sorts), reducing wall time to **33.92 s** (**2.68×** same-thread sharing gain; `1,093.8 MiB` RSS) and **21.35 s** at 4 threads (**4.26×**), with **`0.0` maximum absolute error** across all 68,551 cells for all five output matrices. Native sparse `gsva_zscore` (`0.84 s`, `27.6 MiB` ΔRSS) and `add_module_score` (`0.96 s`, `29.3 MiB` ΔRSS) finish in under 1 s without densification.

On a real CZ CELLxGENE [30] `108,717 × 21,648` `.h5ad` atlas (`28.87M` nonzeros, 50 Hallmark sets + 266 TFs; Fig. 2D), full dense `X` plus `SharedRanks` would require **52.6 GiB**. Opening in `backed='r'` takes `0.864 s`, and streaming all four rank methods with `memmap_dir` (`565.7 MiB` on disk) completes in **285.05 s** (1 thread) at **1,752.9 MiB (`1.71 GiB`)** peak OS RSS (`824.3 MiB` ΔRSS; `0.0` error verified on a 512-cell in-memory slice). Backed moment scoring takes **3.90 s** (`z-score`, `66.1 MiB` ΔRSS) and **2.38 s** (`AddModuleScore`, `53.1 MiB` ΔRSS).

![](../figures_v2/fig5_scale68k_and_competitors.png)

**Figure 2.** Large-scale competitor breadth, 68k shared-sorting ablation, and 108k out-of-core `.h5ad` streaming. **A.** Single-threaded `PBMC-10k` rank-scorer runtimes (warmed Python + native sparse R). **B.** `VIPER/aREA` on 188 `CollecTRI` TFs vs. `pyVIPER` and `decoupler`. **C.** Controlled 4-method shared-sorting ablation and sparse CSR moment scoring on `PBMC-68k` (68,551 cells). **D.** Independent-process `psutil` OS RSS and ΔRSS of `backed='r'` out-of-core streaming on `108,717 × 21,648` cells vs. theoretical full-dense memory (`52.6 GiB`).

### 3.3 Immunological and spatial transcriptomics applications
In a human PBMC NK-cell workflow (`pbmc3k_processed`, 2,638 × 4,627, 50 Hallmark sets; Supplementary Fig. S6), running 10 cross-family methods in one `Session` completed in **2.39 s**, consistently enriching canonical NK effector pathways (`ALLOGRAFT_REJECTION` mean AUROC `0.835`) and ranking cytotoxic markers (`NKG7` #6, `GZMB` #8, `PRF1` #25, `GNLY` #37) at the top of `Hotspot`/`Moran's I`. On 687 CZ CELLxGENE CD16+ CD56-dim NK cells, `scTenifoldKnk` virtual knockout of `CD226` finished in **0.43 s** (8 cores), identifying `CD226` (#1, $p_{\text{adj}} = 6.69 \times 10^{-99}$) and `JUN` (#2, $p_{\text{adj}} = 9.82 \times 10^{-5}$).

On `10x Visium V1_Human_Lymph_Node` spatial transcriptomics [31] (`4,035` spots × `19,813` genes; Supplementary Fig. S7), attaching one physical 6-NN Gaussian spatial graph enabled simultaneous all-gene `Moran's I` (`3.46 s`, `4,810` FDR $< 0.05$), `Hotspot` (`2.56 s`, `5,447` FDR $< 0.05$), and 50-Hallmark `VISION` (`10.08 s`, `50/50` significant vs. 100 coordinate permutations; errors `1.19 × 10^-15` to `4.33 × 10^-15`), sharply resolving germinal-center (`FDCSP` $I=0.694$, `CR2`, `CXCL13`), T-zone (`CCL21` $I=0.684$, `CCL19`), and plasma (`IGHG1` $I=0.715$, `JCHAIN`) microanatomy.

---

## 4. Conclusion

`scLazy` provides a unified, pip-installable, exact-equivalent CPU engine for multi-family single-cell and spatial analyses. By combining cross-method intermediate reuse with sparse evaluation and `backed='r'` out-of-core streaming, it preserves upstream statistical definitions unchanged while scaling >100,000-cell multi-method workflows to standard 16 GB workstations (`sample_chunk=128–256`, `n_jobs=2–4`). Its `Session` abstraction cleanly decouples workflow orchestration from compute kernels, supporting future GPU extensions without altering user code.

---

## Declarations

- **Conflict of interest:** None declared.
- **Funding:** National Natural Science Foundation of China (82371748, 82603424); Key Project of the Natural Science Basic Research Program of Shaanxi Province (2025SYS-SYSZD-091); State Key Laboratory of Holistic Integrative Management of Gastrointestinal Cancers (2025GTEP002).
- **Data availability:** All benchmarks use 100% public datasets (`pbmc3k`, `paul15`, `PBMC-10k`, `PBMC-68k`, CZ CELLxGENE `3b751975-34bb-409a-a9b7-98380f0450ea` and `03a99fe4-e8ce-47c6-b912-d088271cc319`, `10x Visium V1_Human_Lymph_Node`, MSigDB Hallmark, `CollecTRI`); reproduction scripts and raw JSON outputs are archived at https://github.com/E1-Exploer/Fast-algorithms.

---

## References

1. Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol*. 2018;19:15.
2. Stuart T, et al. Comprehensive integration of single-cell data. *Cell*. 2019;177:1888–1902.e21.
3. Amezquita RA, et al. Orchestrating single-cell analysis with Bioconductor. *Nat Methods*. 2020;17:137–145.
4. Lähnemann D, et al. Eleven grand challenges in single-cell data science. *Genome Biol*. 2020;21:31.
5. Hänzelmann S, Castelo R, Guinney J. GSVA: gene set variation analysis for microarray and RNA-seq data. *BMC Bioinformatics*. 2013;14:7.
6. Aibar S, et al. SCENIC: single-cell regulatory network inference and clustering. *Nat Methods*. 2017;14:1083–1086.
7. Foroutan M, et al. Single sample scoring of molecular phenotypes. *BMC Bioinformatics*. 2018;19:404.
8. Frost HR. Variance-adjusted Mahalanobis (VAM): a fast and accurate method for cell-specific gene set scoring. *Nucleic Acids Res*. 2020;48:e94.
9. Noureen N, Ye Z, Chen Y, Wang X, Zheng S. Signature-scoring methods developed for bulk samples are not adequate for cancer single-cell RNA sequencing data. *eLife*. 2022;11:e71994.
10. Alvarez MJ, et al. Functional characterization of somatic mutations in cancer using network-based inference of protein activity. *Nat Genet*. 2016;48:838–847.
11. DeTomaso D, et al. Functional interpretation of single cell similarity maps. *Nat Commun*. 2019;10:4376.
12. DeTomaso D, Yosef N. Hotspot identifies informative gene modules across modalities of single-cell genomics. *Cell Syst*. 2021;12:346–356.
13. Osorio D, Zhong Y, Li G, Huang JZ, Cai JJ. scTenifoldNet: a machine learning workflow for constructing and comparing transcriptome-wide gene regulatory networks from single-cell data. *Patterns*. 2020;1:100139.
14. Osorio D, et al. scTenifoldKnk: an efficient virtual knockout tool for gene function predictions via single-cell gene regulatory network perturbation. *Patterns*. 2022;3:100434.
15. Dicks S, et al. rapids-singlecell: GPU-accelerated single-cell analysis in the scverse ecosystem. *bioRxiv*. 2024.
16. Parks B, Greenleaf WJ. BPCells: memory-efficient single-cell analysis with bit-packed disk-backed streaming. *bioRxiv*. 2024.
17. Andreatta M, Carmona SJ. UCell: robust and scalable single-cell gene signature scoring. *Comput Struct Biotechnol J*. 2021;19:3796–3798.
18. Wang A, et al. pyVIPER: a fast and scalable Python package for functional enrichment analysis. *BMC Bioinformatics*. 2026;27:176.
19. Sung R, Woo S, Shin D, Kim J, Lee D. FastSCODE: an accelerated SCODE algorithm for inferring gene regulatory networks on manycore processors. *Bioinformatics*. 2025;41(12):btaf624.
20. Badia-i-Mompel P, et al. decoupleR: ensemble of computational methods to infer biological activities from omics data. *Bioinformatics Advances*. 2022;2:vbac016.
21. Harris CR, et al. Array programming with NumPy. *Nature*. 2020;585:357–362.
22. Virtanen P, et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nat Methods*. 2020;17:261–272.
23. Virshup I, et al. The scverse project provides a computational ecosystem for single-cell omics data analysis. *Nat Biotechnol*. 2023;41:604–606.
24. Lam SK, Pitrou A, Seibert S. Numba: a LLVM-based Python JIT compiler. *Proc 2nd Workshop LLVM Compiler Infrastruct HPC*. 2015:1–6.
25. Cliff AD, Ord JK. *Spatial Processes: Models & Applications*. London: Pion; 1981.
26. Paul F, et al. Transcriptional heterogeneity and lineage commitment in myeloid progenitors. *Cell*. 2015;163:1663–1677.
27. Liberzon A, et al. The Molecular Signatures Database (MSigDB) hallmark gene set collection. *Cell Syst*. 2015;1:417–425.
28. Müller-Dott S, et al. Expanding the coverage of regulons from high-confidence prior knowledge for accurate estimation of transcription factor activities. *Nucleic Acids Res*. 2023;51:10934–10949.
29. Zheng GXY, et al. Massively parallel digital transcriptional profiling of single cells. *Nat Commun*. 2017;8:14049.
30. CZI Single-Cell Biology Program, et al. CZ CELLxGENE Discover: a single-cell data platform for scalable exploration, analysis and modeling of aggregated data. *Nucleic Acids Res*. 2025;53(D1):D886–D900.
31. Ståhl PL, et al. Visualization and analysis of gene expression in tissue sections by spatial transcriptomics. *Science*. 2016;353:78–82.
