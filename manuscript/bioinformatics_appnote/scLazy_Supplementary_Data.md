# Supplementary Data for: scLazy: an exact-equivalent Python package for accelerating and sharing intermediate computations across single-cell scoring, graph, and network analyses

Yuen Zeng^1,2,#, Ruiyan Liu^1,#, Huijie Zhang^3,#, Ling Liu^4,#, Hongjie Xie^5, Zhangchi Feng^6,7, Yangyifei Luo^6, Yongli Hou^1,* and Lihua Chen^1,2,*

^1 Department of Immunology, School of Basic Medical Sciences, Air Force Medical University, Xi'an, China  
^2 State Key Laboratory of Holistic Integrative Management of Gastrointestinal Cancers, The Fourth Military Medical University, Xi'an, China  
^3 Department of Cell Biology, Air Force Medical University, Xi'an, China  
^4 Department of Plastic Surgery, Xijing Hospital, Fourth Military Medical University, 127 Changle West Road, Xi'an, 710032, China  
^5 WSE Laboratory, Beihang University, Beijing, China  
^6 SpeedAI  
^7 Beihang University, Beijing, China  

---

## Supplementary Methods

### Benchmarking protocols and software environment
- **Protocol 1 (strict single-threaded parity)**: All BLAS, OpenMP, Numba, and PyTorch thread pools are pinned to 1 (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `NUMBA_NUM_THREADS=1`, `torch.set_num_threads(1)`). Every Python kernel—including `decoupler` and `scLazy`—is warmed up before timing to exclude cold JIT compilation, and runtimes report the median of 3 timed repeats (1 repeat for slow reference baselines exceeding 10 s). Python working-array allocations are tracked via `tracemalloc`, while large-scale 68k/108k ablation and out-of-core runs record pure wall-clock time and independent child-process OS peak RSS / ΔRSS via `psutil` without `tracemalloc` instrumentation overhead. Primary benchmarks ran on a 14-core / 20-thread Intel x86_64 host with 31.8 GB RAM (Windows x86_64) using `Python 3.10.11` (`NumPy 2.1.3`, `SciPy 1.15.3`, `Numba 0.65.1`, `AnnData 0.11.4`, `Scanpy 1.11.5`, `decoupler 2.1.4`, `pyucell 0.8.0`, `viper-in-python 2.1.2`) and `R 4.6.0` (`GSVA 2.4.4`, `AUCell 1.32.0`, `UCell 2.16.0`, `Seurat 5.5.1`, `scTenifoldKnk 1.1`, `scTenifoldNet 1.4`).
- **Protocol 2 (multi-core deployment and cross-platform portability)**: Same-machine matched-core scaling tests (`nCores=8` vs. `n_jobs=8` for `scTenifoldKnk`; 1–8 threads for streaming) and 14-machine out-of-the-box portability checks (`benchmarks/cross_machine_kit/`, Additional file `ed_table4_cross_machine.xlsx`). On Apple Silicon (`arm64` macOS), inner BLAS threads are capped (`VECLIB_MAXIMUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`) when outer Python workers span all logical cores to prevent BLAS oversubscription.
- **Deployment guidelines**: On 8–16 GB laptops with >20,000 genes, `sample_chunk=128–256` and `n_jobs=1–2` prevent concurrent chunk buffers from inflating OS working sets; on 32+ GB workstations, `sample_chunk=256–512` and `n_jobs=2–4` reach the memory-bandwidth optimum.

---

## Supplementary Tables

**Supplementary Table S1. Core 14 algorithms in `scLazy`, their shared intermediates, and exact-equivalent optimization classes.**

| Family | Algorithm | Shared intermediate(s) reused | Key exact-equivalent optimizations |
|---|---|---|---|
| **A. Moments** | `AddModuleScore` | Gene means | Vectorized bin assignment, sparse CSR matmul, batched control subtraction |
| | `GSVA z-score` | Gene means, variances, z-scaled matrix | Single standardization + sparse membership matmul (dense & sparse CSR/backed) |
| | `GSVA PLAGE` | Gene means, variances, z-scaled matrix | Single standardization + compact per-set SVD |
| | `VAM` (complete) | Gene means, sample variances | Blocked squared-expression sparse matmul + cached per-gene squares for Gamma null |
| **B. Rankings** | `AUCell` | Shared expression sort (0-based random ties) | Linear cursor tie resolution + Numba/NumPy actual-length member reduction |
| | `GSVA ssGSEA` | Shared expression sort (average ranks + positions) | Single sort + blocked weighted empirical CDF + two-pass `float64` global `ptp` |
| | `singscore` | Cached min-tie ranks | Width-grouped batched scoring across signatures |
| | `VIPER / aREA` | Shared expression sort (average ranks) | Sparse regulon matmul + blocked streaming inside `run_rank_family` |
| | `JASMINE` | Shared expression sort ($O(1)$ zero-shift) | $r_{\text{exp}} = r_{\text{full}} - Z_c$ (automatic positive-only fallback on negative chunks) + sparse contingency matmul |
| **C. Graph & GRN** | `VISION` Geary's C | `SharedCellGraph` ($W$, degrees, $S_0$) | Blocked quadratic form without $O(\text{edges} \times \text{sets})$ intermediates |
| | `Hotspot` | `SharedCellGraph` ($W, S_0, S_1$) + gene moments | Precomputed analytical variance $S_1$ + batched $W Z_{\text{block}}$ |
| | `Moran's I` | `SharedCellGraph` ($W, S_0, S_1, S_2$) + gene means | Precomputed Cliff–Ord invariants + blocked $W \tilde{X}_{\text{block}}$ |
| | `scTenifoldNet` | Shared `pcnet` GRN & CP-denoised tensor | Secular-equation eigenvalue updates + sparse internal priors + batched manifold alignment |
| | `scTenifoldKnk` | Shared WT `pcnet` GRN & CP-denoised tensor | Batched virtual knockout (`sc_tenifold_knk_many`) reusing one WT network across target genes |

**Supplementary Table S2. Single-method single-threaded performance and exactness on public `pbmc3k` (2,700 cells × 2,000 HVGs, 50 sets; 500 features for graph kernels).**

| Method | Official R (s) | Python baseline (s) | scLazy (s) | Speed-up vs Python base | Speed-up vs R | Max abs. error |
|---|---:|---:|---:|---:|---:|---:|
| `AddModuleScore` | 0.460 (`Seurat`) | 4.426 (`scanpy.tl.score_genes`) | **0.120** | **36.75×** | **3.8×** | — (`0.0` given identical controls) |
| `singscore` | — | 7.824 (`naive-py`) | **0.344** | **22.76×** | — | `0.00e+00` |
| `JASMINE` | — | 1.789 (`naive-py`) | **0.240** | **7.44×** | — | `2.22e-16` |
| `AUCell` | 2.550 (`AUCell`) | 1.680 (`naive-py`) | **0.237** | **7.10×** | **10.8×** | `0.00e+00` |
| `GSVA ssGSEA` | 4.380 (`GSVA`) | — | **0.619** | — | **7.1×** | `2.94e-15` (vs R) |
| `GSVA PLAGE` | 0.780 (`GSVA`) | 0.260 (`naive-py`) | **0.131** | **1.99×** | **6.0×** | `1.96e-13` (vs R) |
| `GSVA z-score` | 0.360 (`GSVA`) | 0.074 (`naive-py`) | **0.052** | **1.42×** | **6.9×** | `5.15e-14` (vs R) |
| `Moran's I` | — | 0.099 (`naive-py`) | **0.027** | **3.71×** | — | `4.21e-14` |
| `VISION Geary's C` | — | 0.199 (`naive-py`) | **0.054** | **3.69×** | — | `7.33e-15` |
| `Hotspot` | — | 0.119 (`naive-py`) | **0.034** | **3.55×** | — | `4.61e-14` |
| `VAM` (full Gamma) | — | 0.305 (`naive-py`) | **0.287** | **1.06×** | — | `7.66e-15` (dist `2.36e-11`, CDF `5.88e-15`) |

**Supplementary Table S3. Cross-method sharing scaling ladder (1,000–20,000 cells tiled from `pbmc3k`, 2,000 HVGs, 50 gene sets, Protocol 1).**

| Cells | Family B Independent Time / Peak Mem | Family B Cached Time / Peak Mem | Family B Streaming Time / Peak Mem | Streaming Speed-up & Mem Change | Family A Indep → Stream Time (Speed-up) |
|---:|---:|---:|---:|---:|---:|
| 1,000 | 0.40 s / 53 MiB | 0.21 s / 83 MiB | **0.18 s / 23 MiB** | **2.18×**, **-57.3%** mem | 0.28 s → 0.24 s (**1.15×**) |
| 2,700 | 1.09 s / 144 MiB | 0.51 s / 224 MiB | **0.53 s / 25 MiB** | **2.04×**, **-82.4%** mem | 0.61 s → 0.50 s (**1.22×**) |
| 5,000 | 2.45 s / 267 MiB | 0.99 s / 415 MiB | **0.96 s / 29 MiB** | **2.55×**, **-89.2%** mem | 1.02 s → 0.89 s (**1.14×**) |
| 10,000 | 4.95 s / 534 MiB | 2.18 s / 830 MiB | **1.94 s / 37 MiB** | **2.55×**, **-93.2%** mem | 1.99 s → 1.67 s (**1.19×**) |
| 20,000 | 9.97 s / 1,068 MiB | 4.02 s / 1,660 MiB | **3.87 s / 61 MiB** | **2.57×**, **-94.3%** mem | 3.98 s → 3.30 s (**1.21×**) |

**Supplementary Table S4. Feature comparison of `scLazy` (`v1.1.0`) against representative single-cell frameworks (`decoupler 2.1.4`, `pyVIPER 2.1.2`, `UCell 2.16.0` / `pyucell 0.8.0`).**

| Framework | Pure CPU (no GPU) | Exact-equivalent to original estimators | Multi-family scope | Cross-method intermediate reuse | Streaming / out-of-core RAM control | Native `AnnData` input |
|---|---|---|---|---|---|---|
| **`scLazy`** | **Yes** | **Yes** ($\le 1.96 \times 10^{-13}$) | **Yes** (14 algorithms, 3 families + Visium) | **Yes** (`Session`) | **Yes** (streaming + `backed='r'` OOC) | **Yes** |
| `decoupleR` | Yes (optional GPU) | Mixed (varies by method) | Partial (activity/scoring only) | No (per-call prep) | No | Yes |
| `pyVIPER` | Yes (optional GPU) | Yes (VIPER family) | No (VIPER/metaVIPER only) | No | Partial (cell chunks) | Yes |
| `scGSVA` | Yes (R/C++) | Yes (GSVA family) | No (gene-set scoring only) | No | Partial (chunked parallel) | No (R/Seurat) |
| `UCell` | Yes (R/Bioc) | No (alternative Mann–Whitney U) | No (signature scoring only) | No | Yes (chunked ranks) | No (R/Seurat) |
| `rapids-singlecell` | No (NVIDIA CUDA) | Approximate/GPU float | Partial (Scanpy workflow) | No | No (GPU VRAM bound) | Yes |
| `BPCells` | Yes (R/C++) | Yes (storage/linear ops) | Infrastructure layer | No | Yes (disk bitpacking) | Partial (via Seurat v5) |

---

## Supplementary Figures

![](../figures_v2/fig2_single_method_decomposition.png)

**Supplementary Figure S1.** Single-method single-threaded benchmarks on `pbmc3k`. **A.** Same-language speed-up of `scLazy` over faithful `naive-py` baselines and `scanpy.tl.score_genes`. **B.** Three-way decomposition separating R-to-Python language effects from algorithmic optimization.

![](../figures_v2/fig3_equivalence_and_tenifold.png)

**Supplementary Figure S2.** Numerical exactness and same-machine `scTenifold` GRN acceleration. **A.** Maximum absolute error of `scLazy` outputs against reference formulas across 10 benchmarked kernels. **B.** Same-machine, same-thread runtime ladder comparing official R `scTenifoldKnk`/`scTenifoldNet` against pure-CPU `scLazy` (`pcnet_backend="secular"`) on real `pbmc3k` slices (`224.9×` at 1 core and `468.5×` at 8 cores at 320 genes; R exceeds 240 s at 640 genes while `scLazy` finishes in 0.43 s). **C.** Additional cross-method speed-up (`1.48×–1.57×`) from sharing `pcnet`/CP-tensor construction across `scTenifoldNet` and three `scTenifoldKnk` knockouts.

![](../figures_v2/fig4_streaming_sharing_scale.png)

**Supplementary Figure S3.** Scaling of cross-method rank sharing (`AUCell + ssGSEA + JASMINE`) from 1,000 to 20,000 cells. **A.** Median runtime comparing independent calls, in-memory `Session` caching, and blocked streaming. **B.** Peak traced memory showing that blocked streaming resolves the caching memory overhead, cutting peak memory by 94.3% at 20,000 cells.

![](../figures_v2/figS1_extended_benchmarks.png)

**Supplementary Figure S4.** Extended public validation. **A.** Cross-dataset consistency between `pbmc3k` and `paul15` (mouse hematopoiesis, 2,730 × 2,000). **B.** Speed-up growth across 10–500 gene sets. **C.** Multi-thread scaling from 1 to 8 threads on 10,000 cells.

![](../figures/fig10_cross_machine.png)

**Supplementary Figure S5.** Cross-platform portability across 14 hardware configurations (large tier; 4 core `scLazy` modules plus 6 standalone companion kernels, 303 paired records). **A.** Speed-up direction consistency across machines and operating systems. **B.** Relative Fast runtime per machine normalized to the fastest configuration on each multi-machine algorithm.

![](../figures_v2/fig6_nk_case_study_and_decoupler.png)

**Supplementary Figure S6.** Real-world `PBMC-10k` + MSigDB Hallmark validation and NK-cell biological case study. **A.** Single-threaded runtime against warmed `decoupler` v2.1.4 and `scanpy.tl.score_genes` on 11,537 real PBMC cells and 50 Hallmark pathways. **B.** Mean AUCell Z-score heatmap of top NK-enriched Hallmark pathways across eight immune lineages. **C.** Shared-graph `Hotspot` $C$ versus Cliff–Ord `Moran's I` across all 4,627 genes highlighting NK cytotoxic markers. **D.** Virtual knockout of `CD226` (`DNAM-1`) in 687 CZ CELLxGENE CD16+ CD56-dim NK cells (`0.43 s`, 8 cores; `***` indicates FDR $< 10^{-3}$).

![](../figures_v2/figS3_visium_spatial_lymph_node.png)

**Supplementary Figure S7.** Spatial transcriptomics single-graph sharing on `10x Visium V1_Human_Lymph_Node` (`4,035` spots × `19,813` genes). **A–B.** Complementary spatial expression maps of germinal-center marker `FDCSP` and T-cell zone chemokine `CCL21`. **C.** Spatial `Moran's I` and `Hotspot Z` for 12 canonical lymph-node markers versus within-slice coordinate permutation null 99th percentile (`0.024`). **D.** Top 10 spatially consistent MSigDB Hallmark pathways via `VISION` (`50/50` significant vs. permutation null `q99 = 0.021`).
