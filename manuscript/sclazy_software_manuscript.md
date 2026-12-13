# scLazy: an exact-equivalent Python package for accelerating and sharing intermediate computations across single-cell scoring, graph, and network analyses

Yuen Zeng^1,2,#, Ruiyan Liu^1,#, Huijie Zhang^3,#, Hongjie Xie^4, Zhangchi Feng^5,6, Yangyifei Luo^5, Yongli Hou^1,* and Lihua Chen^1,2,*

^1 Department of Immunology, School of Basic Medical Sciences, Air Force Medical University, Xi'an, China  
^2 State Key Laboratory of Holistic Integrative Management of Gastrointestinal Cancers, The Fourth Military Medical University, Xi'an, China  
^3 Department of Cell Biology, Air Force Medical University, Xi'an, China  
^4 WSE Laboratory, Beihang University, Beijing, China  
^5 SpeedAI  
^6 Beihang University, Beijing, China  

^# These authors contributed equally.  
^* Corresponding authors: Yongli Hou (hylyt222qb@fmmu.edu.cn); Lihua Chen (chenlh@fmmu.edu.cn).

---

## Abstract

**Motivation:** Single-cell workflows routinely chain gene-set scoring, manifold autocorrelation, and gene regulatory network (GRN) analyses on one matrix. Because tools run independently, identical moments, rankings, graphs, and network priors are recomputed per method while unread arrays are materialized in full.

**Results:** We present **scLazy**, a pure-CPU, `AnnData`-compatible Python package accelerating 14 single-cell algorithms across three shared-intermediate families while preserving published estimators (`0` to `1.96 × 10^-13` max error vs. R `GSVA` and reference kernels; `VAM` distance `2.36 × 10^-11`, CDF `5.88 × 10^-15`; ARI $= 1.0000$). Via `Session`, scLazy shares moments (`AddModuleScore`, `GSVA z-score/PLAGE`, `VAM`), rankings (`AUCell`, `ssGSEA`, `singscore`, `VIPER/aREA`, `JASMINE`), and graphs/GRNs (`VISION`, `Hotspot`, `Moran's I`, `scTenifoldNet/Knk`). Across `pbmc3k`, `paul15`, `PBMC-10k`, `PBMC-68k`, a 108,717-cell `.h5ad` atlas, and `10x Visium` lymph node data, scLazy runs `3.8×–10.8×` faster than official R (`5.7×–7.9×` vs. sparse R `AUCell`/`UCell`), `2.1×–2.9×` vs. warmed `decoupler` (`110×` on `CollecTRI VIPER`), and `224.9×–468.5×` vs. same-machine R `scTenifoldKnk`. On `PBMC-68k`, four-method shared sorting cuts sorts by 75% (`2.68×` 1-thread, `4.26×` 4-thread; `0.0` error); `backed='r'` streaming processes 108,717 × 21,648 cells in `1.71 GiB` peak OS RSS (`53–66 MiB` moment ΔRSS).

**Availability and implementation:** `pip install sclazy` (https://pypi.org/project/sclazy/); https://github.com/E1-Exploer/Fast-algorithms; Zenodo (`DOI: 10.5281/zenodo.24834628`, MIT).

**Keywords:** scLazy; single-cell RNA-seq; exact-equivalent acceleration; intermediate-result sharing; AnnData

---

## 1. Background

Single-cell RNA sequencing (scRNA-seq) studies routinely evaluate multiple complementary downstream methods on the same expression matrix to cross-validate pathway activity, regulator enrichment, manifold consistency, and gene-network perturbation [1–4]. Rather than relying on a single score—which can be sensitive to gene-set size, dropout rate, or normalization choices—typical analyses combine rank-based signature scorers (`AUCell`, `GSVA ssGSEA`, `singscore`, `JASMINE`), moment-based scorers (`Seurat AddModuleScore`, `GSVA z-score/PLAGE`, `VAM`), graph-based autocorrelation tests (`VISION`, `Hotspot`, `Moran's I`), and tensor-network comparisons (`scTenifoldNet`, `scTenifoldKnk`) [5–14]. Running these tools jointly across dozens of pathways and thousands of cells is increasingly standard in immunology, oncology, and developmental atlases, yet remains slow and memory-intensive on everyday CPU workstations.

Because these algorithms were published as independent R or Python packages, two sources of computational waste dominate multi-method workflows: (1) **redundant preparation**, where the exact same gene means/variances, cell expression rankings, sparse KNN graphs, or denoised networks are recomputed once per gene set or once per method; and (2) **unnecessary materialization**, where full dense intermediate matrices are allocated even though the target formula only reads a low-dimensional summary (such as a count, sum, or quadratic form). In practice, sorting a dense cell × gene matrix once per rank-based method or rebuilding a denoised gene regulatory network once per knockout gene quickly becomes the dominant bottleneck, even when the downstream arithmetic itself is lightweight.

Current efforts to mitigate these bottlenecks follow three main directions: GPU acceleration (e.g., `rapids-singlecell` [16]) or disk-backed compression (`BPCells` [17]), fast approximate or alternative estimators (e.g., `UCell` [19], `FastCCC` [20]), and single-method vectorized ports (e.g., `pyVIPER` [21], `FastSCODE` [22], `Presto` [24], `scGSVA` [25]). While each addresses a valuable niche, none simultaneously satisfies three requirements common in translational and academic workflows: pure-CPU portability without NVIDIA CUDA dependencies, exact mathematical equivalence to published estimators so statistical properties and peer-review comparability remain unchanged, and cross-method sharing of intermediate preparations across heterogeneous families. Even unified wrapper suites such as `decoupleR` [18] execute each scoring method independently without sharing sorted ranks, standardized moments, or sparse cell graphs across calls.

Here, we present **scLazy**, a unified pure-CPU Python package operating at a complementary systems layer to single-method ports such as `pyVIPER`: building on batched linear algebra, cache-blocked streaming, and common-subexpression elimination [26–28], `scLazy` introduces **cross-method intermediate reuse**—evaluating only the summaries a formula reads, and computing each shared intermediate once across 14 established algorithms. Every implementation is verified for exact numerical equivalence against its published mathematical definition (including analytical Cliff–Ord variance for Moran's I [29]), preserving method-specific tie-breaking, control sampling, and normalization conventions.

---

## 2. Implementation

### 2.1 Unified `scLazy` package and `Session` architecture
scLazy is distributed as a standard installable Python package (`pyproject.toml`, `pip install -e .`) requiring only `NumPy` [30] and `SciPy` [31] (with optional `AnnData` [32] and `Numba` [33] acceleration). The primary user interface is `sclazy.Session(data, layer=None)`, which binds to a fixed cell × gene expression matrix or `AnnData` object (Fig. 1).

`Session` lazily constructs and tracks three compatible intermediate representations, accompanied by transparent work counters (`session.stats`) that verify reuse:
1. **Shared Gene Moments (Family A)**: Computes per-gene means and sample variances ($n-1$ denominator) once directly on the cells × genes matrix. Full standardized expression is materialized **only** when a consumer (`GSVA z-score` or `PLAGE`) explicitly reads it, and is immediately released in streaming mode (`Session.run_moment_family`) once those consumers finish.
2. **Shared Expression Rankings (Family B)**: Performs a single stable descending sort per cell block and derives exact method-specific rank conventions in $O(G)$ linear passes without re-sorting: randomized 0-based tie ranks (`AUCell`), ascending average ranks (`VIPER/aREA`, `ssGSEA`), and expressed-only ranks (`JASMINE`). Crucially, for any nonnegative expression matrix (such as raw counts or log-normalized scRNA-seq expression), zero entries are strictly smaller than all expressed ($x_{gc} > 0$) entries; thus JASMINE's expressed-only average rank is recovered in $O(1)$ time as $r_{\text{exp}}(g, c) = r_{\text{full}}(g, c) - Z_c$, where $Z_c$ is the per-cell zero count (matrices containing negative values automatically bypass the zero-shift shortcut).
3. **Shared Cell-Neighborhood Graph & Network Priors (Family C)**: `SharedCellGraph` builds the CSR sparse weight matrix $W$ once and precomputes row/column degrees and Cliff–Ord graph invariants ($S_0 = \sum w_{ij}$, $S_1 = \frac{1}{2}\sum(w_{ij}+w_{ji})^2$, $S_2 = \sum (w_{i\cdot}+w_{\cdot i})^2$). `VISION` Geary's C, `Hotspot` normal-model local autocorrelation, and Cliff–Ord `Moran's I` all evaluate batched sparse matrix–matrix products ($W X_{\text{block}}$) over this single prepared graph while also reusing Family A gene means and variances. For GRN analyses, `scTenifoldNet` and `scTenifoldKnk` share CPM normalization, principal-component regression network construction (`pcnet`), and CP tensor denoising before diverging into manifold alignment and virtual knockout.

**Listing 1. End-to-end `AnnData` multi-family workflow with verified intermediate reuse.**
```python
import sclazy

sess = sclazy.Session(adata)  # in-memory AnnData, sparse CSR, or backed='r' .h5ad
sess.set_graph(indices=knn_idx, distances=knn_dist)  # or sparse_matrix=W_spatial (Visium)

# Family B: blocked streaming shares one sort across AUCell, ssGSEA, JASMINE, and VIPER/aREA
rank_scores = sess.run_rank_family(
    gene_sets, area_plan=plan, sample_chunk=256, n_jobs=4, memmap_dir="scores_tmp"
)

# Family A & C: reuse shared gene moments and prepared CSR cell/spatial graph
z_scores = sess.gsva_zscore(gene_sets)
hs_res = sess.hotspot()
mi_res = sess.morans_i()
print(sess.stats)  # transparent compute vs. reuse counters
```

![](figures/fig1_workflow.png)

**Figure 1.** Overall architecture of `scLazy`: shared intermediate representations across three method families and the four exact-equivalent evaluation principles (batched evaluation, summary retention, blocked streaming, and intermediate reuse).

### 2.2 Supported algorithms and exact-equivalence scope
Table 1 summarizes the 14 core algorithms integrated in `scLazy` across three shared-intermediate families, together with their reused intermediates and exact evaluation operators (`cisTarget` motif enrichment [15] is maintained separately in the repository as an optional companion module and is excluded from the core `Session` benchmark counts).

**Table 1. Core algorithms in `scLazy`, their shared intermediates, and optimization classes.**

| Family | Algorithm | Shared intermediate(s) reused | Key exact-equivalent optimizations |
|---|---|---|---|
| **A. Moments** | `AddModuleScore` | Gene means | Vectorized bin assignment and batched control-set subtraction |
| | `GSVA z-score` | Gene means, variances, z-scaled matrix | Single standardization + sparse membership matmul |
| | `GSVA PLAGE` | Gene means, variances, z-scaled matrix | Single standardization + compact per-set SVD |
| | `VAM` (complete) | Gene means, sample variances | Blocked squared-expression sparse matmul + cached per-gene squares for Gamma null calibration |
| **B. Rankings** | `AUCell` | Shared expression sort (0-based random ties) | Linear cursor tie resolution + Numba/NumPy actual-length member reduction |
| | `GSVA ssGSEA` | Shared expression sort (average ranks + positions) | Single sort + blocked weighted empirical CDF accumulation |
| | `singscore` | Cached min-tie ranks | Width-grouped batched scoring across signatures |
| | `VIPER / aREA` | Shared expression sort (average ranks) | Sparse regulon matrix multiplication + blocked cell evaluation |
| | `JASMINE` (new) | Shared expression sort ($O(1)$ zero-shift) | $r_{\text{exp}} = r_{\text{full}} - Z_c$ + batched sparse contingency matmul |
| **C. Graph & GRN** | `VISION` Geary's C | `SharedCellGraph` ($W$, degrees, $S_0$) | Blocked quadratic form without $O(\text{edges} \times \text{sets})$ intermediates |
| | `Hotspot` (new) | `SharedCellGraph` ($W, S_0, S_1$) + gene moments | Precomputed analytical variance $S_1$ + batched $W Z_{\text{block}}$ |
| | `Moran's I` (new) | `SharedCellGraph` ($W, S_0, S_1, S_2$) + gene means | Precomputed Cliff–Ord invariants + blocked $W \tilde{X}_{\text{block}}$ |
| | `scTenifoldNet` | Shared `pcnet` GRN & CP-denoised tensor | Secular-equation eigenvalue updates + sparse internal priors + batched manifold alignment |
| | `scTenifoldKnk` | Shared WT `pcnet` GRN & CP-denoised tensor | Batched virtual knockout (`sc_tenifold_knk_many`) reusing one WT network across target genes |

### 2.3 Streaming mode, sparse/backed execution, and interactive caching
Interactive `Session` calls cache intermediates in memory so subsequent exploratory queries run immediately. For large cohorts where memory is constrained, `Session.run_rank_family()` executes in **blocked streaming mode**: each cell chunk (default 256 cells) is sorted once, consumed immediately by `AUCell`, `ssGSEA`, `JASMINE`, and optionally `VIPER/aREA` (`area_plan`), and discarded before the next chunk is processed, bounding temporary rank memory to $O(G \times \text{chunk})$ rather than $O(G \times N)$. Cross-cell global normalizations (`ssGSEA` global range `ptp` and `JASMINE` per-set `min–max` scaling) are accumulated in `float64` across all chunks and applied in a second linear pass, preserving exact algebraic equivalence with full in-memory evaluation. `Session` natively accepts sparse CSR/CSC matrices and disk-backed `AnnData(..., backed='r')` objects without full densification—routing `AddModuleScore` and `GSVA z-score` through sparse/chunked matrix multiplications and supporting disk-backed `memmap_dir` score outputs for out-of-core streaming.

### 2.4 Benchmarking protocols and software environment
To separate algorithmic improvements from thread-count or language effects, all experiments follow two explicitly defined protocols:
- **Protocol 1 (strict single-threaded parity; Sections 3.1–3.4 and 3.6–3.8)**: All BLAS, OpenMP, Numba, and PyTorch thread pools are pinned to 1 (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `NUMBA_NUM_THREADS=1`, `torch.set_num_threads(1)`). Every Python kernel—including `decoupler` and `scLazy`—is explicitly warmed up before timing to exclude cold JIT compilation, and runtimes report the median of 3 timed repeats (1 repeat for slow reference baselines exceeding 10 s). Python working-array allocations are tracked via `tracemalloc`, while large-scale 68k/108k ablation and out-of-core runs additionally record independent child-process OS peak RSS and execution ΔRSS via `psutil` without `tracemalloc` instrumentation overhead. Primary benchmarks ran on a 14-core / 20-thread Intel x86_64 host with 31.8 GB RAM (Windows x86_64) using `Python 3.10.11` (`NumPy 2.1.3`, `SciPy 1.15.3`, `Numba 0.65.1`, `AnnData 0.11.4`, `Scanpy 1.11.5`, `decoupler 2.1.4`, `pyucell 0.8.0`, `viper-in-python 2.1.2`) and `R 4.6.0` (`GSVA 2.4.4`, `AUCell 1.32.0`, `UCell 2.16.0`, `Seurat 5.5.1`, `scTenifoldKnk 1.1`, `scTenifoldNet 1.4`).
- **Protocol 2 (multi-core deployment and cross-platform portability; Sections 3.2, 3.4, 3.5, and 3.6)**: Same-machine matched-core scaling tests (`nCores=8` vs. `n_jobs=8` for `scTenifoldKnk`; 1–8 threads for streaming) and 14-machine out-of-the-box portability checks (`benchmarks/cross_machine_kit/`). On Apple Silicon (`arm64` macOS), inner BLAS threads are capped (`VECLIB_MAXIMUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`) when outer Python workers use all logical cores to prevent BLAS thread oversubscription.

---

## 3. Results

### 3.1 Single-method acceleration: isolating algorithmic gains from language differences
To decompose R-versus-Python language effects from algorithmic optimization, we benchmarked `scLazy` under **Protocol 1** on the public 10x Genomics `pbmc3k` dataset (2,700 cells × 2,000 highly variable genes, 50 gene sets of 15–80 genes, fixed 20-NN cell graph) against three reference tiers: (i) **official R packages** (`GSVA`, `AUCell`, `Seurat::AddModuleScore`), (ii) **faithful same-language Python implementations (`naive-py`)** matching published per-set/per-cell loops, and (iii) **modern Python community baseline** (`scanpy.tl.score_genes`) (Fig. 2 and Table 2; `VIPER/aREA` equivalence is verified separately against R `viper` in `VIPER-Fast/tests`, and `scTenifoldNet`/`scTenifoldKnk` are benchmarked in Section 3.2).

**Table 2. Single-method single-threaded performance and exactness on public `pbmc3k` (2,700 cells × 2,000 HVGs, 50 sets; 500 features for graph kernels).**

| Method | Official R (s) | Python baseline (s) | scLazy (s) | Speed-up vs Python base | Speed-up vs R | Max abs. error |
|---|---:|---:|---:|---:|---:|---:|
| `AddModuleScore` | 0.460 (`Seurat`) | 4.426 (`scanpy.tl.score_genes`) | **0.120** | **36.75×** | **3.8×** | — |
| `singscore` | — | 7.824 (`naive-py`) | **0.344** | **22.76×** | — | `0.00e+00` |
| `JASMINE` (new) | — | 1.789 (`naive-py`) | **0.240** | **7.44×** | — | `2.22e-16` |
| `AUCell` | 2.550 (`AUCell`) | 1.680 (`naive-py`) | **0.237** | **7.10×** | **10.8×** | `0.00e+00` |
| `GSVA ssGSEA` | 4.380 (`GSVA`) | — | **0.619** | — | **7.1×** | `2.94e-15` (vs R) |
| `GSVA PLAGE` | 0.780 (`GSVA`) | 0.260 (`naive-py`) | **0.131** | **1.99×** | **6.0×** | `1.96e-13` (vs R) |
| `GSVA z-score` | 0.360 (`GSVA`) | 0.074 (`naive-py`) | **0.052** | **1.42×** | **6.9×** | `5.15e-14` (vs R) |
| `Moran's I` (new) | — | 0.099 (`naive-py`) | **0.027** | **3.71×** | — | `4.21e-14` |
| `VISION Geary's C` | — | 0.199 (`naive-py`) | **0.054** | **3.69×** | — | `7.33e-15` |
| `Hotspot` (new) | — | 0.119 (`naive-py`) | **0.034** | **3.55×** | — | `4.61e-14` |
| `VAM` (full Gamma) | — | 0.305 (`naive-py`) | **0.287** | **1.06×** | — | `7.66e-15` |

*Table 2 note:* `—` in Official R or Python baseline columns denotes kernels compared directly against their faithful same-language Python formula (`naive-py`) or official R package (`GSVA ssGSEA`). `AddModuleScore` cross-package max error is marked `—` because `Seurat` and `Scanpy` use distinct RNG streams for random control-gene sampling; given identical `control_indices`, `scLazy` matches the exact formula to `0.0` (`< 10^-14` across dense and sparse CSR tests in `AddModuleScore-Fast/tests`, `tests/test_session.py`, and Section 3.6).

The three-way decomposition (Fig. 2B) clarifies both components of the speed-up. For `AUCell`, moving from R (`2.550 s`) to `naive-py` (`1.680 s`) accounts for a 1.52× factor, while scLazy's algorithmic batching contributes an additional **7.10×** (total **10.8×** vs R). For `AddModuleScore`, scLazy (`0.120 s`) outperforms both official R `Seurat` (`0.460 s`, **3.8×**) and `scanpy.tl.score_genes` (`4.426 s`, **36.75×**). Under exact per-gene null sampling, Gamma-calibrated `VAM` is dominated by random permutation loops rather than repeated matrix preparation, bounding same-language acceleration at **1.06×**.

![](figures_v2/fig2_single_method_decomposition.png)

**Figure 2.** Single-method single-threaded benchmarks on `pbmc3k`. **A.** Same-language speed-up of `scLazy` over faithful `naive-py` baselines and `scanpy.tl.score_genes`. **B.** Three-way decomposition separating R-to-Python language effects from algorithmic optimization.

### 3.2 Exact numerical equivalence and order-of-magnitude `scTenifold` GRN acceleration
Across all evaluated scoring, graph, and Gamma-calibrated VAM kernels, `scLazy` matches both reference Python formulas and direct outputs exported from official R `GSVA 2.4.4` (`benchmarks/reproduce_rigor_fixes.py`) to machine precision: maximum absolute errors range from exact `0` (`AUCell`, `singscore`) to `2.94 × 10^-15` (`GSVA ssGSEA` vs. R), `5.15 × 10^-14` (`GSVA z-score` vs. R), and `1.96 × 10^-13` (`GSVA PLAGE` vs. R after SVD sign alignment; `1.53 × 10^-13` vs. Python reference), well below the prespecified `10^-12` tolerance (Fig. 3A and Table 2). Under identical fixed permutation matrices (`null_permutations`), Gamma-calibrated `VAM` matches exact squared Mahalanobis distances to `2.36 × 10^-11` and Gamma CDF / p-values to `5.88 × 10^-15` (`Session` moment reuse error `2.77 × 10^-14`). Constant-feature edge cases (where floating-point mean subtraction would otherwise yield spurious non-zero variance) and integer sparse matrices (`int32` CSR) are explicitly guarded and verified in `tests/`.

The largest absolute gains occur in tensor-based GRN perturbation (`scTenifoldNet` and `scTenifoldKnk`), where secular-equation eigenvalue updates (`pcnet_backend="secular"`), batched principal-component regression, and sparse internal priors replace repeated full-matrix SVDs without changing the underlying estimator (on fixed input tensors and sampling indices, `scTenifoldKnk-Fast/tests/test_r_knk.py` and `test_iteration_v2.py` verify `< 10^-15` WT-network error and `< 10^-8` manifold/regulation agreement against official R `scTenifoldKnk`, with `< 10^-12` agreement between batched `sc_tenifold_knk_many` and single-gene execution). To measure deployment speed under matched hardware and thread counts, we benchmarked the official R `scTenifoldKnk` and `scTenifoldNet` packages side-by-side against `scLazy` on the **exact same machine, exact same real `pbmc3k` gene slices, and identical thread counts** (`benchmarks/reproduce_tenifold_same_machine.py`, Fig. 3B):
- **Same-machine 1-core `scTenifoldKnk`**: Across 80, 160, and 320 genes, official R time grows cubically (`2.25 s → 21.00 s → 125.83 s`), whereas `scLazy` remains sub-second (`0.275 s → 0.305 s → 0.559 s`), yielding speed-ups of **8.2×**, **68.9×**, and **224.9×**. At 640 genes, official R exceeds the 240 s timeout while `scLazy` completes in **0.791 s** (>303×).
- **Same-machine 8-core deployment `scTenifoldKnk`**: Under 8-core deployment (`nCores=8` vs `n_jobs=8`), official R barely accelerates (`125.83 s → 115.12 s` at 320 genes), whereas `scLazy` drops to **0.246 s** (**468.5×** at 320 genes) and completes 640 genes in **0.428 s** (>560× over the 240 s R timeout).
- **Same-machine 1-core `scTenifoldNet`**: Across 80, 160, and 320 genes, official R requires `4.10 s → 29.64 s → 134.21 s` versus `0.436 s → 0.497 s → 0.904 s` for `scLazy` (**9.4×**, **59.6×**, and **148.5×**).
- **Additional cross-method GRN sharing (`pbmc3k`, Fig. 3C)**: On top of these single-method gains, sharing the wild-type `pcnet` construction and CP-denoised tensor between `scTenifoldNet` (two 400-cell groups) and three `scTenifoldKnk` virtual knockouts delivers a further **1.48×–1.57×** end-to-end speed-up across 64, 128, and 256 genes (`4.92 s → 3.12 s`, `9.91 s → 6.63 s`, and `20.52 s → 13.83 s`).

![](figures_v2/fig3_equivalence_and_tenifold.png)

**Figure 3.** Numerical exactness and same-machine `scTenifold` GRN acceleration. **A.** Maximum absolute error of `scLazy` outputs against reference formulas across 10 benchmarked kernels (all $\le 1.53 \times 10^{-13}$). **B.** Same-machine, same-thread runtime ladder comparing official R `scTenifoldKnk`/`scTenifoldNet` against pure-CPU `scLazy` (`pcnet_backend="secular"`) on real `pbmc3k` slices (224.9× at 1 core and 468.5× at 8 cores for `scTenifoldKnk` at 320 genes; R times out >240 s at 640 genes while `scLazy` finishes in 0.43 s). **C.** Additional cross-method speed-up (1.48×–1.57×) from sharing `pcnet`/CP-tensor construction across `scTenifoldNet` and three `scTenifoldKnk` knockouts.

### 3.3 Large-scale cross-method sharing: streaming resolves the time–memory trade-off
To isolate how runtime and memory scale with cell count under **Protocol 1**, we benchmarked independent `scLazy` calls against `Session` cached mode and `Session` blocked streaming mode across a **1,000 to 20,000 cell ladder** constructed by tiling/resampling `pbmc3k` (2,000 HVGs, 50 gene sets; Fig. 4 and Table 3; non-resampled real `PBMC-10k`, `PBMC-68k`, and 108,717-cell cohorts are evaluated in Sections 3.6–3.7).

**Table 3. Cross-method sharing scaling ladder (1,000–20,000 cells tiled from `pbmc3k`, 2,000 HVGs, 50 gene sets, Protocol 1).**

| Cells | Family B Independent Time / Peak Mem | Family B Cached Time / Peak Mem | Family B Streaming Time / Peak Mem | Streaming Speed-up & Mem Change | Family A Indep → Stream Time (Speed-up) |
|---:|---:|---:|---:|---:|---:|
| 1,000 | 0.40 s / 53 MiB | 0.21 s / 83 MiB | **0.18 s / 23 MiB** | **2.18×**, **-57.3%** mem | 0.28 s → 0.24 s (**1.15×**) |
| 2,700 | 1.09 s / 144 MiB | 0.51 s / 224 MiB | **0.53 s / 25 MiB** | **2.04×**, **-82.4%** mem | 0.61 s → 0.50 s (**1.22×**) |
| 5,000 | 2.45 s / 267 MiB | 0.99 s / 415 MiB | **0.96 s / 29 MiB** | **2.55×**, **-89.2%** mem | 1.02 s → 0.89 s (**1.14×**) |
| 10,000 | 4.95 s / 534 MiB | 2.18 s / 830 MiB | **1.94 s / 37 MiB** | **2.55×**, **-93.2%** mem | 1.99 s → 1.67 s (**1.19×**) |
| 20,000 | 9.97 s / 1,068 MiB | 4.02 s / 1,660 MiB | **3.87 s / 61 MiB** | **2.57×**, **-94.3%** mem | 3.98 s → 3.30 s (**1.21×**) |

This scaling ladder reveals an important engineering trade-off (Fig. 4). Naive in-memory caching (`Session` cached mode) cuts runtime by ~2.5× but **increases** peak memory by ~55% (`1,068 MiB → 1,660 MiB` at 20,000 cells) because all three derived rank arrays stay resident simultaneously. Combining intermediate reuse with cell-blocked streaming (`Session.run_rank_family`) eliminates this penalty completely: at 20,000 cells, runtime drops from **9.97 s to 3.87 s (2.57×)** while peak traced memory drops from **1,068 MiB to 61 MiB (-94.3%)**, scaling nearly flatly with cell count. On Family A (`GSVA z-score + PLAGE + AddModuleScore + VAM`), `Session.run_moment_family` yields a consistent **1.14×–1.22×** speed-up while releasing the standardized matrix immediately after `PLAGE`. On Family C (`VISION + Hotspot + Moran's I`), individual sparse matrix multiplications already execute in milliseconds, so graph and moment reuse adds **1.06×–1.07×** in runtime while eliminating redundant graph assembly.

![](figures_v2/fig4_streaming_sharing_scale.png)

**Figure 4.** Scaling of cross-method rank sharing (`AUCell + ssGSEA + JASMINE`) from 1,000 to 20,000 cells. **A.** Median runtime comparing independent calls, in-memory `Session` caching, and blocked streaming. **B.** Peak traced memory showing that blocked streaming resolves the caching memory overhead, cutting peak memory by 94.3% at 20,000 cells.

### 3.4 Extended validation: second public tissue, gene-set scaling, multi-threading, and downstream concordance
To verify robustness beyond a single dataset and gene-set count, we conducted four additional public benchmarks (`benchmarks/reproduce_extended.py`, Supplementary Fig. S1):
1. **Second independent public dataset (`paul15` mouse hematopoiesis, 2,730 cells × 2,000 genes, nonzero fraction 40.0%)**: Single-method gains closely replicated `pbmc3k`: `AddModuleScore` achieved **37.1×** over `scanpy.tl.score_genes`, `singscore` **23.1×**, `JASMINE` **8.56×**, `AUCell` **5.47×**, and `VISION`/`Hotspot`/`Moran's I` **3.25×–3.55×** (all max errors $\le 2.66 \times 10^{-14}$), while blocked streaming (`Session.run_rank_family`) delivered **2.49×** additional speed-up with **82.7%** peak memory reduction.
2. **Gene-set library scaling (10 → 50 → 200 → 500 gene sets on `pbmc3k`)**: Amortizing preparation across gene sets drives monotonic speed-up growth: `AUCell` rises from **2.3×** (10 sets) to **47.9×** (500 sets), `JASMINE` from **2.9×** to **26.4×**, and `AddModuleScore` maintains **17.0×–42.4×** over `scanpy.tl.score_genes` across the ladder.
3. **Multi-thread scaling (1 / 2 / 4 / 8 threads, real `PBMC-10k` × 5,154 genes, 50 real Hallmark pathways)**: Parallelizing cell chunks inside `Session.run_rank_family` scales to **1.69×** at 8 threads, surpassing standalone `AUCell` (**1.57×**; Supplementary Fig. S1C), with residual sub-linear saturation reflecting memory-bandwidth and Python/NumPy synchronization bounds.
4. **End-to-end downstream biological concordance (`pbmc3k`)**: Across all 2,700 cells, per-cell Spearman correlations equal **1.0000** for `AUCell`, `JASMINE`, `GSVA z-score`, and `VAM (full)`. For `Hotspot` and `Moran's I`, full-gene Spearman correlations and Top-50 / Top-100 Jaccard indices all equal **1.0000**, and downstream clustering on concatenated score matrices yields an Adjusted Rand Index (**ARI**) of **1.0000**, confirming zero drift in biological conclusions.

![](figures_v2/figS1_extended_benchmarks.png)

**Supplementary Figure S1.** Extended public validation. **A.** Cross-dataset consistency between `pbmc3k` and `paul15`. **B.** Speed-up growth across 10–500 gene sets. **C.** Multi-thread scaling from 1 to 8 threads on 10,000 cells.

### 3.5 Cross-platform portability across 14 hardware configurations
To verify out-of-the-box portability across heterogeneous user machines under **Protocol 2**, we evaluated **4 core `scLazy` modules** (`AUCell`, `GSVA`, `scTenifoldKnk`, `scTenifoldNet`) alongside **6 standalone companion Fast kernels** from the broader repository (`Arboreto`, `WGCNA`, `CellChat`, `NicheNet`, `NMF`, `CellOracle`) across 14 desktop and laptop configurations (8–32 GB RAM, 4–16 physical cores, spanning Windows 10/11, macOS `arm64`/`x86_64`, and Linux; 303 usable paired records; Supplementary Fig. S2 and Additional file 1: `manuscript/data/ed_table4_cross_machine.xlsx`). Because these cross-machine tests used default out-of-the-box multi-core settings on the Fast side versus single-core defaults on most original packages (except `scTenifoldNet`/`scTenifoldKnk`, where both sides used all logical cores), their runtimes are reported strictly as a cross-platform portability and direction-consistency check rather than compared directly with the single-threaded Protocol 1 numbers above.

Across 30 algorithm–size combinations, 22 preserved the same faster direction on every machine with a usable record (with `AUCell` improving to 31/33 $\ge 1\times$ after strict JIT warmup on Apple Silicon `arm64`, and `NMF` on `arm64` benchmarked against Apple Accelerate-backed `sklearn._initialize_nmf`). At the large tier, every returned scoring (`AUCell`, `GSVA`) and `scTenifold` (`scTenifoldKnk`, `scTenifoldNet`) entry favored the Fast implementation across all tested operating systems, with Apple Silicon (`arm64` macOS, BLAS thread-capped) ranking fastest on 7 of 9 multi-machine algorithms and AMD Ryzen 7 7800X3D fastest on the remaining 2 (`Arboreto`, `NicheNet`) and top-2 on 8 of 9 (Supplementary Fig. S2). Best-practice deployment on Apple Silicon pairs outer Python workers with capped inner BLAS threads (`VECLIB_MAXIMUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`), preventing Accelerate thread oversubscription (>10× slowdown on `scTenifoldNet/Knk` if uncapped). Only kernels exhibiting consistent cross-OS behavior enter the core `scLazy` package; experimental repository modules with OS-dependent BLAS variance (such as `CellOracle` regression) remain outside the core release.

![](figures/fig10_cross_machine.png)

**Supplementary Figure S2.** Cross-platform portability across 14 hardware configurations (large tier; 4 core `scLazy` modules plus 6 standalone companion kernels). **A.** Speed-up direction consistency across machines and operating systems. **B.** Relative Fast runtime per machine normalized to the fastest configuration on each multi-machine algorithm, separating core `scLazy` modules (green, clustered within 1×–8×), stable companion kernels (blue), excluded `CellOracle` outliers (orange hollow circles, 121×–395×), and the per-machine median excluding `CellOracle` (vertical black ticks).

### 3.6 Competitor breadth, 68k four-method shared-sorting ablation, and 108,717-cell out-of-core `.h5ad` streaming
To benchmark against native sparse R scorers and remaining Python frameworks, and to stress-test `scLazy` at >100,000-cell scale without resampling, we conducted four additional evaluations (`benchmarks/reproduce_rigor_fixes.py`, `benchmarks/reproduce_scale68k_and_competitors.py`, `benchmarks/reproduce_68k_108k_ablation.py`, Fig. 5):
1. **Exact scoring vs. native R sparse `AUCell`/`UCell` and `pyucell` (`PBMC-10k`, 50 Hallmark sets, Protocol 1)**: Exact `scLazy AUCell` (`2.99 s`) and `scLazy JASMINE` (`2.85 s`, `52.0 MiB`) outperform `pyucell 0.8.0` (`3.86 s` SciPy average; `3.79 s` PyTorch min, `1.27×–1.29×`), native sparse R `AUCell::AUCell_run` (`17.06 s`, **5.71×**), and native sparse R `UCell 2.16.0` (`23.57 s`, **7.89×**; Fig. 5A). Across all 50 Hallmark pathways, per-pathway across-cell Spearman correlation between R `UCell` and `pyucell` (SciPy average ties) is exact (`1.0000`), whereas `UCell` (`maxRank=1500`) exhibits a median per-pathway across-cell Spearman correlation of `0.318` against `AUCell` (range `-0.260` to `0.826`) and `0.642` against `JASMINE`, reflecting that `UCell` is a distinct Mann–Whitney U statistical estimator rather than a drop-in substitute for `AUCell` or `JASMINE`.
2. **TF regulon inference on real `CollecTRI` [35] (`PBMC-10k`, 188 human TFs, 16,126 signed edges, Protocol 1)**: Blocked `scLazy AreaPlan` (`3.02 s`, `68.6 MiB`) matches `pyVIPER aREA` (`SciPy` average ties) to a maximum absolute difference of $8.88 \times 10^{-14}$ (Spearman `1.000000`) while running **1.23× faster** and reducing peak traced memory by **27.4×** (`68.6 vs 1,879.8 MiB`) (Fig. 5B). Against `pyVIPER` with `rank_ordinal=True` (`4.97 s`, `455.1 MiB`), `scLazy AreaPlan` is **1.65× faster** and avoids ordinal tie-breaking drift on zero-inflated counts (Spearman `0.775`). Against `decoupler.mt.viper` (`332.25 s`, `2,856.1 MiB`, Spearman `0.958`), `scLazy AreaPlan` achieves a **110.0×** speed-up with **41.6×** lower working memory.
3. **Controlled 4-method shared-sorting ablation & sparse moments on `PBMC-68k` [36] (`68,551 × 4,817`, sparse CSR, 50 Hallmark sets + 173 CollecTRI TFs)**: Materializing `SharedRanks` (`1 float64 + 2 uint32`) for `PBMC-68k` requires **4.92 GiB** (**7.38 GiB** together with a dense `float64` expression matrix). In isolated child processes measuring pure wall-clock time and `psutil` OS RSS, running `AUCell`, `ssGSEA`, `JASMINE`, and `VIPER/aREA` as four separate 256-cell chunked passes requires `274,204` cell sorts and **90.89 s** (`1,152.3 MiB` peak RSS; `393.4 MiB` ΔRSS). Unifying all four consumers in a single `Session.run_rank_family(..., area_plan=plan)` pass reduces sort calls by **75%** (`68,551` sorts), cutting same-thread (1-thread) runtime to **33.92 s** (**2.68×** pure sharing gain; `1,093.8 MiB` peak RSS / `334.0 MiB` ΔRSS) and 4-thread parallel runtime to **21.35 s** (**4.26×** combined sharing + multi-thread gain; `1,231.2 MiB` peak RSS), with exact **`0.0` maximum absolute error** across all 68,551 cells for all five output matrices (Fig. 5C). On the same sparse CSR matrix, native sparse `Session.gsva_zscore` (`0.84 s`, `27.6 MiB` ΔRSS, error `3.75 × 10^-13`) and `Session.add_module_score` (`0.96 s`, `29.3 MiB` ΔRSS, error `0.0`) complete in under a second without dense matrix allocation.
4. **Out-of-core `backed='r'` streaming on a real 108,717-cell `.h5ad` atlas (`human_108k.h5ad`, `108,717 × 21,648`, 28.87M nonzeros, 50 Hallmark sets + 266 CollecTRI TFs)**: Materializing dense `float64` expression plus `SharedRanks` at this scale would require **52.6 GiB** (`35.1 GiB` for ranks alone). Opening the `.h5ad` file in `backed='r'` mode takes `0.864 s`. Streaming all four rank-family methods with `memmap_dir` (`565.7 MiB` on disk) completes in **285.05 s** (1 thread) with an independent-process peak OS RSS of **1,752.9 MiB (1.71 GiB)** (`824.3 MiB` ΔRSS above baseline, reflecting OS working-set pages for memory-mapped outputs and HDF5 chunk buffers); exactness was verified on a 512-cell slice against in-memory execution with **`0.0` maximum absolute error** across all five outputs (Fig. 5D). Out-of-core `backed='r'` moment scoring runs in **3.90 s** (`GSVA z-score`, `66.1 MiB` ΔRSS) and **2.38 s** (`AddModuleScore`, `53.1 MiB` ΔRSS).

![](figures_v2/fig5_scale68k_and_competitors.png)

**Figure 5.** Extended competitor breadth, 68k four-method shared-sorting ablation, and 108k out-of-core `.h5ad` streaming. **A.** Single-threaded runtime on real `PBMC-10k` (`50` Hallmark sets; Python methods measured under identical Protocol 1 `tracemalloc` instrumentation alongside native sparse R `AUCell`/`UCell`). **B.** Single-threaded `VIPER/aREA` runtime, memory, and concordance on `PBMC-10k` (`188` `CollecTRI` TFs). **C.** Controlled 4-method shared-sorting ablation (`AUCell + ssGSEA + JASMINE + VIPER/aREA`) and sparse CSR moment scoring on `PBMC-68k` (`68,551` cells). **D.** Subprocess `psutil` OS RSS and ΔRSS of out-of-core `backed='r'` streaming on a real `108,717 × 21,648` `.h5ad` atlas compared against theoretical full-dense rank memory (`52.6 GiB`).

### 3.7 Real-world validation: head-to-head vs. warmed `decoupler` on `10x PBMC-10k` and NK-cell immunological case study
To evaluate `scLazy` under realistic biological sparsity and curated pathway structures, we benchmarked `scLazy` head-to-head against modern Python competitors (`decoupler` v2.1.4 [18] and `scanpy.tl.score_genes`) on the non-resampled **10x Genomics `PBMC-10k v3`** dataset (**11,537 real cells × 5,154 genes**) using all **50 real human MSigDB Hallmark pathways** [34] (`benchmarks/reproduce_rigor_fixes.py`, `benchmarks/reproduce_real_world.py`, Fig. 6A). Under strict 1-thread parity with explicit JIT warmup on both sides, `scLazy` outperforms warmed `decoupler` by **2.08×** on `AUCell` (`6.21 s → 2.99 s`) and **2.86×** on `z-score` (`1.53 s → 0.54 s` dense; `0.57 s`, **2.69×** sparse CSR with only `34 MiB` peak traced memory), and outperforms `scanpy.tl.score_genes` by **22.19×** on `AddModuleScore` (`21.80 s → 0.98 s`). Whereas standalone `aucell` retains full-matrix rank buffers (`1,588 MiB` vs. `909 MiB` for `decoupler`), blocked streaming (`Session.run_rank_family`) executes **all three exact rank methods (`AUCell + ssGSEA + JASMINE`) together in 6.06 s** (1 thread; **3.71 s** at 4 threads)—still faster than warmed `decoupler` running `AUCell` alone (`6.21 s`)—while cutting peak traced memory to **72.8 MiB** (**95.4% reduction** versus standalone calls and 92% lower than single-method `decoupler`).

Finally, we applied `scLazy` to an immunological case study focused on **natural killer (NK) cells** in `Scanpy`'s QC-filtered, 8-lineage annotated human PBMC object (`pbmc3k_processed`, 2,638 cells × 4,627 genes, 154 NK cells, 50 real MSigDB Hallmark pathways; Fig. 6B–C). Running all ten cross-family methods (`GSVA z-score`, `PLAGE`, `AddModuleScore`, Gamma-calibrated `VAM`, `AUCell`, `ssGSEA`, `JASMINE`, `VISION`, `Hotspot`, and `Moran's I`) inside a single `Session` completed in **2.39 s** with verified intermediate reuse (`moment`: 1 compute / 5 reuses; `rank`: 1 / 2; `graph`: 1 / 3). Across all five evaluated gene-set scoring methods (`AUCell`, `AddModuleScore`, `JASMINE`, `GSVA z-score`, and `VAM`), NK cells showed consistent enrichment of canonical effector pathways led by `HALLMARK_ALLOGRAFT_REJECTION` (mean AUROC **0.835**; `AUCell` 0.884, `AddModuleScore` 0.840, `JASMINE` 0.771), `COMPLEMENT` (0.711), `INTERFERON_GAMMA_RESPONSE` (0.706), and `INTERFERON_ALPHA_RESPONSE` (0.696) (Fig. 6B). On the shared cell graph, `Hotspot` and `Moran's I` ranked canonical NK cytotoxic effector genes among the top manifold-autocorrelated genes out of 4,627 expressed genes: **`NKG7`** (rank #6, $C = 0.785$), **`GZMB`** (#8, $C = 0.777$), **`CST7`** (#18, $C = 0.710$), **`FCGR3A`** (#21, $C = 0.677$), **`PRF1`** (#25, $C = 0.651$), **`GZMA`** (#29, $C = 0.644$), and **`GNLY`** (#37, $C = 0.612$) (Fig. 6C). Completing the three-family workflow, we performed `scTenifoldKnk` virtual knockout of the activating NK receptor **`CD226`** (`DNAM-1`) on mature cytotoxic **CD16+ CD56-dim NK cells** from the public CZ CELLxGENE Discover human T/NK/ILC atlas [37] (`03a99fe4-e8ce-47c6-b912-d088271cc319`; $n = 687$ cells, where `CD226` detection is 15.1% versus 1.5% in CD16- CD56-bright NK cells; top 500 non-ribosomal expressed genes, `pcnet_backend="secular"`, 8 cores; `benchmarks/reproduce_nk_cd226_ko.py`, Fig. 6D). The full knockout finished in **0.43 s**; after Benjamini–Hochberg multiple-testing correction, only two genes reached FDR $< 0.05$: the target **`CD226`** itself (rank #1, $Z = 4.001$, $p_{\text{adj}} = 6.69 \times 10^{-99}$) and the AP-1 transcription factor **`JUN`** (rank #2, $Z = 3.239$, $p = 3.93 \times 10^{-7}$, $p_{\text{adj}} = 9.82 \times 10^{-5}$). Immediately below the FDR threshold, exploratory top-ranked candidates (nominal $p$ only, not FDR-significant) included the early NK activation and AP-1 module genes **`JUNB`** ($Z = 2.870$, nominal $p = 0.0145$), **`CD69`** ($Z = 2.595$), **`FOS`** ($Z = 2.588$), and **`DUSP1`** ($Z = 2.532$).

![](figures_v2/fig6_nk_case_study_and_decoupler.png)

**Figure 6.** Real-world `PBMC-10k` + MSigDB Hallmark validation and NK-cell biological case study. **A.** Head-to-head single-threaded runtime against warmed `decoupler` v2.1.4 and `scanpy.tl.score_genes` on 11,537 real PBMC cells and 50 real Hallmark pathways (measured under identical Protocol 1 `tracemalloc` instrumentation on both sides). **B.** Mean AUCell Z-score heatmap of top NK-enriched Hallmark pathways across eight annotated immune lineages (NK column highlighted). **C.** Shared-graph `Hotspot` $C$ versus Cliff–Ord `Moran's I` across all 4,627 genes highlighting top-ranked NK cytotoxic markers. **D.** Virtual knockout of activating receptor `CD226` (`DNAM-1`) in 687 public CZ CELLxGENE CD16+ CD56-dim NK cells (0.43 s, 8 cores; `***` indicates FDR $< 10^{-3}$).

### 3.8 Cross-modality spatial transcriptomics: single-graph sharing on `10x Visium` human lymph node
Because `SharedCellGraph` accepts any arbitrary sparse adjacency matrix via `Session.set_graph(sparse_matrix=W)`, `scLazy` transfers directly to spatial transcriptomics [38] without code changes. We evaluated `scLazy` on the public **10x Genomics Visium `V1_Human_Lymph_Node`** dataset (**4,035 in-tissue spots × 19,813 expressed genes**, `benchmarks/reproduce_visium_and_perturb.py`, Supplementary Fig. S3). Constructing a symmetric zero-diagonal 6-nearest-neighbor Gaussian spatial graph from physical spot pixel coordinates (`24,792` directed edges, `0.001 s`) and attaching it once to `Session` enabled simultaneous evaluation of all-gene Cliff–Ord `Moran's I` (`3.46 s`, `4,810` genes at FDR $< 0.05$), all-gene `Hotspot` (`2.56 s`, `5,447` genes at FDR $< 0.05$), and 50 MSigDB Hallmark `AUCell` + `VISION` spatial consistency (`10.08 s`, `50/50` pathways significant against $B = 100$ within-slice spot-coordinate permutations; median consistency `0.196` vs. permutation 99th percentile `0.021`). All three spatial kernels matched independent reference implementations to machine precision (`Moran's I` `2.53 × 10^-15`, `Hotspot C` `1.19 × 10^-15`, `VISION` `4.33 × 10^-15`). Biologically, single-graph scoring sharply resolved human lymph-node microanatomy across all three canonical compartments (all permutation $p = 0.0099$): germinal-center/B-cell follicle markers (`FDCSP` $I = 0.694$, $Z = 75.9$; `CR2` $I = 0.597$; `CXCL13` $I = 0.536$; `MS4A1` $I = 0.470$; `BCL6` $I = 0.190$), T-cell paracortex chemokines/markers (`CCL21` $I = 0.684$, $Z = 74.9$; `CCL19` $I = 0.496$; `CCR7` $I = 0.317$; `CD3D` $I = 0.286$), and plasma/medullary markers (`IGHG1` $I = 0.715$; `JCHAIN` $I = 0.478$; `MZB1` $I = 0.330$; Supplementary Fig. S3).

![](figures_v2/figS3_visium_spatial_lymph_node.png)

**Supplementary Figure S3.** Spatial transcriptomics single-graph sharing on `10x Visium V1_Human_Lymph_Node` (`4,035` spots × `19,813` genes). **A–B.** Complementary spatial expression maps of germinal-center marker `FDCSP` and T-cell zone chemokine `CCL21`. **C.** Spatial `Moran's I` and `Hotspot Z` for 12 canonical lymph-node microanatomical markers versus within-slice coordinate permutation null 99th percentile (`0.024`). **D.** Top 10 spatially consistent MSigDB Hallmark pathways via `VISION` (`50/50` significant vs. permutation null `q99 = 0.021`).

---

## 4. Discussion

`scLazy` occupies a distinct niche complementary to existing single-cell acceleration and multi-method frameworks (Table 4). Whereas GPU engines (`rapids-singlecell`) require CUDA hardware, alternative estimators (`UCell`) define distinct statistics, and single-method ports (`pyVIPER`, `scGSVA`) or wrapper suites (`decoupleR`) recompute preparations per call, `scLazy` combines pure-CPU execution, strict mathematical equivalence, cross-method intermediate sharing, and cell-blocked streaming inside a single `AnnData`-compatible package.

**Table 4. Feature comparison of `scLazy` against representative single-cell acceleration and multi-method frameworks.**

| Framework | Pure CPU (no GPU required) | Exact-equivalent to original estimators | Multi-family scope (scoring + graph + GRN) | Cross-method intermediate reuse | Blocked streaming peak-RAM reduction | Native `AnnData` input |
|---|---|---|---|---|---|---|
| **`scLazy`** | **Yes** | **Yes** ($\le 1.96 \times 10^{-13}$) | **Yes** (14 algorithms, 3 families + Visium) | **Yes** (`Session`) | **Yes** (streaming + `backed='r'` OOC) | **Yes** |
| `decoupleR` [18] | Yes (optional GPU) | Mixed (varies by method) | Partial (activity/scoring only) | No (per-call prep) | No | Yes |
| `pyVIPER` [21] | Yes (optional GPU) | Yes (VIPER family) | No (VIPER/metaVIPER only) | No | Partial (cell chunks) | Yes |
| `scGSVA` [25] | Yes (R/C++) | Yes (GSVA family) | No (gene-set scoring only) | No | Partial (chunked parallel) | No (R/Seurat) |
| `UCell` [19] | Yes (R/Bioc) | No (alternative Mann–Whitney U) | No (signature scoring only) | No | Yes (chunked ranks) | No (R/Seurat) |
| `rapids-singlecell` [16] | No (NVIDIA CUDA) | Approximate/GPU float | Partial (Scanpy workflow) | No | No (GPU VRAM bound) | Yes |
| `BPCells` [17] | Yes (R/C++) | Yes (storage/linear ops) | Infrastructure layer | No | Yes (disk bitpacking) | Partial (via Seurat v5) |

*Table 4 note:* Feature entries reflect the specific package versions benchmarked or surveyed in this study (`scLazy 1.1.0`, `decoupler 2.1.4`, `pyVIPER 2.1.2`, `UCell 2.16.0` / `pyucell 0.8.0`).

Four practical insights emerge from our benchmarks:

1. **Where exact acceleration pays most**: Gains are largest when original implementations repeat full-matrix preparations per signature (`singscore` 22.8×, `AddModuleScore` 36.8× vs `Scanpy`, `JASMINE` 7.4×, `AUCell` 7.1× vs `naive-py` / 10.8× vs R) or perform redundant graph/network construction (`VISION`/`Hotspot`/`Moran's I` 3.5×–3.8×; `scTenifold` 1.5× shared GRN). Conversely, when a step is already dominated by irreducible stochastic loops (such as per-gene permutation in Gamma-calibrated `VAM`, 1.06× vs `naive-py`), exact same-language speed-ups are naturally bounded unless the null model itself is altered.
2. **Caching alone is not enough—streaming is essential**: As shown in Fig. 4B, keeping shared rank arrays resident in memory speeds up multi-method workflows by >2× but inflates peak RAM by >50%. Pairing reuse with cell-blocked streaming achieves both the **2.57×** runtime gain and a **94.3%** memory reduction, enabling 20,000-cell multi-method scoring in ~60 MiB of working memory on standard laptops.
3. **Practical role in single-cell workflows**: Because `scLazy` preserves original tie handling and numerical outputs (`≤ 1.96 × 10^-13` against `GSVA` and reference scoring/graph kernels; `VAM` distance `2.36 × 10^-11`, CDF `5.88 × 10^-15`), researchers can cross-validate biological signatures across multiple scoring, graph, and TF-activity families without encountering cross-estimator divergence—such as the `0.318` median per-pathway Spearman difference between alternative Mann–Whitney U scoring (`UCell` / `pyucell`, `maxRank=1500`) and `AUCell`, or the `0.775` Spearman shift caused by ordinal tie-breaking (`pyVIPER rank_ordinal=True`) on zero-inflated `CollecTRI` profiles.
4. **Practical deployment guidelines**: For exploratory analysis on smaller datasets ($\le 5,000$ cells), interactive `Session` caching gives instant repeated queries across families; for larger cohorts ($\ge 10,000$–$108,000$ cells) or 16 GB laptops, `Session.run_rank_family(..., area_plan=plan, memmap_dir=...)` unifies `AUCell`, `ssGSEA`, `JASMINE`, and `VIPER/aREA` in one streaming pass (keeping 108k × 21.6k peak OS RSS at `1.71 GiB`), while sparse/backed `Session.gsva_zscore` and `Session.add_module_score` run directly without densification (`28–66 MiB` ΔRSS). In streaming mode, `sample_chunk` values of `128–512` cells paired with `n_jobs=2–4` offer the best throughput–memory balance before memory-bandwidth saturation; on 8–16 GB machines with >20,000 genes, keeping `n_jobs=1–2` and `sample_chunk=128–256` prevents concurrent chunk buffers from inflating OS working sets. Standalone blocked `AreaPlan` (`68.6 MiB`) remains preferable when running `VIPER` without sibling rank consumers, and alternative single-method scorers such as `pyucell` remain a fast option when truncated Mann–Whitney U scoring suffices. For `scTenifold` GRN perturbation on CPU-only servers or Apple Silicon laptops, selecting `pcnet_backend="secular"` together with `sc_tenifold_knk_many` and capping inner BLAS threads (`VECLIB_MAXIMUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`) avoids both GPU-transfer overhead and multi-worker BLAS thread oversubscription.

**Scope and Future Directions.** First, `scLazy` enforces a strict exact-equivalence contract: it preserves published statistical estimators, tie-breaking rules, and modeling assumptions unchanged so existing analytical pipelines retain full statistical comparability. Second, cross-method gains naturally track the preparation cost of each family—largest for rank-based pipelines (75% sort reduction on `PBMC-68k`), while permutation-dominated (`VAM`) and millisecond sparse-graph kernels remain bounded by irreducible stochastic loops or memory bandwidth, and out-of-core `memmap_dir` working sets scale with mapped output pages and concurrent worker chunks (`1.71 GiB` peak OS RSS on 108k × 21.6k cells). Third, `scLazy` currently targets zero-CUDA pure-CPU deployment for broad clinical and academic accessibility; the `Session` intermediate abstraction decouples orchestration from kernels and is directly extensible to future GPU backends (e.g., CuPy).

---

## 5. Conclusions

`scLazy` provides a unified, pip-installable, exact-equivalent Python engine for single-cell gene-set scoring, manifold autocorrelation, and GRN analysis. By sharing gene moments, expression rankings, and sparse cell graphs in blocked streaming mode, it achieves multi-fold single-method and cross-method speed-ups and >94% peak memory reduction on public single-cell data while guaranteeing machine-precision numerical agreement with published formulas.

---

## 6. Availability and requirements

- **Project name:** scLazy
- **Project home page:** https://github.com/E1-Exploer/Fast-algorithms
- **PyPI package:** https://pypi.org/project/sclazy/ (`pip install sclazy`)
- **Archived release (Zenodo DOI):** https://doi.org/10.5281/zenodo.24834628 (v1.0.0 archive; v1.1.0 release at https://github.com/E1-Exploer/Fast-algorithms/releases/tag/v1.1.0 and PyPI)
- **Operating system(s):** Platform-independent (tested on Windows, macOS `arm64`/`x86_64`, Linux)
- **Programming language:** Python ($\ge 3.10$)
- **Other requirements:** `numpy >= 1.23`, `scipy >= 1.10` (optional: `anndata >= 0.10`, `numba >= 0.58`, `scanpy >= 1.10`)
- **License:** MIT
- **Automated verification and reproducibility:** Exact-equivalence unit tests are included in `tests/` (`pytest tests/`) and run automatically via GitHub Actions CI. All benchmarks and figures can be reproduced from 100% public data using the scripts archived under `benchmarks/` and `manuscript/figures_v2/`.

---

## Declarations

- **Ethics approval and consent to participate:** Not applicable (all data analyzed are publicly available de-identified benchmark datasets).
- **Data availability:** All benchmarks use 100% public datasets: 10x Genomics `pbmc3k` and `pbmc3k_processed` (via `Scanpy`), `paul15` mouse hematopoiesis [23] (via `Scanpy`), 10x Genomics `PBMC-10k v3` (`pbmc_10k_v3_filtered_feature_bc_matrix.tar.gz`), 10x Genomics `PBMC-68k` (`fresh_68k_pbmc_donor_a_filtered_gene_bc_matrices.tar.gz`), CZ CELLxGENE Discover human 108,717-cell atlas (`3b751975-34bb-409a-a9b7-98380f0450ea.h5ad`), 10x Genomics Visium `V1_Human_Lymph_Node` spatial transcriptomics, human MSigDB Hallmark v2024.1 gene sets, human `CollecTRI` TF–target regulons (via `decoupler`), and the CZ CELLxGENE Discover human T/NK/ILC atlas (`03a99fe4-e8ce-47c6-b912-d088271cc319`). All reproduction scripts and raw benchmark JSONs are archived under `benchmarks/`.
- **Competing interests:** The authors declare that they have no competing interests.
- **Funding:** Supported by the National Natural Science Foundation of China (Grant No. 82371748 and 82603424), the Key Project of the Natural Science Basic Research Program of Shaanxi Province (2025SYS-SYSZD-091), and the Program of the State Key Laboratory of Holistic Integrative Management of Gastrointestinal Cancers (2025GTEP002).
- **Author contributions:** Y.Z., R.L., H.Z., and H.X. designed the architecture, implemented the `scLazy` kernels, and performed the benchmarks and biological validation; Z.F. and Y.L. contributed cross-platform engineering and testing; Y.H. and L.C. supervised the study and revised the manuscript. All authors read and approved the final manuscript.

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
15. Imrichová H, et al. i-cisTarget 2015 update: generalized cis-regulatory enrichment analysis in human, mouse and fly. *Nucleic Acids Res*. 2015;43:W57–W64.
16. Dicks S, et al. rapids-singlecell: GPU-accelerated single-cell analysis in the scverse ecosystem. *bioRxiv*. 2024.
17. Parks B, Greenleaf WJ. BPCells: memory-efficient single-cell analysis with bit-packed disk-backed streaming. *bioRxiv*. 2024.
18. Badia-i-Mompel P, et al. decoupleR: ensemble of computational methods to infer biological activities from omics data. *Bioinformatics Advances*. 2022;2:vbac016.
19. Andreatta M, Carmona SJ. UCell: robust and scalable single-cell gene signature scoring. *Comput Struct Biotechnol J*. 2021;19:3796–3798.
20. Hou W, et al. FastCCC: a permutation-free framework for scalable, robust, and reference-based cell–cell communication analysis. *bioRxiv*. 2025.
21. Wang A, et al. pyVIPER: a fast and scalable Python package for functional enrichment analysis. *BMC Bioinformatics*. 2026;27:176.
22. Sung R, Woo S, Shin D, Kim J, Lee D. FastSCODE: an accelerated SCODE algorithm for inferring gene regulatory networks on manycore processors. *Bioinformatics*. 2025;41(12):btaf624.
23. Paul F, et al. Transcriptional heterogeneity and lineage commitment in myeloid progenitors. *Cell*. 2015;163:1663–1677.
24. Korsunsky I, Nathan A, Millard N, Raychaudhuri S. Presto scales Wilcoxon and auROC analyses to millions of observations. *bioRxiv*. 2019;653551.
25. Guo K. scGSVA: single-cell gene set variation analysis. GitHub. https://github.com/guokai8/scGSVA.
26. Dongarra JJ, Du Croz J, Hammarling S, Duff IS. A set of level 3 basic linear algebra subprograms. *ACM Trans Math Softw*. 1990;16:1–17.
27. Lam MS, Rothberg EE, Wolf ME. The cache performance and optimizations of blocked algorithms. *ACM SIGPLAN Notices*. 1991;26(4):63–74.
28. Cocke J. Global common subexpression elimination. *Proc Symp Compiler Optimization*. 1970:20–24.
29. Cliff AD, Ord JK. *Spatial Processes: Models & Applications*. London: Pion; 1981.
30. Harris CR, Millman KJ, van der Walt SJ, et al. Array programming with NumPy. *Nature*. 2020;585:357–362.
31. Virtanen P, Gommers R, Oliphant TE, et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nat Methods*. 2020;17:261–272.
32. Virshup I, Bredikhin D, Heumos L, et al. The scverse project provides a computational ecosystem for single-cell omics data analysis. *Nat Biotechnol*. 2023;41:604–606.
33. Lam SK, Pitrou A, Seibert S. Numba: a LLVM-based Python JIT compiler. *Proc 2nd Workshop LLVM Compiler Infrastruct HPC*. 2015:1–6.
34. Liberzon A, Birger C, Thorvaldsdóttir H, et al. The Molecular Signatures Database (MSigDB) hallmark gene set collection. *Cell Syst*. 2015;1:417–425.
35. Müller-Dott S, Tsirvouli E, Vazquez M, et al. Expanding the coverage of regulons from high-confidence prior knowledge for accurate estimation of transcription factor activities. *Nucleic Acids Res*. 2023;51:10934–10949.
36. Zheng GXY, Terry JM, Belgrader P, et al. Massively parallel digital transcriptional profiling of single cells. *Nat Commun*. 2017;8:14049.
37. CZI Single-Cell Biology Program, Abdulla S, Aevermann B, et al. CZ CELLxGENE Discover: a single-cell data platform for scalable exploration, analysis and modeling of aggregated data. *Nucleic Acids Res*. 2025;53(D1):D886–D900.
38. Ståhl PL, Salmén F, Vickovic S, et al. Visualization and analysis of gene expression in tissue sections by spatial transcriptomics. *Science*. 2016;353:78–82.
