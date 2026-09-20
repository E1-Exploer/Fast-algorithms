# scTenifoldNet-Fast

Accelerated Python implementations of [scTenifoldNet](https://github.com/cailab-tamu/scTenifoldNet) 1.4: `pcNet`, `priorNetwork`, sparse CP-ALS, manifold alignment, and `dRegulation`. The current complete-pipeline GSE131907 comparison has a final Z-score discrepancy; it does not establish numerical equivalence for the whole workflow.

## Current version: 0.3.2

The default pipeline stores each thresholded network as CSR immediately,
finishes CP decomposition for one condition, and releases its networks before
building the other condition. `keep_networks=True` still returns the original
dense-network lists. Public `make_networks()` still returns dense arrays by
default; select `as_sparse=True` to retain only nonzero edges.

`make_networks()` and `sc_tenifold_net()` accept `working_memory_mb=4096`.
This shared budget limits the estimated temporary memory of simultaneous
network jobs. It is not a process memory cap: input, retained output arrays,
and at least one job can exceed it. Requested thread counts remain upper
bounds. Changing this budget does not change the selected pcNet backend,
sampling sequence, CP iteration rules, quantile, or output precision.

Internal normalization, filtering, rounding, and symmetrization reuse owned
arrays. Identically ordered gene names avoid needless network copies. The
public prior-filter input behavior is unchanged.

## GSE131907 validation: local experiments stopped, Z criterion not met

All five required 2000-gene runs have completed using the fixed 800-cell
slice, saved resampling indices, and R CP starts. Times cover the complete
numerical pipeline;
RSS includes the fresh process's loading and output work. GB is decimal.

| 2000-gene arm | Time (s) | Peak RSS (GB) | Z max-abs versus official | Current result |
|---|---:|---:|---:|---|
| Official 1.4 | 7364.742 | 2.490352 | 0, self-check | Reference ready |
| Baseline 0.3.1 | 15.120916 | 1.931067 | 0.007259451217 | FAIL |
| Current 0.3.2 | 13.489374 | 1.355579 | 0.005938472129 | FAIL |
| Current, network pool off | 9.278032 | 0.640041 | 0.005845804777 | FAIL |
| Current, direct SVD | 7914.264135 | 1.012679 | 0.005760963809 | FAIL |

All four Python runs pass the existing manifold, distance, and p-value
criteria, and their rounded CP networks match the official outputs exactly.
Their final Z scores still fail `atol=1e-8, rtol=1e-7`. The separate pcNet
scope review leaves the first three Python failures in place. The direct-SVD
run uses the corrected diagnostic pcNet scope and also fails Z; changing the
pcNet backend did not fix it. These single-run timings and memory measurements
are observations, not an accepted accuracy result; the pool-off arm is faster
than the default at this scale.

Diagnostics of the first four runs found 531 genes with zero rows and
columns in both final networks.
Independent manifold solvers leave different distances around `1e-16`; the
official power transformation amplifies these residuals. Python and official
scoring pass the original criteria when given the same saved distance or
manifold input, but that does not resolve the full-pipeline Z failure.

The first direct-backend attempt was stopped for diagnosis and retained as
an incomplete failure. Its rerun has now completed with the same frozen
algorithm; the original four records remain unchanged. The 10000-gene
official arm stopped with `severe_timeout` at `pcNet_X_5` after
30235.278245 s of recorded process time, at 4.650532864 GB peak RSS. Its
reference output is incomplete, so it supplies no complete accuracy verdict.
The subsequent 10000-gene baseline was stopped at the user's request during
`tensorDecomposition_X`; that interruption is neither an algorithm failure
nor OOM. The other three 10000-gene arms were not completed.

Local experiments are stopped. Larger experiments are deferred to another
machine under [实验计划.md](实验计划.md); the existing results are preserved.
Only the documented pcNet criterion scope and reporting were corrected;
no numerical algorithm, input, or final-score tolerance was changed. See the
[validation notes](benchmarks/gse131907/README.md) and
[optimization report](OPTIMIZATION_REPORT.md).

## Historical runtime

The following published/local figures predate 0.3.2; they are not results of
the current Mac GSE131907 validation.

| Cells | Genes | Official (published) | Official memory | Local Fast | Local memory |
|------:|------:|---------------------:|----------------:|-----------:|-------------:|
| 300 | 1000 | 3.5 min | 0.4 GB | 14.9 s | 0.78 GB |
| 1000 | 1000 | 4.3 min | 0.4 GB | 15.5 s | 0.81 GB |
| 1000 | 5000 | 2 h 52 min | 9.2 GB | 175.6 s | 7.76 GB |
| 2500 | 5000 | 2 h 55 min | 9.5 GB | 146.2 s | 10.40 GB |
| 5000 | 5000 | 3 h 9 min | 10.1 GB | 189.6 s | 10.08 GB |
| 5000 | 7500 | 3 h 10 min | 21.8 GB | 189.3 s | 23.95 GB |
| 7500 | 5000 | 10 h 16 min | 10.6 GB | 122.1 s | 11.54 GB |
| 7500 | 7500 | 10 h 16 min | 22.6 GB | 182.3 s | 25.00 GB |

## How we go faster

### Trick

| Module | Upstream pain | Our move |
|---|---|---|
| pcNet | Full economy SVD per gene | One Gram + **secular rank-1** updates |
| CP-ALS | Dense g×g×n_net | CSR/CSC MTTKRP; rebuild only the mean network |
| prior | — | Same quantile soft-recovery as 1.4 |
| Manifold | Materialize 2n×2n (the +1 densifies it) | Structured matvec; **0.3.0** caches degrees; `auto` uses structured for n≥64 |

**0.3.2**: `make_networks` uses up to `os.cpu_count()` workers subject to the shared working-memory budget (do not gene-chunk a single bisection by default).

### Historical kernel measurements

These measurements and the test count below predate 0.3.2. They do not
establish the outcome of the current complete-pipeline validation.

| Scene | Figure |
|---|---|
| 400×200 secular vs full SVD | **121×** (0.156 vs 18.94 s) |
| prior vs 1.4 | `6.4×10⁻¹³` |
| Asymmetric manifold n=400 vs dense eig | **6.25×** |
| auto manifold n=200 v1→v2 | **3.93×** |
| `pytest` | 14 passed |

## Vs the original

| | Original scTenifoldNet 1.4 | This repo |
|---|---|---|
| PCR / prior / dRegulation estimators | Rcpp / RSpectra | **Same** (errors reported) |
| API | R package | Python — not a full R script wrapper |
| Default pcNet backend | Rcpp full SVD | **secular** when cells ≪ genes; optional direct/loo/gpu |
| Shared global PCA across genes | — | **Deliberately not** (would change the estimator) |
| CP init | `set.seed(1); rnorm` | Independent NumPy starts → **different random starts**; pass R factors to lock iterations |
| Asymmetric manifold coords | `Re(eigs$vectors)` — solver-phase dependent | Eigenvalues align; coords may follow phase; **symmetric** nets `<10⁻⁸` after sign alignment |
| Newton secular second try | — | **Rejected** — stable Brent / vectorized path instead |
| Full plotting workflow | Yes | Kernel-level delivery |

---

## Installation

Python ≥ 3.10. From this folder:

```bash
python -m pip install -e ".[test]"
python -m pytest
```

Optional GPU: CUDA-capable `torch`. Optional R goldens: `Rscript` on `PATH` or `RSCRIPT`, plus scTenifoldNet.

For a local R installation, set `RSCRIPT` to its executable. R tests now use
the existing portable test helper; missing R remains a skip, not a successful
official comparison. `ALGORITHM_OPT_TMP` selects the temporary test directory.

## Usage

```python
from sctenifoldfast import pcnet, tensor_decomposition_fast, manifold_alignment, d_regulation
network, backend = pcnet(X, n_comp=3, q=0.95, prior_network=edges, backend="auto")
```

To reuse a CP-denoised network in another analysis, call
`compare_tensor_networks(raw_x, raw_y, gene_names=ids)`. The two inputs must
have the same ordered gene universe. This entry point copies and symmetrizes
them, preserving the directed originals for `knockout_tensor_network` in
scTenifoldKnk-Fast. The combined example in
[`CellWorkflow`](../CellWorkflow/src/cellworkflow/network.py) constructs X/Y
once and uses X for both comparison and knockout. It explicitly requires
common edge quantile and CP rounding settings, since the two packages'
defaults differ.

Cite the scTenifoldNet paper. Deep dive: `OPTIMIZATION_REPORT.md`.
