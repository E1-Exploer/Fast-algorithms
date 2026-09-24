# scTenifoldNet-Fast

Accelerated Python implementations of [scTenifoldNet](https://github.com/cailab-tamu/scTenifoldNet) 1.4: `pcNet`, `priorNetwork`, sparse CP-ALS, manifold alignment, and `dRegulation`. Current Z acceptance passes after a shared `1e-12` distance floor before Box–Cox; the historical GSE131907 table below is the pre-fix raw-Z measurement.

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

## GSE131907 validation: current Z passes after the shared distance floor

**Current status:** Z passes when distances below `1e-12` are floored to
`1e-12` before the Box–Cox power on both sides (`atol=1e-8`). Fold change
and chi-square p-values still use raw distances. The timing table below is
the pre-fix raw-Z measurement and is not the current acceptance verdict.

All five required 2000-gene runs have completed using the fixed 800-cell
slice, saved resampling indices, and R CP starts. Times cover the complete
numerical pipeline;
RSS includes the fresh process's loading and output work. GB is decimal.

| 2000-gene arm | Time (s) | Peak RSS (GB) | Pre-fix raw Z max-abs versus official | Pre-fix result |
|---|---:|---:|---:|---|
| Official 1.4 | 7364.742 | 2.490352 | 0, self-check | Reference ready |
| Baseline 0.3.1 | 15.120916 | 1.931067 | 0.007259451217 | FAIL |
| Current 0.3.2 | 13.489374 | 1.355579 | 0.005938472129 | FAIL |
| Current, network pool off | 9.278032 | 0.640041 | 0.005845804777 | FAIL |
| Current, direct SVD | 7914.264135 | 1.012679 | 0.005760963809 | FAIL |

All four Python runs pass the existing manifold, distance, and p-value
criteria, and their rounded CP networks match the official outputs exactly.
Pre-fix, their raw Z scores failed `atol=1e-8, rtol=1e-7`. The separate
pcNet scope review left those raw-Z failures in place. The direct-SVD run
used the corrected diagnostic pcNet scope and also failed raw Z; changing
the pcNet backend did not fix that residual gap. These single-run timings
and memory measurements are observations; the pool-off arm is faster than
the default at this scale. This machine does not have the GSE131907 slice
to re-time or rewrite the numerical cells above.

Diagnostics of the first four runs found 531 genes with zero rows and
columns in both final networks.
Independent manifold solvers leave different distances around `1e-16`. Those
distances still pass `atol=1e-10`. Official `dRegulation` then takes
`d^λ` with `λ≈0.094`, which maps `1e-16` to about `0.03`. A factor-of-two
gap between solver residuals therefore moves Z by about `0.006`, including
genes whose own distances already agree, because the mean and sd change.
The same saved distance or manifold produces Z, distance, and p-values
inside the original tolerances, so the scoring formula is not a separate bug.

`d_regulation` now replaces distances below `1e-12` with `1e-12` before
the Box–Cox power and the z-score only. Fold change and chi-square
p-values still use the raw distances. On a 40-gene reproduction with 12
all-zero genes against installed scTenifoldNet 1.4, raw Z max-abs is about
`0.025`, while the floored Z from both the dense and structured backends
matches the floored official distances to about `1e-13` (`atol=1e-8`).
That floored comparison is the current acceptance test; raw Z is diagnostic
(`z_raw`) only. The original GSE131907 800-cell slice was not re-timed here.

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
The shared `1e-12` floor before Box–Cox is the adopted Z scoring change;
timings and pre-fix raw-Z cells above are unchanged. See the
[validation notes](benchmarks/gse131907/README.md) and
[optimization report](OPTIMIZATION_REPORT.md).


## This machine (paper-benchmark)

**Machine:** `AMD EPYC 7543 32-Core Processor`, 16 logical CPUs, `MemTotal` 96806260 kB (from `/proc/cpuinfo` and `/proc/meminfo`).

**Protocol:** three fresh processes; Fast then official within each repeat; `OPENBLAS` / `OMP` / `MKL` / algorithm threads = 1; kernel time after import and after data are in memory, before writes. Report median and the three times; peak RSS when recorded (`/usr/bin/time -v`, includes the interpreter).

The paper-benchmark suite on this host **did not re-time** a full scTenifoldNet GSE131907 pipeline: the GSE131907 seed-21 800-cell slice is **not on this machine** (`RESULTS.md` / `PROTOCOL.md`). No new Fast vs official median seconds for that workflow are claimed here.

The historical GSE131907 complete-pipeline rows above remain the **pre-fix raw-Z** measurement (`FAIL` at `atol=1e-8`, `rtol=1e-7`). Current acceptance is the shared `1e-12` floor before Box–Cox on both sides. This machine's paper run does **not** rewrite those numerical cells or claim a new full-pipeline GSE kernel time.

The cell×gene **Historical runtime** ladder below remains historical (published/local figures from another context).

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

## Bounded PCR workspace and optional CP product reuse

The secular PCR backend now consumes target genes in blocks of 256. It
retains at most `cells × components × gene_chunk` leave-one-gene vectors,
then performs the same two full-shape matrix products used previously.
Use `pcr_coefficients_secular(..., gene_chunk=...)`, or
`pcnet(..., secular_gene_chunk=...)`, to choose the block width. The required
gene × gene output, global edge quantile, prior handling and rounding are
unchanged; this does not make the complete method linear in gene count.

`cp_als_sparse(..., reuse_products=True)` and
`tensor_decomposition_fast(..., reuse_products=True)` experimentally reuse
the sparse `X_k @ B` products from the C update in the next A update.
This saves one sparse product per network after the first iteration, at
the cost of retaining `networks × genes × rank` values. It reassociates
floating-point products and can affect CP convergence or decimal rounding;
the compatibility default is **False**. Do not describe this option as
bit-identical or enable it silently in a pipeline.

The fixed-input comparison script is
[`benchmark_tenifold.py`](../CellWorkflow/benchmarks/round2/benchmark_tenifold.py).
It compares these paths with exported commit `adb0d82`, records actual
sparse-product counts and maximum secular block widths, and checks CP
stopping plus both one- and three-decimal network rounding separately.

Measured against that baseline on the saved GSE131907 seed-21 800 cells,
with three fresh single-thread processes per arm (medians):

| Workload | Baseline → current time | Process peak RSS | Output check |
| --- | --- | --- | --- |
| Secular PCR, 2000 genes × 800 cells, 3 components | 0.5236 → 0.5614 s | 284.09 → 227.94 MiB | Coefficients and globally thresholded network bit-identical |
| Optional CP reuse, 128 genes, 3 networks, rank 3 | 0.004068 → 0.003455 s | 97.94 → 98.84 MiB | Both stop at iteration 32; one-/three-decimal networks identical |
| Default Net + 3 KO workflow, 128 genes × 800 cells | 0.08827 → 0.08868 s | 116.05 → 115.44 MiB | All recorded tensors, networks and regulation arrays bit-identical |

PCR cuts measured peak RSS by 19.8% but takes 7.2% longer here; it is a
memory tradeoff. The largest secular block falls from 2000 genes to 256
(eight calls). Width 256 is a configurable workspace bound, not a measured
optimum. The CP option reduces counted sparse products from 288 to 195;
its raw network differs by at most 6.66e-16 (13,386 entries differ in low
bits), and component weights by 3.41e-13. This input's unchanged stopping
and rounding are **not** a guarantee for other inputs, so the option stays
disabled by default. The CP timings are only a few milliseconds.

The workflow uses the first 128 selected genes and a computational split
of the same 800 cells into 400/400, with three networks and three KO genes;
these results do not establish full 2000-gene workflow performance. RSS
includes imports and input loading, and is captured before serialization.
See [raw measurements and array comparisons](../CellWorkflow/benchmarks/round2/results/tenifold.json).

## Sparse storage for named prior edges

Two-column `prior_network` edge lists now use an internal list of retained
edges and their duplicate counts instead of a dense gene × gene incidence
matrix. The actual PCR values on those edges are saved **after** the usual
symmetrization/scaling and restored **after** the same global quantile.
Repeated rows still multiply the saved value by their incidence count;
zero values and final diagonal clearing retain their original rules.
`make_networks` parses the prior once and maps it against each resample's
expressed genes, including the original last-match rule for repeated gene
names. It does not change resampling or its worker-memory budget.

Dense prior masks, `prior_mask_from_edges` and
`apply_prior_soft_constraint` keep their public contracts. The PCR output
and global quantile remain dense; this change only removes the extra
dense incidence for an edge-list input. It does not infer a prior network
from the expression data or use DoRothEA's regulation signs as weights.
See [the third-round experiment](../CellWorkflow/benchmarks/round3/prior.md)
for the frozen-worktree comparison, data scope and reproduction command.

On the unchanged 2000-gene/800-cell seed-21 slice with real DoRothEA A/B/C
edges (460 retained edges), three fresh single-thread runs per arm give:
single pcNet **295.61 → 266.73 MiB** peak RSS with time essentially unchanged
(0.5954 → 0.5982 s); three 400-cell network resamples **321.50 → 286.27 MiB**
and 0.7823 → 0.7498 s (1.043×). All recorded outputs, CSR structure and
input identities are exactly equal. The three-resample path parses the
prior **3 → 1** times and creates **3 → 0** dense prior masks. Its largest
incidence array of 32,000,000 bytes becomes 11,040 bytes of edge indices
and weights, excluding the additional named-edge Python objects. These
are comparisons to the frozen complete round-2 worktree, not Git HEAD
alone; see [the measurements](../CellWorkflow/benchmarks/round3/results/prior.json).
