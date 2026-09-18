# scTenifoldNet-Fast optimization report

## 0.3.2: bounded construction and sparse intermediate networks

The 0.3.1 pipeline retains both conditions' dense network lists before CP
decomposition. At 10000 genes and the default 10 networks per condition,
those 20 arrays alone require 16000000000 bytes. The previous
`make_networks(as_sparse=True)` also waited for all dense outputs before
converting them. These are allocation calculations, not measured RSS.

Version 0.3.2 converts sparse outputs inside each network task. The default
pipeline finishes and releases one condition before building the next.
The public dense-list default and `keep_networks=True` return types remain
unchanged. CP factors, updates, stopping rules, rounding, and sample indices
are unchanged.

A shared `working_memory_mb=4096` budget limits simultaneous dense pcNet
work using an estimate of the coefficient/quantile and cell-space temporary
arrays. Inputs and retained outputs are outside this estimate, and one job
is always allowed. It is not a hard RSS limit. Reducing concurrency preserves
the backend-selection and BLAS policy that the requested concurrency would
have used, including disabling automatic GPU use for requested net pools.

Scaling, thresholding, rounding, and symmetrization now reuse private arrays.
The quantile still sees every edge, uses the same interpolation, and only
partitions an owned absolute-value buffer. Prior restoration retains its
original multiplication/addition order, including duplicate edge weights.
The public prior-filter function still retains its prior input semantics.

Gene-name sets are constructed once. An identity index reuses the existing
C-contiguous matrix; reordered or repeated indices retain the original
selection behavior. Symmetry checks inspect blocks instead of allocating
two full temporary matrices. The correspondence-weight reduction is left
unchanged because a different summation grouping can change floating-point
results.

New regressions cover allocation lifetime, dense/sparse output contracts,
budget-limited scheduling, prior restoration, duplicate gene names,
read-only inputs, and expression-level numerical equality. Original R
goldens use `RSCRIPT` or PATH through the existing test helper. Test and
GSE131907 benchmark results are recorded by the shared validation run;
historical figures below do not establish 0.3.2 performance.

## 0.3.2 GSE131907 checkpoint: all five 2000-gene runs completed

The complete validation is not finished: all five required 2000-gene arms
have completed, but all four Python arms fail the established final Z criterion.
Local experiments have now stopped at the user's request; the 10000-gene
official reference is incomplete after an observed severe timeout. The fixed
800-cell slice
is used once: saved labels assign 475 cells to X and 325 to Y. Each condition
uses 10 networks, 500 replacement-sampled cells per network, 3 PCs, CP rank 3
with saved R starts, and 30 manifold dimensions. Inputs and parameters are
shared with the official 1.4 wrapper.

| 2000-gene arm | Complete pipeline (s) | Peak RSS (decimal GB) | Execution | Recorded / historical scope-reviewed status | Z max-abs | Z RMSE |
|---|---:|---:|---|---|---:|---:|
| official | 7364.742 | 2.490351616 | OK | OK / OK; reference self-check | 0 | 0 |
| baseline | 15.1209156243 | 1.931067392 | OK | FAIL / FAIL | 0.007259451217 | 0.002337531589 |
| fast_all | 13.4893735447 | 1.355579392 | OK | FAIL / FAIL | 0.005938472129 | 0.001554703465 |
| fast_off_net_pool | 9.2780322097 | 0.640040960 | OK | FAIL / FAIL | 0.005845804777 | 0.001816903367 |
| fast_off_pcnet_backend | 7914.2641347940 | 1.012678656 | OK | FAIL; corrected collector | 0.005760963809 | 0.001818032756 |

Time excludes loading and observation/output writing; peak RSS includes
those operations in the fresh process and its descendants. There is one
completed measurement per arm. The new default reduces observed RSS from
1.9311 to 1.3556 GB and
time from 15.1209 to 13.4894 s versus 0.3.1. The pool-off arm is faster and
uses less memory at this scale; these measurements do not establish a
universal benefit from parallel networks or a passed full-pipeline result.

All four Python arms have exact official agreement for the rounded CP
outputs and their symmetrized forms. Full-array manifold, distance, and
p-value comparisons pass their existing criteria. Z fails the unchanged
`atol=1e-8, rtol=1e-7` criterion in every Python arm, including the baseline.
The official row is a complete, readable reference, not an independent
accuracy test.

The direct-SVD rerun is the fifth formal record. All 20 complete pcNet
networks have diagnostic max-abs error at most `2.9254376698872875e-14`
against the official reference. Its manifold, distance, and p-value max-abs
errors are `1.6639079003510915e-11`, `1.1802191168808207e-14`, and
`6.759648396581497e-12`, respectively, all within the existing criteria.
CP converged after 72 updates for X and 18 for Y; output coverage and gene
order are complete. Its sole validation failure is Z, with max-abs
`0.00576096380851987` and RMSE `0.0018180327557371998`. Direct SVD therefore
does not resolve the final Z discrepancy, despite the smaller pcNet errors.

After the first controller and its children stopped, diagnostics used the
saved outputs without changing the algorithms or formal inputs. Both final
networks have 531 genes with zero rows and columns. Their official distances
are about `0.9e-16` to `1.1e-16`, whereas the new default gives about `0.4e-16`
to `0.8e-16`. Independent eigensolvers produce these rounding residuals.
The shared Box–Cox grid selects exactly `lambda=0.09409409409409397`; raising
such tiny distances to that power yields values around `0.031`. The resulting
centering and scaling amplify the discrepancy into the observed Z errors.

For each of the first four runs' saved distance vectors, Python versus
official R Z errors are only `6.7e-16` to `4.4e-15`. Complete scoring from the
same saved
manifold also passes the original distance, Z, and p-value criteria. Passing
these component comparisons does not override the failed full-pipeline Z
comparison. Baseline and current `dregulation.py` are identical; no proposed
scoring change was adopted, and no distances or nodes were altered.

The original collection used an unsupported transfer of a pcNet `<5e-12`
threshold from a small prior-enabled RSpectra test to full no-prior Rcpp
networks. Its inapplicability was documented before any completed run or
Fast output. The separate scope review retains full network errors as
diagnostics and preserves original criteria/statuses beside reviewed fields.
It removes only that pcNet tolerance reason: the first three Python rows
remain FAIL because Z still exceeds its existing tolerance. The fifth record,
the completed direct-SVD rerun, was collected under the corrected diagnostic
pcNet rule and still fails Z. The original four records are not rewritten.
This is a comparison/reporting correction, not a numerical
algorithm change or a wider replacement threshold.

The first `fast_off_pcnet_backend` arm was interrupted for diagnosis before
completion. Its partial output is retained under `interrupted/`; it is FAIL,
with no complete kernel time, and is neither OOM nor a severe timeout. The
controller's exit was 143. The four completed rows and original report are
preserved as `runs.before-resume.jsonl` and `SUMMARY.before-resume.md` in
the local workspace's `outputs/multi-algorithm-validation/scTenifoldNet/` directory.
That directory also contains `ATTEMPT1_NOTES.md`,
`diagnostics/Z_DIAGNOSIS.md`, and the separate `validation-scope-review/` results.
These local artifacts are not included in the repository; the published
[results summary](../benchmarks/gse131907/RESULTS.md) records the conclusions.

The resumed suite reused those four completed runs and completed the
interrupted direct-backend arm's rerun. No production code, tests, data, or
final-score acceptance tolerance was changed after the diagnosis.

The sixth formal record is the 10000-gene official arm:

| Field | Observed value |
|---|---|
| Execution status | `severe_timeout` |
| Stop reason | `official_same_hotspot_over_two_hours` |
| Last stage | `pcNet_X_5` |
| Recorded process time | 30235.27824504208 s |
| Complete kernel time | Unavailable; the prescribed `wall_s` is `inf` |
| Peak RSS | 4.650532864 GB |
| Return code | -9, following the recorded timeout stop |
| Reference completeness | `manifest.complete=false`; no saved complete arrays or stages |

This is an observed official timeout, not an estimated time or an OOM. The
runner applies the existing rule of more than 7500 s overall and more than
7200 s in the same reported hotspot. The incomplete reference cannot support
a complete 10000-gene accuracy pass or an official/Fast speedup ratio.

The subsequent 10000-gene baseline was stopped at the user's request during
`tensorDecomposition_X`. `stopped-by-user-20260918.json` records
`status=stopped_by_user`, no remaining live processes, and preservation of
completed results. The baseline manifest is incomplete and has no completed
row in `runs.jsonl`; its partial output remains in its original directory.
That user interruption is neither an algorithm failure nor OOM. The remaining
10000-gene new/default and two ablation arms have no completed results.

Local experiments are stopped. The unchanged algorithms and completed
results are retained; larger experiments will run on another machine using
[实验计划.md](实验计划.md) and a new output directory. This report does not claim
final acceptance or a completed 10000-gene comparison.

The measurements below are historical and do not supersede this checkpoint.

## Iteration v3: host-core `make_networks` (0.3.1)

### Amdahl audit

After cached structured manifold (0.3.0), a 1000-gene × 500-cell × 10-net
official-default slice spends almost all Fast time in `makeNetworks`.
Single secular PCR is ~0.15 s; ten sequential nets are ~1.4–1.7 s.
CP-ALS (rank 3, converges in ~6 iters) is ~0.10 s. Manifold `d=30` is
~0.54 s. `dRegulation` is ~0.02 s.

The remaining secular bisection is elementwise NumPy (GIL released, not
a BLAS GEMM). Splitting **one** 1000-gene batch across `os.cpu_count()`
workers made it **slower** (0.41×): smaller SIMD tiles plus pool
overhead. That path stays available as `n_jobs>1` but is **not** the
default.

Newton / safeguarded secular PCR was **not** revisited.

### Exact rewrite

- `make_networks` draws every cell-index replicate first (same RNG
  sequence as a serial loop), then runs pcNet on
  `min(n_net, os.cpu_count())` threads. Never a hardcoded 8.
- Each worker pins BLAS to 1 via `threadpoolctl` so ten concurrent
  `eigh` calls do not oversubscribe OpenBLAS (unlimited 10-way pool
  was 0.30×). GPU `auto` is disabled inside that pool (torch LAPACK
  lazy-init is not thread-safe); `backend="gpu"` stays serial.
- Inner secular stays the 0.3.0 vectorized kernel.
- MASS Box–Cox profile likelihood is the same grid / first-max, now
  broadcast on λ.

### Validation

- 19 tests passed (`PYTHONPATH=src`).
- Serial vs threaded 10-net 1000×500: max abs **6.79×10⁻¹¹**
  (BLAS 16-thread serial vs BLAS-1 workers).
- Box–Cox λ matches the 0.3.0 Python loop exactly.
- Cached manifold / secular-vs-direct tests unchanged.

### Fair benchmark

Host 16 logical cores, OMP bound to `os.cpu_count()`, seed 7,
1000 genes × 500 cells, 10 nets, `q=0.95`, secular backend:

| Workload | 0.3.0 serial nets | 0.3.1 host-core nets | Result |
|---|---:|---:|---:|
| 10-net pcNet | 1.515 s | 1.097 s | **1.38×** |
| 10-net max abs | — | 6.79×10⁻¹¹ | tight |

Raw numbers: `benchmarks/iteration_v031_results.txt`.

Official CRAN scTenifoldNet 1.4 `pcNet(..., useRcpp=TRUE)` on this box:
80×40 0.099 s; 400×200 11.47 s; **1000×500 187 s per net**. Twenty
official nets (X+Y, `nc_nNet=10`) at 1000 genes are ~3.7 ks, so the
Windows pack caps Medium/Large so the official arm can finish.

Live official-vs-Fast 1.4 pipeline (qc=FALSE, official defaults, 16
cores): 400 genes × 500 cells × 10 nets — official **364 s**, Fast
**1.21 s** (**302×**). First pcNet max-abs **7.9×10⁻¹¹**; CP tensors
match at `nDecimal=1` (max-abs **0**).

## Iteration v2: cached structured manifold (0.3.0)

### Amdahl audit

After secular pcNet and sparse CP-ALS, the remaining non-Newton hotspot
inside this package is manifold alignment. The 0.2.0 structured matvec
recomputed `X.sum(0)` and `Y.sum(0)` on every ARPACK multiply. Those
degree contributions are invariants of `(X, Y, μ)`, so the extra traffic
was pure overhead. Independently, `auto` still preferred dense LAPACK
until `n > 250`, even though structured was already faster near
`n ≈ 100` once the N×N Laplacian allocation is avoided.

Newton / safeguarded secular PCR was **not** revisited (already rejected).

### Exact rewrite

- `_structured_operator` caches `scale_x = X.sum(0)+n+μ` and
  `scale_y = Y.sum(0)+n+μ` and passes them into `joint_laplacian_matvec`.
- Optional `scale_x` / `scale_y` arguments keep the public matvec helper
  backward compatible; omitting them recovers the 0.2.0 behaviour.
- `auto` selects structured for `n >= 64` (was `n > 250`).

### Validation

- 14 tests passed.
- Cached matvec equals uncached bitwise (`max abs 0`).
- Structured eigs eigenvalues vs uncached `< 3×10⁻¹²`.
- Mid-size auto vs frozen dense path, sign-aligned coordinates
  `< 3×10⁻¹³`.

### Fair benchmark

OMP=8, OpenBLAS=1, seed 7:

| Workload | 0.2.0 | 0.3.0 | Result |
|---|---:|---:|---:|
| Structured eigs n=300 | 0.0261 s | 0.0121 s | **2.16×** |
| Structured eigs n=400 | 0.0311 s | 0.0147 s | **2.11×** |
| Auto n=120 | 0.0212 s | 0.0095 s | **2.22×** |
| Auto n=200 | 0.0712 s | 0.0181 s | **3.93×** |
| Peak RSS n=400 | 133,076 KiB (dense) | 108,032 KiB (structured) | −18.8% |

Raw numbers: `benchmarks/iteration_v2_results.txt`.

## Context

The previous algorithm-retrieval session finished **CellOracle-Fast**
(GPU/CPU bagging ridge) and only prototyped scTenifoldNet. The remaining
item was `pcNet` + CP decomposition. This round implements those two
kernels with **algorithm-level** changes, not just threads or CUDA.

Reference: scTenifoldNet 1.4 in
`/root/data/conda_envs/NMU_Doctor_F_r453/lib/R/library/scTenifoldNet`.

## Reference algorithm

For each gene `k`, scTenifoldNet:

1. standardizes `t(X)` with R `scale` (mean, sample sd);
2. drops column `k`;
3. computes an economy SVD of the remaining cells × (genes−1) matrix;
4. keeps `nComp` right singular vectors;
5. regresses gene `k` on those components and maps coefficients back.

The compiled `pcNetCoreRcpp` path calls `arma::svd_econ` and therefore
computes **all** singular vectors. `useRcpp=FALSE` uses RSpectra `svds`
and is already several times faster, which shows the bottleneck is the
full SVD, not the R loop.

## Algorithm changes

1. **Leave-one-out Gram.** `G_k = XX^T - x_k x_k^T` is exactly the
   cell-space Gram of the leave-one-out design. Top-`nComp` eigenpairs
   recover the same PCR coefficients (prototype error 3e-15; this
   package <= 1e-14 vs direct SVD).
2. **Secular rank-1 downdate.** One eigendecomposition of `G`, then
   Bunch-Nielsen-Sorensen secular roots of `D - zz^T` for each gene.
   Complexity `O(n^3 + g n r + n^2 g)` instead of `O(g n^2 g)`.
3. **Truncated / GPU leave-one-out** remain available. They are exact
   but asymptotically worse than secular when `n_cells ≪ n_genes`.
4. **Sparse CP-ALS.** Keep CSR+CSC slices; do not allocate
   `g × g × n_net`. Reconstruct only the averaged network
   `A diag(lambda * mean(C)) B^T`.

Sharing one global PCA across genes was rejected: it is a different
estimator.

## Validation

Environment: Python 3.12, NumPy 2.4.6, SciPy 1.16.3, PyTorch 2.9+cu128,
scTenifoldNet 1.4.

`pytest -q` in `/root/data/src/sctenifoldfast`: 5 passed.

80×40 genes×cells, `scaleScores=FALSE`, `nComp=3`:

| Pair | Max absolute difference |
|---|---:|
| Fast direct SVD vs scTenifoldNet Rcpp | 4.9×10⁻¹⁶ |
| Fast direct SVD vs scTenifoldNet RSpectra | 6.9×10⁻¹⁴ |
| Fast secular vs scTenifoldNet RSpectra | 2.6×10⁻¹³ |
| scTenifoldNet RSpectra vs Rcpp | 6.9×10⁻¹⁴ |

## Performance

400 genes × 200 cells, float64, `nComp=3`:

| Method | Seconds | Speedup vs Python full SVD |
|---|---:|---:|
| scTenifoldNet Rcpp, 80×40 on this machine | 8.644 | — |
| Python full SVD (Rcpp-equivalent), 400×200 | 18.935 | 1× |
| Leave-one-out dense eigh | 1.603 | 11.8× |
| Secular rank-1 downdate | 0.156 | 121× |
| GPU batched leave-one-out | 1.979 | 9.6× |

80×40 wall clock in R: Rcpp 8.644 s, RSpectra 0.396 s.
400×200 in R (sequential job): Rcpp 10.286 s, RSpectra 1.566 s.
1000×500 after vectorized secular: secular 5.844 s, GPU LOO 10.661 s,
leave-one-out dense eigh 518.979 s (secular 88.8× vs loo; max abs 1.2e-11).

Sparse CP-ALS vs the same ALS on dense slices (10 networks, 5% density,
rank 5, ≤25 iterations): about 1.7–2.0× and identical networks
(`max abs = 0`). The larger win is memory: no `g² n_net` tensor.

## Limitations

- Secular roots use a safeguarded Newton / Brent solver. Pathological
  clustered spectra can fall back to Brent; coefficients remain exact
  to ~1e-11 on the tested Poisson matrices.
- CP iterate-for-iterate identity with R requires passing R's
  `set.seed(1); rnorm(...)` factor matrices. Independent NumPy init is
  a different random start of the same non-convex ALS.

## 0.2.0 — priorNetwork, manifold, dRegulation

Reference functions deparsed from scTenifoldNet 1.4 on this machine
(same body as the public GitHub copies of `pcNet`, `manifoldAlignment`,
`dRegulation`).

### priorNetwork

1.4 applies the prior **only** when `0 < q < 1`. After scaling it
stores `priorGRN * network`, zeros entries below the quantile, then
`network * (priorGRN == 0) + priorGRN`. That is a mask restore, not a
penalty inside PCR. Fast implements the same algebra after secular PCR.

18 genes × 22 cells, `q=0.8`, three prior edges, Fast secular vs
`pcNet(..., useRcpp=FALSE)`: **max abs 6.4×10⁻¹³**.

### Manifold alignment

1.4 writes `W_X = X + 1` into a dense `2n × 2n` joint graph, then
`RSpectra::eigs(W, 2d, "SR")`. Adding 1 densifies every block.

Algebraically `L = D − A` with `A` the off-diagonal of that `W`.
Column sums (R `colSums`, not row sums) give the degree because `X`
need not be symmetric. The matvec

    (colsum(X)+n+μ)⊙u − Xu − 1ᵀu − μv

matches the dense Laplacian to **5×10⁻¹⁴** on a 16-gene example.

Algorithm change: apply `L` through a `LinearOperator`. Symmetric
`(X, Y)` uses Lanczos (`eigsh`); otherwise non-symmetric ARPACK
(`eigs`, `which="SR"`), same as RSpectra. Auto backend uses dense
LAPACK for `n ≤ 250` and structured ARPACK above that.

| n (shared genes) | Dense | Structured | Speedup | λ max abs |
|---|---:|---:|---:|---:|
| 400, d=12, symmetric | 0.122 s | 0.107 s | 1.14× | 2.4×10⁻¹² |
| 600, d=12, symmetric | 0.331 s | 0.202 s | 1.64× | 4.0×10⁻¹² |
| 400, d=8, non-symmetric | 0.457 s | 0.073 s | 6.25× | 1.9×10⁻¹² |

Memory: 1.4 stores `(2n)²` float64 (n=5000 → ~800 MB). Structured
stores only the two n×n networks.

**Equivalence range.** Eigenvalues (real parts) match. When both
networks are symmetric, embeddings match 1.4 after column sign flips
(16 genes, d=4: max abs `< 10⁻⁸`). When `X` is not symmetric, `L` has
complex conjugate pairs. 1.4 does `Re(eigs$vectors)`; that basis
depends on the ARPACK / LAPACK phase. Distances and `dRegulation` are
then solver-dependent. Documented; not hidden. A correct real
invariant subspace would use `{Re(v), Im(v)}` and would **not** match
1.4 coordinates.

### dRegulation

Vectorized pairwise distances. Box–Cox profile likelihood uses MASS
geometric-mean scaling on `seq(-2, 2, length.out=1000)` excluding 0.
`scale` uses sample sd. χ² and BH match R.

On the symmetric 16-gene alignment: distances `10⁻¹⁰`, z `10⁻⁸`,
p-values `10⁻¹⁰`; Box–Cox λ within `5×10⁻³` of `MASS::boxcox`.

`pytest -q`: **13 passed**.
