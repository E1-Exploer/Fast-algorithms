# scTenifoldNet-Fast optimization report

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
RTX 4090, scTenifoldNet 1.4.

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
