# scTenifoldNet-Fast 0.3.2

- Z-scores censor manifold distances below `1e-12` before the Box–Cox
  power. Raw distances, fold changes, and chi-square p-values are
  unchanged. This addresses the 531 zero-network-gene failure: solver
  residuals near `1e-16` pass the distance tolerance, and `d^λ` with
  `λ≈0.09` turns the residual gap into a raw Z error above `1e-8`.
  **Current status:** floored Z on both sides passes `atol=1e-8` (40-gene /
  12 all-zero reproduction vs scTenifoldNet 1.4; dense and structured
  match to about `1e-13`). Saved GSE131907 raw-Z rows stay the pre-fix
  measurement and are not rewritten.

- Convert each completed sparse-output network to CSR within its task.
- The default pipeline builds and decomposes one condition at a time and
  releases its intermediate networks before starting the next condition.
  `keep_networks=True` preserves the dense-network return contract.
- Bound concurrent pcNet temporary work with `working_memory_mb=4096`;
  keep the original random draws, backend selection, and BLAS policy.
- Reuse internal network arrays for scaling, quantile filtering, CP output
  rounding, and blocked symmetrization. Keep public prior-filter semantics.
- Cache name sets and reuse already ordered networks in manifold alignment;
  preserve duplicate-name and reordered-input behavior.
- Connect the original R golden tests to the existing portable R helper.
- All five required 2000-gene GSE131907 arms have completed; the complete
  2000/10000-gene validation remains unfinished. At 2000 genes × 800 cells,
  official / baseline / current / pool-off complete times are
  7364.742 / 15.120916 / 13.489374 / 9.278032 s and peak RSS is
  2.490352 / 1.931067 / 1.355579 / 0.640041 GB. The official arm is reference-ready.
- The direct-SVD ablation rerun completed in 7914.264135 s at 1.012678656 GB
  peak RSS. Its pre-fix raw Z max-abs error is 0.00576096380851987, RMSE
  0.0018180327557371998. All four Python arms failed that raw-Z criterion;
  direct SVD does not remove the residual gap. Rounded CP and symmetrized
  networks match the official outputs exactly; complete pcNet errors remain
  diagnostic. Current acceptance uses the shared `1e-12` floor before
  Box–Cox on both sides and passes; those raw-Z cells are not rewritten.
- Saved-output diagnosis of the first four runs attributes the pre-fix Z
  discrepancy to tiny manifold-distance residuals for 531 zero-network genes,
  amplified by the official power transformation. Same-input scoring passes.
  The adopted floor before Box–Cox is the current Z acceptance path; the
  saved raw-Z table remains the pre-fix measurement.
- Correct the documented applicability of a prior-enabled RSpectra pcNet
  tolerance: complete no-prior Rcpp network errors are diagnostic. Preserve
  the original four rows and their separate scope review; the review does
  not rewrite the pre-fix raw-Z failures into floored passes. The fifth
  record uses the corrected scope and still failed raw Z.
- The 10000-gene official arm recorded `severe_timeout` at `pcNet_X_5`:
  process time 30235.278245 s, peak RSS 4.650532864 GB, incomplete reference.
  It does not establish complete accuracy or a speedup ratio.
- All local experiments are stopped at the user's request. The 10000-gene
  baseline was interrupted during `tensorDecomposition_X`, with no completed
  result; this user stop is neither an algorithm failure nor OOM. The other
  three large-scale arms are unfinished. Preserve all completed results and
  use [实验计划.md](实验计划.md) for experiments on another machine.

# scTenifoldNet-Fast 0.3.1

- After cached manifold (0.3.0), Amdahl on the official working point
  (~1000 genes × 500 cells, 10 nets) is ``makeNetworks``: ten independent
  secular pcNets. Gene-chunking one bisection is slower than one SIMD
  pass (measured 0.41×); do not do that by default.
- ``make_networks`` pre-draws cell indices then runs nets on
  ``os.cpu_count()`` workers (``make_networks_threadpool_workers``).
  Each worker pins BLAS to 1 (``threadpoolctl``) so ten secular
  PCR replicates do not oversubscribe OpenBLAS. Never a hardcoded 8.
- Vectorize MASS Box–Cox profile likelihood (same grid / first-max).
- Add ``sc_tenifold_net`` matching 1.4 (``nc_q`` → pcNet quantile
  ``1-nc_q``, CPM, symmetrized tensors).
- Serial-vs-threaded networks max-abs ``6.79e-11``; Box–Cox matches the old loop.
- Threaded ``make_networks`` disables ``auto`` GPU (torch LAPACK
  lazy-init is not thread-safe). ``backend="gpu"`` stays serial.

# scTenifoldNet-Fast 0.3.0

- Cache joint-Laplacian degree terms (`X.sum(0)+n+μ`, `Y.sum(0)+n+μ`)
  inside the structured ARPACK operator. The operator is unchanged;
  each matvec no longer rebuilds two `O(n²)` reductions.
- `manifold_backend='auto'` now prefers structured once `n >= 64`
  (was `n > 250`), matching the measured dense/structured crossover
  after caching.
- Newton / secular PCR was not revisited.
- 14 tests passed; cached matvec equals uncached bitwise; mid-size
  auto embeddings match old dense path after sign alignment
  (`<3e-13`).
- Fair warm medians: structured eigs **2.11×–2.16×** at n=300–400;
  auto at n=200 **3.93×** vs frozen 0.2.0 auto (dense). Peak RSS at
  n=400 dense→structured 133,076→108,032 KiB (−18.8%).

# scTenifoldNet-Fast 0.2.0

- Implement scTenifoldNet 1.4 `priorNetwork` soft constraint (quantile
  filter restore; duplicate edges summed).
- Add structured joint-Laplacian manifold alignment: apply
  `L[u;v]` without allocating `2n × 2n`. Hermitian shortcut when both
  networks are symmetric; otherwise ARPACK `SR`.
- Add vectorized `dRegulation` (MASS Box–Cox grid, χ², BH).
- Golden tests against the installed scTenifoldNet 1.4 package.

# scTenifoldNet-Fast 0.1.0

- Replace per-gene full SVD with a single cell-space Gram and leave-one-out
  rank-1 downdates (secular equation / dense Hermitian eigensolve / GPU batch).
- Add a truncated-SVD reference backend that matches the original PCR definition.
- Add sparse CP-ALS that never materializes the dense gene × gene × network tensor
  and reconstructs only the averaged network.
- Validate coefficient parity against the canonical per-gene SVD on CPU and GPU.
