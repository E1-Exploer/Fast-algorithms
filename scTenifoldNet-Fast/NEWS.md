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
