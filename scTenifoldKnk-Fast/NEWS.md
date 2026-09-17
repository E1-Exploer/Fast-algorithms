# scTenifoldKnk-Fast 0.2.1

- `make_networks` pre-draws cell indices then runs nets on `os.cpu_count()`
  workers (`make_networks_threadpool_workers`). Each worker pins BLAS to 1.
  Never a hardcoded 8. `SCTENIFOLDKNK_NET_JOBS` overrides.
- `sc_tenifold_knk_many` scores independent knockouts on `os.cpu_count()`
  workers (`knockout_threadpool_workers`). `SCTENIFOLDKNK_KO_JOBS` overrides.
- Threaded vs serial 4-net CSR embedding is bitwise identical. Multi-KO
  distances match after sign alignment (`<1e-10`).
- Medium 200×100, 8 nets × 50 cells, 1 KO vs frozen 0.2.0: 0.312→0.142 s
  (**2.20×**); WT/KO max abs `0`; distance `5.77×10⁻¹⁶`.

# scTenifoldKnk-Fast 0.2.0

- Sparse CSR `make_networks`: keep quantile-sparse pcNet factors instead of
  a dense `n_genes × n_genes` buffer per subsample. Values match 0.1.0
  exactly (`as_dense=True` restores the old layout).
- Cached structured manifold matvec: degree terms `X.sum(0)` / `Y.sum(0)`
  are invariants and are no longer rebuilt on every ARPACK multiply.
- `sc_tenifold_knk_many`: rebuild the WT tensor once, then score many
  knockouts. Each gene matches a single `sc_tenifold_knk` call after
  eigenvector sign alignment.
- 11 tests passed; WT/KO max abs `0`; manifold after sign flip `<2.2e-14`.
- Single-KO warm medians (secular pcNet): 120 genes **1.30×**, 200 genes
  **1.57×**; 8-KO batch at 200 genes **4.68×**.

# scTenifoldKnk-Fast 0.1.0

- Pipeline wrapper for scTenifoldKnk 1.1 on scTenifoldNet-Fast kernels.
- Vectorized `strictDirection` and row-zero virtual knockout.
- `make_networks` reuses secular / leave-one-out `pcNet`; does not
  reimplement PCR.
- Golden tests against scTenifoldKnk 1.1 and scTenifoldNet 1.4.
