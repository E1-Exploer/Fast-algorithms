# AUCell-Fast 0.2.1

- Bind Numba `prange` to `os.cpu_count()` (`aucell_thread_count`;
  `AUCELLFAST_NUM_THREADS` overrides). Never a hardcoded 8.
- NumPy fallback tiles cells on a host-core thread pool. Ranking splits
  cells once `n_cells ≥ 256`.
- Medium 800×1000×150×25 kernel vs frozen 0.2.0: max abs `0` (parity
  within noise on a 2–4 ms kernel).

# AUCell-Fast 0.2.0

- Fuse the padded gather into a Numba parallel kernel so the
  `(n_cells, n_regulons, max_k)` float64 tensor is never allocated.
- Keep a chunked NumPy backend (`backend='numpy'`) as exact fallback
  when Numba is missing; cell tiles bound gather workspace (~64 MiB).
- API: optional `backend` / `cell_chunk`; default `auto` prefers Numba.
- Tests: 9 passed; unit-weight path max abs vs ctxcore / frozen v1 is `0`.
- Warm kernel medians (seed 21, OMP=8): v1→v2 **2.53×–16.15×**;
  large-case peak RSS **702 MB → 229 MB**.

# AUCell-Fast 0.1.0

- Closed-form batched recovery AUC matching ctxcore `weighted_auc1d`.
- Padded gather over all regulons; same `derive_rank_cutoff` as ctxcore.
- Golden tests vs local ctxcore `aucs` (max abs `0`).
