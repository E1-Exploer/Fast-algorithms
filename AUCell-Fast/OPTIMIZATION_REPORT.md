# AUCell-Fast optimization report

## Iteration 0.2.1: host-core Numba / tile pools

### Change

`aucell_thread_count()` / `AUCELLFAST_NUM_THREADS` binds Numba once
(`_NUMBA_BOUND`). NumPy tiles cells on a host-core pool. Ranking splits
cells only if `n_cells ≥ 256`. Never a hardcoded 8. Numba remains optional.

### Validation

- 10 tests passed.
- Kernel 800×1000×150×25 vs frozen 0.2.0: max abs **0** (parity on a
  2–4 ms kernel).

## 0.2.0 iteration-v2: fused exact recovery AUC

### Reference defect (unchanged estimator)

`pyscenic.aucell.aucell4r` / ctxcore `auc2d` loops regulons and cells into
`weighted_auc1d`. With 0-based ranks the 1-D step is exactly

    sum_g w_g * max(cutoff − rank_g, 0) / ((cutoff + 1) * sum w)

`cutoff = round(auc_threshold * n_genes) - 1`.

### v1 (0.1.0)

One padded gather built a dense `(n_cells, n_regulons, max_k)` float64
tensor, then `clip` + `einsum`. Algebra matches ctxcore; cost and peak
RSS scale as `O(n_cells · n_reg · max_k)` memory traffic.

### v2 algorithm change

1. **Numba fused kernel (default `backend='auto'` when Numba is present).**
   For each cell × regulon, stream gene indices and accumulate
   `w * max(cutoff − rank, 0)` in registers. Same arithmetic; no 3-D
   gather. Complexity remains `O(n_cells · Σ|regulon|)`, but memory
   traffic drops from writing/reading the full padded cube to reading
   ranks by index only.
2. **Chunked NumPy fallback (`backend='numpy'`).** Same padded algebra as
   0.1.0, tiled over cells so gather workspace stays near ~64 MiB.
   Padding weights are already 0, so the explicit pad mask multiply is
   omitted without changing results.

Equivalence: unit-weight and ctxcore golden paths give max abs `0` versus
frozen 0.1.0 and ctxcore `aucs`. Weighted float sums may differ by one
ulp across reduction orders (`< 1e-15`).

### Validation

Environment: Python 3.12, NumPy 2.4.6, Numba (ctxcore 0.2.0 stack),
`OMP_NUM_THREADS=8`, `OPENBLAS_NUM_THREADS=1`.

`pytest -q`: **9 passed** (cutoff, formula, ctxcore, overlap, ranking,
numba↔numpy variable lengths, chunk invariance, pathological cutoffs).

### Performance (this machine, seed 21, warm 3-run median)

| Size | v1 | v2 | ctxcore | v1→v2 | ctx→v2 | max abs v1/v2 |
|---|---:|---:|---:|---:|---:|---:|
| 200×400×40×15 | 0.00126 s | 0.00050 s | 0.0114 s | 2.53× | 23× | 0 |
| 500×800×80×20 | 0.00731 s | 0.00117 s | 0.0568 s | 6.26× | 49× | 0 |
| 800×1000×150×25 | 0.0246 s | 0.00232 s | 0.175 s | 10.6× | 75× | 0 |
| 2000×2000×300×40 | 0.192 s | 0.0119 s | 2.11 s | 16.2× | 178× | 0 |

Fresh-process peak RSS (2000×2000×300×40, 3 scored calls): v1 **702 MB**,
v2 **229 MB**.

End-to-end (rank + score, warm median):

| Size | v1 | v2 | v1→v2 |
|---|---:|---:|---:|
| 800×1000×150×25 | 75.9 ms | 56.0 ms | 1.36× |
| 2000×2000×300×40 | 489 ms | 310 ms | 1.58× |

Cold process (import + first Numba compile + one 800×1000×150×25 score):
~0.63–0.68 s wall. Subsequent warm calls use the Numba cache.

### Limitations

- Not a loom/CLI wrapper.
- Ranking shuffle may differ from pandas `sample`; compare AUC on a
  shared rank matrix.
- Numba is optional; without it the chunked NumPy path is used (memory
  win, smaller speed win than Numba).

## Context (0.1.0)

After verifying Arboreto-Fast 0.1.0. pySCENIC / ctxcore are installed.
MAGIC / inferCNV are not.

## Reference defect

`pyscenic.aucell.aucell4r` loops regulons. Each call hits
`ctxcore.recovery.auc2d`, a Python loop over cells into
`weighted_auc1d` (sort + cumsum of hits below the cutoff).

The weighted recovery AUC with 0-based ranks is exactly

    sum_g w_g * max(cutoff − rank_g, 0) / ((cutoff + 1) * sum w)

`cutoff = round(auc_threshold * n_genes) - 1`.

## Algorithm change (0.1.0)

Gather `ranks[:, genes]` for every regulon (padded), clip
`cutoff - rank`, multiply by weights, sum. No per-cell sort.

## Validation (0.1.0)

ctxcore / pySCENIC on this machine. `pytest`: 6 passed.

| Pair | Max abs |
|---|---:|
| cutoff vs ctxcore | `0` |
| AUC vs ctxcore `aucs` | `0` |

## Performance (0.1.0)

Warmed ctxcore (numba already compiled):

| Size | Batched | ctxcore loop | Speedup |
|---|---:|---:|---:|
| 200 × 400 × 40 × 15 | 0.0017 s | 0.012 s | **7.1×** |
| 500 × 800 × 80 × 20 | 0.011 s | 0.062 s | **5.7×** |
| 800 × 1000 × 150 × 25 | 0.030 s | 0.186 s | **6.2×** |

## Limitations (0.1.0)

Not a loom/CLI wrapper. Ranking shuffle may differ from pandas
`sample`; pass a shared rank matrix to compare AUCs.
