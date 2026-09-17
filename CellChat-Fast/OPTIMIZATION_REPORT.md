# CellChat-Fast optimization report

## Iteration v2: memory-bounded bootstrap reduction (0.3.0)

### Amdahl and memory audit

The 0.2.0 implementation removed the R closure loop but materialized both
the product and Hill probability tensors with shape
`(n_boot, n_lr, n_cluster, n_cluster)`. At 100 bootstraps, 500 LR pairs,
and 20 clusters, one float64 cube is 152.6 MiB and NumPy needs several
simultaneous cube-sized temporaries. The measured process peak was
683,948 KiB. This was the dominant memory term in both the probability
kernel and the complete cluster-summary pipeline.

### Mathematical/kernel rewrite

CellChat's p-value for each LR/cluster pair depends only on the sufficient
integer count

`count = sum_b 1[P_boot(b) - P_observed > 0]`.

Bootstrap slices are independent, so 0.3.0 partitions the bootstrap axis
into cache-sized tiles, computes Hill/P2/P3/P4/spatial factors for one
tile, and immediately accumulates its integer count. Associativity of
integer addition makes this the same estimator; no probability reduction
is reordered. The default targets about one million float64 elements
(~8 MiB) per tile, while `boot_batch_size` permits explicit control.

### Validation

- 11 tests pass, including existing local CellChat 2.2.0.9001 goldens.
- Randomized frozen-0.2.0 comparison over multiple tile sizes: maximum
  absolute probability and p-value error `0`.
- Chunk sizes 1, 2, 7, full bootstrap count, and over-sized chunks agree
  exactly.
- Agonist, antagonist, population, and spatial factors are chunk-invariant.
- Zero observations preserve `Pval[Prob == 0] = 1`; invalid shapes and
  non-positive batch sizes are rejected.

### Fair benchmark

Fixed seed 21; float64; same arrays in one process; median of seven warm
runs. The numbers below were measured with `OMP_NUM_THREADS=8` and BLAS
threads 1 on the Linux GPU box; the gift-pack runner no longer pins to 8
and instead uses this host’s logical core count (`nproc` /
`os.cpu_count()`):

| Workload | 0.2.0 full cube | 0.3.0 tiled | Result |
|---|---:|---:|---:|
| 100 boot × 500 LR × 20 clusters | 0.198986 s | 0.109564 s | 1.82× |
| Peak RSS, separate cold process | 683,948 KiB | 98,004 KiB | 85.7% lower |
| Cold wall-clock median, including import | 0.44 s | 0.37 s | 1.19× |
| Max absolute output error | — | 0 | exact |

For an end-to-end 1000-gene × 1000-cell × 20-cluster, 500-LR,
100-bootstrap run (including cluster triMeans), cold wall-clock medians
were 4.06 s and 3.99 s. That pipeline is cluster-summary bound, but its
peak RSS still fell from 687,760 KiB to 103,336 KiB (85.0%). Publication
therefore passes the significant-memory-reduction criterion independently
of the small full-pipeline timing change.

Reproduce with `benchmarks/bench_iteration_v2.py`; raw results are in
`benchmarks/iteration_v2_results.txt`.

## Context

Phase 2 after CellChat-Fast 0.1.0. Local CellChat is 2.2.0.9001.
MAGIC and inferCNV are not installed; this release extends the
already-installed CellChat path instead of adding those packages.

## Reference defect

`computeCommunProb` (2.2.0.9001):

1. Bootstrap cluster means (already batched).
2. Per L–R pair, `sapply` over `nboot` that rebuilds ligand/receptor
   means (including complexes), Hill `P1`, agonist/antagonist outer
   products, population size, and `P.spatial`.
3. `computeRegionDistance` is a sample × cluster-i × cluster-j loop
   with Annoy `queryKNN(..., k=1)`.

Step 2 is `O(nLR · nboot)` R closures. The arithmetic is outer
products and a Hill function. Step 3 is exact 1-NN plus a 10%
trimmed mean.

## Algorithm change

Assemble L/R (and optional agonist/antagonist) as `(n_lr, n_c)` and
boots as `(n_boot, n_lr, n_c)`, then

    P_obs  = hill(L[:,:,None] * R[:,None,:]) * outer(ago) * outer(ant) * outer(pop) * P.spatial
    P_boot = same broadcast on the boot tensors
    p      = mean(P_boot − P_obs > 0, axis=0)

Complexes use `exp(mean(log(subunits)))` per cluster. Coreceptors
are `prod(1+x)` over cofactor genes. Spatial kernel matches

    d ← d * scale.distance;  diag ← NaN;  P ← 1/d;  P[NA]←0;  diag(P)←max(P)

Region distance replaces Annoy 1-NN with pairwise `min` (same
estimator when Annoy does not approximate).

## Validation

CellChat 2.2.0.9001, NumPy 2.4.6. `pytest`: **8 passed**.

| Pair | Max abs |
|---|---:|
| Hill | `< 10⁻¹²` |
| triMean | `< 10⁻¹⁰` |
| Prob vs R `crossprod` loop | `< 10⁻¹²` |
| Pval vs that loop | `0` |
| `computeExpr_LR` complexes | `< 10⁻¹²` |
| coreceptor / agonist / antagonist | `< 10⁻¹²` |
| `P.spatial` + P1–P4 compose | `< 10⁻¹²` |
| region-distance trimmed mean vs R `mean(, trim=0.1)` | `< 10⁻¹²` |

## Performance

| Workload | Fast | Baseline | Speedup |
|---|---:|---:|---:|
| 80 LR × 8 clusters `computeExpr_LR` + Hill | 0.0015 s | CellChat R 0.041 s | **27×** |
| 80 × 8 compose P1–P4+spatial | 0.0001 s | Python pair loop 0.0008 s | 5.8× |
| 200 × 10 compose | 0.0004 s | 0.0021 s | 4.9× |
| 80 × 8 × 100 boot simple Hill (0.1.0) | 0.007 s | Python loop 0.045 s | 6.4× |

## Limitations

Not an S4 drop-in. Annoy 1-NN
can differ from exact 1-NN on large noisy clouds; the 1-NN
trimmed-mean estimator matches R `mean(, trim=0.1)`. Contact-dependent
L–R pairs need the caller to pass `spatial * adj_contact`.
