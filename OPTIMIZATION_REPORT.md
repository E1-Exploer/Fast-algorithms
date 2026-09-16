# scTenifoldKnk-Fast optimization report

## Iteration 0.2.1: host-core network and knockout pools

### Change

`make_networks` pre-draws every subsample (same RNG order as the serial
loop) and runs independent pcNet jobs on `os.cpu_count()` workers
(`make_networks_threadpool_workers`; `SCTENIFOLDKNK_NET_JOBS`). Each
worker pins BLAS to 1. GPU pcNet stays serial. `sc_tenifold_knk_many`
scores knockouts on `os.cpu_count()` (`knockout_threadpool_workers`).
Never a hardcoded 8.

Optional `td_init=` forwards a shared CP factor triple into
`tensor_decomposition_fast` so official-vs-Fast packs can replay R
`rnorm` init without changing the default seed path.

### Validation

- 15 tests passed (threaded nets bitwise vs serial; multi-KO sign-aligned).
- Medium 200×100, 8 nets × 50 cells, 1 KO vs frozen 0.2.0: 0.3119→0.1419 s
  (**2.20×**); WT/KO max abs **0**; distance **5.77×10⁻¹⁶**.

## Iteration v2: sparse networks + cached manifold (0.2.0)

### Amdahl audit

On a 300-gene / 10-network toy with the Net `dense` manifold forced, the
pipeline spent ~46% in manifold alignment, ~25% in CP-ALS, and ~23% in
`make_networks`. With the package default `manifold_backend='auto'`, Net
already switches to structured ARPACK near `n≈250`, so the remaining Knk
levers are:

1. stop densifying quantile-sparse pcNet factors before CP;
2. cache the exact Laplacian degree terms inside the structured matvec;
3. reuse one WT tensor across many knockouts (the real Knk workload).

Newton / secular PCR was **not** touched.

### Exact rewrites

- `make_networks` embeds each subsample into a `scipy.sparse.csr_matrix`.
  Nonzero values equal the 0.1.0 dense embedding (`max abs 0`). CP-ALS
  already converted dense nets to CSR internally, so the tensor path is
  algebraically unchanged.
- `manifold_alignment_knk` builds the same joint Laplacian operator as
  Net's structured path, but computes `X.sum(0)` / `Y.sum(0)` once.
  `auto` prefers this path for `n >= 64` (Net still prefers dense until
  ~250). `backend='dense'|'net'` remains available.
- `sc_tenifold_knk_many` runs CPM → networks → CP → direction/transpose
  once, then row-KO + manifold + `dRegulation` per gene.

### Validation

- 11 tests passed (direction, sparse/dense equality, cached manifold,
  multi-KO, R goldens for direction/CPM/pcNet/KO/manifold/dRegulation).
- Frozen 0.1.0 pipeline vs 0.2.0: WT/KO `0`; sign-aligned manifold
  `<2.2×10⁻¹⁴`; regulation distances `<1.1×10⁻¹⁵`.

### Fair benchmark

Fixed seed 21 (data) / 1 (pipeline), float64, OMP=8, OpenBLAS=1:

| Workload | 0.1.0 | 0.2.0 | Result |
|---|---:|---:|---:|
| Single KO 120×80, 5×40 | 0.071926 s | 0.055203 s | 1.30× |
| Single KO 200×100, 8×50 | 0.164286 s | 0.104428 s | **1.57×** |
| Single KO 300×120, 10×60 | 0.203720 s | 0.192769 s | 1.06× |
| 8 KO batch @ 200 genes | 1.176301 s | 0.251158 s | **4.68×** |
| Peak RSS 300×120 / 10 nets | 117,860 KiB | 110,552 KiB | −6.2% |

Publication rests on the single-KO **1.57×** mid-size win and the
multi-KO **4.68×** shared-tensor API. The 300-gene case is already past
Net's structured threshold, so residual gain is mostly CSR traffic.

Raw numbers: `benchmarks/iteration_v2_results.txt`.

## Context

RESUME next item after WGCNA-Fast. scTenifoldKnk 1.1 is a wrapper around
scTenifoldNet 1.4 plus `strictDirection` and a row knockout. Secular
pcNet, sparse CP-ALS, structured manifold, and `dRegulation` are already
in `sctenifoldfast` 0.2.0 and are **not** rewritten here.

Reference: `/root/data/conda_envs/NMU_Doctor_F_r453` packages
scTenifoldKnk 1.1 and scTenifoldNet 1.4 (functions deparsed).

## Reference pipeline

1. optional `scQC`
2. CPM (`X / colSums × 1e6`)
3. `set.seed(1); makeNetworks` — sample cells with replacement, `pcNet`
4. `set.seed(1); tensorDecomposition`
5. `strictDirection(WT, nc_lambda)` (default λ = 0 → identity)
6. `diag(WT) ← 0`; `WT ← t(WT)`
7. `KO ← WT`; `KO[gKO, ] ← 0`
8. `manifoldAlignment(WT, KO, d = ma_nDim)` (default d = 2)
9. `dRegulation`

## Algorithm / implementation changes (0.1.0)

- `strictDirection`: boolean mask `|X| < |Xᵀ|` instead of R's element
  assignment. Ties kept (strict `<`).
- Knockout: one row write.
- `makeNetworks`: same drop-zero-gene / re-embed-as-zeros layout, but
  each subsample calls Fast `pcNet` (secular by default when
  `n_cells ≪ n_genes`).
- QC uses `stats::fivenum`-style hinges; default pipeline tests set
  `qc=False` so lib-size 1000 does not empty synthetic matrices.

Sampling `sample.int(..., replace=TRUE)` after `set.seed(1)` is **not**
bit-identical to NumPy. Replay R draws with `cell_indices`. Independent
CP init is the same caveat as scTenifoldNet-Fast.

## Validation (0.1.0)

| Comparison | Max abs |
|---|---:|
| `strictDirection` vs `scTenifoldKnk:::strictDirection` | `< 10⁻¹²` |
| CPM vs `cpmNormalization` | `< 10⁻⁸` |
| Fast secular `pcNet` vs 1.4 RSpectra on a fixed 16-gene subsample | `< 5×10⁻¹²` |
| direction + transpose + KO vs 1.1 | `< 10⁻¹⁵` |
| manifold after KO, symmetric 14-gene, d=2 | `< 10⁻⁸` |
| `dRegulation` distances | `10⁻¹⁰` |

## Performance (0.1.0)

36 genes × 45 cells, 3 networks × 28 cells, `nComp=3`, `q=0.8`:

- R `makeNetworks` (nCores=1): 0.074 s
- Fast secular: 0.011 s (**6.4×**)

80 × 60, 3 × 40 cells: 0.131 s → 0.019 s (**7.0×**).

## Limitations

- Full end-to-end bit match to `scTenifoldKnk()` requires R's `sample`
  and `set.seed(1); rnorm` CP factors. Downstream of a shared network
  the Knk-specific steps match as above.
- Manifold eigenvectors have arbitrary sign; compare after alignment.
- Does not reimplement `plotKO`.
