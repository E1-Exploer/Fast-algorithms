# CellChat-Fast 0.3.2

- Probability entry points select the required ligand, receptor, complex and
  cofactor gene rows before permutation summaries. Expression scaling is not
  changed; inputs keep their existing normalization.
- Cluster summaries partition owned gather buffers in place, tile both genes
  and permutations, and write directly into disjoint preallocated outputs.
  `working_memory_mb=128.0` shares a workspace budget across workers instead of
  allocating the same budget to every worker. Inputs, returned arrays and
  permutation labels are additional memory; one gene/label vector is the
  minimum block.
- Expression plans resolve gene names once and reuse identical ordered
  subunit reductions within each permutation. Numeric values are never cached
  across permutations. Bootstrap expression arrays are allocated once.
- The R random sequence, triMean definition, arithmetic order of subunit
  reductions and strict bootstrap comparison remain unchanged.
- R comparison tests discover `Rscript` on PATH or via `CELLCHATFAST_RSCRIPT`;
  `CELLCHATFAST_TEST_TMP` selects a writable scratch directory. The comparisons
  themselves are retained.
- Fixed GSE131907 slices (2,000/10,000 genes, the same 800 cells) completed all
  14 official/baseline/optimized/ablation runs. Outputs match 0.3.1 exactly;
  official probability max-abs is 1.39e-17 and p-values match exactly.
  Full Python/R regression tests: 30 passed, no skips. Single-run timing and
  whole-process memory measurements are documented in OPTIMIZATION_REPORT.md.

# CellChat-Fast 0.3.1

- Version bump marking the fused-triMean + boot-parallel `cluster_means`
  so testers can distinguish it from 0.3.0. The CellChat quantile
  definition is unchanged (mean of 0.25, 0.5, 0.5, 0.75).
- `cluster_means` gathers cells by argsort and fuses cluster `triMean`
  (no per-cluster boolean-mask copies). `sample.int` permutations are
  still drawn serially with the R 4.x MT port; only the triMean work
  is parallelized along the bootstrap axis (`ThreadPool`,
  `os.cpu_count()` workers).

# CellChat-Fast 0.3.0

- `cluster_means` now draws the same global cell index permutations as
  CellChat 2.2 `computeCommunProb`: `set.seed(seed.use)` then
  `replicate(nboot, sample.int(nC, size = nC))` (without replacement,
  R 4.x Mersenne-Twister + Rejection `sample.kind`). NumPy
  `Generator.permutation` is no longer used for this step.
- Iteration-v2 kernel: bootstrap probabilities are now reduced in
  cache-sized boot tiles instead of materializing the complete
  `(n_boot, n_lr, n_cluster, n_cluster)` cube.
- The estimator and strict `P_boot - P_obs > 0` comparison are unchanged;
  frozen-0.2.0 randomized regression has maximum absolute error `0`.
- At 100 bootstraps × 500 LR × 20 clusters, warm median runtime improved
  from 0.1990 s to 0.1096 s (1.82×), while peak RSS fell from 683,948 KiB
  to 98,004 KiB (85.7%).
- The full cluster-summary + probability pipeline at 1000 genes × 1000
  cells × 20 clusters retained similar runtime (4.06 vs 3.99 s) but reduced
  peak RSS from 687,760 KiB to 103,336 KiB (85.0%).
- Added chunk-invariance, frozen-v1, modifier, zero-input, and validation
  regression tests plus R `set.seed`/`sample.int` goldens; 16 tests pass.

# CellChat-Fast 0.2.0

- Complexes: `computeExpr_LR` / `computeExpr_complex` geometric mean.
- Cofactors: coreceptor prod(1+x), agonist prod(1+Hill), antagonist
  prod(Kh^n / (Kh^n + x^n)).
- Spatial: `P.spatial = 1/d` kernel and exact 1-NN region distance
  (CellChat 2.2 uses Annoy k=1 in a sample x i x j loop).
- `compose_prob` / `bootstrap_pvalues` now include P2/P3/P4/spatial.
- Golden tests against local CellChat 2.2.0.9001.

# CellChat-Fast 0.1.0

- Batched Hill `P1` and bootstrap p-values for the simple
  `computeCommunProb` path (single-gene L/R, no spatial/cofactors).
- `triMean` matching CellChat 2.2.
- Golden tests against the CellChat Hill formula and an R `crossprod`
  replica of the nLR x nboot loop.
