# CellChat-Fast

The arithmetic inside CellChat 2.2 `computeCommunProb` — same answers, less coffee break.

## How we go faster

### Trick

- Batched Hill, complex geometric means, cofactors, population outer products, `P.spatial`
- Exact 1-NN region distances (same *estimator* as Annoy k=1, different implementation)
- **0.3.0**: cache-sized bootstrap integer counts — no full 4D probability cube
- **0.3.1**: fused-triMean + boot-parallel `cluster_means` (`os.cpu_count()`); R 4.x `sample.int` still serial
- **0.3.2**: summarize only required genes; reuse gene and complex lookups;
  partition owned quantile buffers in place; share a working-memory budget
  across threads and write directly into preallocated outputs.

### GSE131907 results: 0.3.1 → 0.3.2

The same saved real-data slices, 800 sampled cells, cluster labels, LR pairs,
normalization and 100 permutations were used for both versions. Each arm was
measured once. Time covers communication-probability computation; peak RSS
covers the entire fresh process, including runtime and data loading.

| Genes × cells | Old → new time | Speedup | Old → new peak RSS |
|---|---:|---:|---:|
| 2,000 × 800 | 2.756 → 0.191 s | **14.44×** | 0.955 → 0.080 GB |
| 10,000 × 800 | 136.872 → 0.314 s | **435.71×** | 1.223 → 0.337 GB |

The new version summarizes 35 and 364 required genes, respectively, while
retaining all 32 and 430 LR pairs. The large speedup also reflects repeated
gene-dictionary construction in the old cofactor path; it should not be
extrapolated to other datasets or the complete CellChat analysis workflow.

Complete probability and p-value arrays match 0.3.1 exactly. Against official
CellChat 2.2.0.9001, probability max-abs is 1.39e-17 and p-values match exactly.
All 14 official/baseline/optimized/ablation runs completed. The full Python/R
test suite passed **30 tests with no skips**. Single-run timing differences,
including cases where disabling a tile is slightly faster, are recorded in
[`OPTIMIZATION_REPORT.md`](OPTIMIZATION_REPORT.md).

### Historical numbers (earlier Linux measurements)

These are separate from the current Mac GSE131907 results above.

| Metric | Value |
|---|---|
| 80 LR expr+Hill vs CellChat R | **27×** |
| 100×500×20 hot kernel v0.2→0.3 | **1.82×** |
| Kernel / full-pipeline peak RSS | **-85.7% / -85.0%** |
| Prob/Pval vs frozen 0.2.0 | error **0** |

## Vs the original

| | Original CellChat | This repo |
|---|---|---|
| Estimators P1–P4 / Hill / p-values | `computeCommunProb` | **Same** (golden-tested) |
| Object model | S4 CellChat + DB | **Not** S4 — functional API |
| L/R database walk | Built-in | You pass gene index / name lists |
| Bootstrap RNG | R 4.x `set.seed` + global `sample.int` without replacement | Reproduces R's MT + Rejection sequence for the same integer seed |
| Spatial 1-NN | Annoy (can approximate) | **Exact** pairwise min; noisy clouds can disagree with Annoy |
| Contact-dependent L–R | Rewrites `P.spatial` in-object | Caller passes `spatial * adj_contact` |
| Full CellChat workflow | Complete | **Communication-probability kernels only** |

---

## Installation

Python ≥ 3.10. From this folder:

```bash
python -m pip install -e ".[test]"
python -m pytest
```

For the R comparisons, install R + official CellChat and put `Rscript` on `PATH`,
or set `CELLCHATFAST_RSCRIPT`. `CELLCHATFAST_TEST_TMP` selects a writable test
directory. Skipping tests when R is absent does not count as a passed R comparison.

## Usage

```python
from cellchatfast import commun_prob, commun_prob_simple, spatial_kernel
out = commun_prob_simple(expression, labels, ligand_genes, receptor_genes, gene_names, n_boot=100, seed=1)
```

Normalize and scale expression before calling this package. To compare against
official `computeCommunProb`, save the same `data / max(data)` input for every
implementation. Required-gene selection takes place after that shared scaling;
the package does not rescale the selected rows.

`cluster_means`, `commun_prob_simple` and `commun_prob` accept
`working_memory_mb=128.0` (MiB). This is the gather/quantile workspace shared
across threads. It excludes inputs, full observed/bootstrap summaries,
ligand/receptor bootstrap arrays, scoring arrays, labels and runtime overhead.
A single gene/label vector is the minimum block, so this is not a hard cap on
process RSS. Use `CELLCHATFAST_BOOT_WORKERS` or `EPAB_FAST_N_JOBS` to set a thread
limit; the available workspace may reduce the actual worker count further.

## Reproduce the real-data validation

See [`benchmarks/gse131907/README.md`](benchmarks/gse131907/README.md).
The workflow saves one seed-21 GSE131907 sample and shared clustering, verifies
that the NPZ and RDS expression values are identical, then runs official R,
the archived 0.3.1 baseline, 0.3.2 and four ablations sequentially. Algorithm
permutations use seed 1 and 100 iterations. Full probability and p-value arrays
are compared element by element.

Raw data, saved slices, local environments and full result arrays are not
included in the repository. The optimization report contains the measured
results; synthetic regression tests are used only for numerical edge cases.

Cite Jin / Liu / Yuan et al. (CellChat). Deep dive: `OPTIMIZATION_REPORT.md`.
