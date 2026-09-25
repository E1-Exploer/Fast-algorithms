# Arboreto-Fast

Batch importance for **shared-plan depth-1 ExtraTrees-style stumps** — handy for exploratory GRN ranking. Fast on purpose. Not a silent GENIE3 clone.

## How we go faster

### Trick

Fix a `StumpPlan` (shared root candidate columns + thresholds), then sweep `X` once and accumulate MSE drop for every target. Self-TF outputs stay suppressed.

**0.2.2**: share each tree block's masks and split counts across target
workers; write directly into a single output array. Default target
parallelism now takes effect when `n_targets ≥ 128`; `ARBORETOFAST_JOBS=1`
disables it, and an explicit `n_jobs` overrides the environment setting.
Center each target and compute the same MSE decrease from the two child
means, using one matrix product instead of separate sums and squared sums.
Candidates close enough for rounding to change the winner are recomputed
with the original scalar `np.var` calculation, in their original order.
Selected weights are also recomputed when rounding the mean of a large-offset
target could affect them. The shared plan, estimator, candidate order, and
forbidden-feature rules are retained; floating-point results can correct
earlier versions' choices.

The original scalar `np.var` evaluator is the sole accuracy reference at
`max_abs <= 2e-13`. The old sum/sumsq scalar and frozen Fast 0.2.1 remain
diagnostics, with all differences reported. The fixed-input GSE131907
[validation procedure](benchmarks/gse131907/README.md) preserves the first
attempt and reuses its saved inputs and plan for the revised implementation.

### GSE131907 results for 0.2.2

The second attempt completed all 14 requested runs. The new implementation
and both performance ablations passed the original `np.var` accuracy check.
Each scale used 800 cells, 256 candidate predictors, and the saved shared plan.

| Target genes | Fast 0.2.1 → 0.2.2 kernel seconds | Peak RSS, GB | New max-abs / RMSE vs original scalar |
|---:|---:|---:|---:|
| 2000 | 0.219929 → 0.160503 (1.37×) | 0.0967 → 0.0973 | 5.83e-15 / 8.23e-17 |
| 10000 | 1.053765 → 0.466735 (2.26×) | 0.3054 → 0.2576 | 2.31e-14 / 1.88e-16 |

These are single-run observations. At 2000 targets, disabling the pool was
faster (0.136209 s), and default RSS was slightly higher than the old version.
At 10000 targets, the pool improved time from 0.634743 to 0.466735 s; default
RSS was 15.7% lower than the old version. Frozen 0.2.1 and the old-numerics
ablation still **failed** accuracy, with max-abs errors 0.00566460/0.01856363
at the two scales. The `fast_off_precision_fallback` arm restores the entire
old uncentered sum/sumsq path, so its timing cannot isolate the cost of scalar
fallbacks. See the [complete analysis](OPTIMIZATION_REPORT.md).

### Historical numbers (before 0.2.2)

| Check | Result |
|---|---|
| Default output vs 0.1.0 | **Bit-identical** |
| Fixed-plan batch vs same-plan scalar loop | error `3.7×10⁻¹⁵`, **99.1×** (200×25×60×80) |
| Historical ~280× | **Performance-only** vs a different-RNG sklearn per-target `max_depth=1` loop — **not** an equivalence claim |

## Vs the original

| | arboreto / GENIE3 / GRNBoost2 / sklearn ET | This repo |
|---|---|---|
| Model | Full forest / GBM per target | **`stumps`**: depth-1 shared plan; **`genie3`**: RF regression; **`grnboost2`**: depth-3 SGBM + early stop |
| Exact upstream acceleration? | — | Stumps: no. GENIE3/GRNBoost2: author hyperparameters; LCG ≠ sklearn RNG |
| RNG | Independent stream per target | Stumps: shared plan; ensembles: LCG per target |
| Self-loops | arboreto `clean()` drops self-predictors | Dropped via `forbid` / `clean`-equivalent |
| Dask / CLI | arboreto has them | **None here** (single-process numba) |
| Default `n_estimators` | 1000 / 5000 | `infer_grn` default **100** (stump-oriented) — pass 1000/5000 for author match |
| `genie3_et` | — | Still **stumps only** (historical alias) |

---


## This machine (paper-benchmark)

**Machine:** `AMD EPYC 7543 32-Core Processor`, 16 logical CPUs, `MemTotal` 96806260 kB (from `/proc/cpuinfo` and `/proc/meminfo`).

**Protocol:** three fresh processes; Fast then official within each repeat; `OPENBLAS` / `OMP` / `MKL` / algorithm threads = 1; kernel time after import and after data are in memory, before writes. Report median and the three times; peak RSS when recorded (`/usr/bin/time -v`, includes the interpreter).

### Depth-1 stump centering ablation (Fast-only; **not** GENIE3)

**Parameters:** synthetic 80×30 design; 20 trees; shared-plan depth-1 stumps. Official GENIE3/GRNBoost2 **not** invoked on this row.

| Ablation | Fast median kernel (s) | note |
|---|---:|---|
| default (reuse centered target block) | 0.011788 | three times include 0.007757, 0.012414, 0.011788 |
| recenter_each_block | 0.007860 | — |

**Numeric:** max abs `0.0`. Do **not** present `backend="stumps"` as GENIE3.

### GENIE3 / GRNBoost2 (author-matched)

**Subset:** `pbmc3k__c80_g40` (80 cells, seed 21; HV gene prefix). Fast: numba RF / depth-3 SGBM (operators A–D); LCG RNG. Official: `arboreto.algo` + LocalCluster 1 worker. Pass `n_estimators=1000` (GENIE3) / `5000` (GRNBoost2).

| Method | Fast three times (s) | Fast median | Official three times (s) | Official median | Speedup |
|---|---|---:|---|---:|---:|
| GENIE3 | 6.435, 6.333, 6.331 | **6.333** | 38.013, 38.977, 37.635 | **38.013** | **6.00×** |
| GRNBoost2 | 1.685, 1.637, 1.620 | **1.637** | 2.996, 2.717, 3.081 | **2.996** | **1.83×** |

**RSS (kB):** GENIE3 Fast `[168252, 168384, 168044]` / official `[370528, 369936, 369904]`; GRNBoost2 Fast `[169276, 168920, 169340]` / official `[367612, 365596, 365388]`.

**Numeric:** GENIE3 flat Spearman `0.985` (mean per-target `0.974`); GRNBoost2 flat Spearman `0.618` (mean per-target `0.708`). Self-links zero. Not 1e-6 / not bit-identical. GRNBoost2 Fast mean trees used ≈195 vs official ≈27 (same early-stop window of 25; LCG path delays stopping). GSE131907 stump tables elsewhere are **historical**.

## Installation

Python ≥ 3.10. From this folder:

```bash
python -m pip install -e ".[test]"
python -m pytest
```

`pip install .` works. Optional comparison extras: `scikit-learn`.

## Usage

```python
from arboretofast import infer_grn, make_stump_plan, batched_stump_importance
links = infer_grn(expression, gene_names, tf_names, backend="stumps", n_estimators=100, seed=666)
# Author-matched ensembles (pass n_estimators explicitly):
genie = infer_grn(expression, gene_names, tf_names, backend="genie3", n_estimators=1000, seed=666)
boost = infer_grn(expression, gene_names, tf_names, backend="grnboost2", n_estimators=5000, seed=666)
```

Cite Huynh-Thu (GENIE3) / Moerman (arboreto). Say which backend you used: stumps vs genie3 vs grnboost2.
Details: [optimization report](OPTIMIZATION_REPORT.md).
