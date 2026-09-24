# CellOracle-Fast

Exact-equivalent CPU/GPU turbo for CellOracle `bagging_ridge`. Coefficients stay put; the stopwatch doesn't.

## How we go faster

### Trick

1. Reproduce sklearn bagging draws exactly and cache them
2. GPU batched Gram + Cholesky ridge
3. v2: vectorized mean / one-sample t-test sufficient stats (coefficient kernel unchanged)
4. **0.2.1**: GPU many-target tiles 32×16; host `os.cpu_count()` bag-index pool; `bagging_ridge_cpu_many`
5. **0.2.2**: CPU uses the same batched Gram + Cholesky as GPU; shared design matrices reuse one factor

### Numbers (16×1000×50×200; `pytest` 11 passed)

| Metric | Value |
|---|---|
| Warm GPU + stats v1→v2 | **12.5×** (0.447→0.0357 s) |
| Stats kernel alone | **117×** |
| Cold first round | **1.70×** |
| Coefs vs sklearn | `2.83×10⁻⁷` |

## Vs the original

| | Original CellOracle | This repo |
|---|---|---|
| Scope | `get_bagging_ridge_coefs` and friends | **`bagging_ridge` only** |
| Bayesian ridge | Yes | **Not here** |
| Downstream sim / perturbation | Yes | **Not here** |
| Sampling semantics | sklearn `BaggingRegressor(random_state=123)` | **Same index generators** (tested) |
| Summary stats | Per-column `ttest_1samp` | **Same formulas**, vectorized |
| Environment pins | Often old NumPy/pandas/AnnData | Fast does **not** carry those pins — CellOracle still needs an importable env |
| GPU α=0 | — | Singular cases fall back to least squares; **not** guaranteed bit-identical to sklearn; default α=1 is the validated Cholesky path |
| Object API | `Net` methods | `fit_genes_fast(net, …)` adapter; mutates the same attrs for downstream |

---


## This machine (paper-benchmark)

**Machine:** `AMD EPYC 7543 32-Core Processor`, 16 logical CPUs, `MemTotal` 96806260 kB (from `/proc/cpuinfo` and `/proc/meminfo`).

**Protocol:** three fresh processes; Fast then official within each repeat; `OPENBLAS` / `OMP` / `MKL` / algorithm threads = 1; kernel time after import and after data are in memory, before writes. Report median and the three times; peak RSS when recorded (`/usr/bin/time -v`, includes the interpreter).

Two separately labeled kernels below. Do not average them.

### A. Bagging ridge kernel (paper primary / extra table)

**Parameters:** frozen `pbmc3k__c800_g2000`; DoRothEA A/B/C edges; **8 targets**; 20 bags; `alpha=1`; sklearn `BaggingRegressor` as the author kernel.

| Arm | Three kernel times (s) | Median (s) | Peak RSS |
|---|---|---:|---|
| Fast | 0.074252, 0.090545, 0.071338 | 0.074252 | not recorded in these runs |
| Official | 0.285257, 0.204959, 0.196821 | 0.204959 | not recorded in these runs |

**Numeric:** max abs `3.83026943495679e-15`, **pass**.

### B. Full CellOracle `Net` (`fit_genes` / bagging_ridge, author-matched)

**Parameters:** frozen `pbmc3k__c800_g2000`; DoRothEA A/B/C → **491 targets**, **848** TF→target edges; `bagging_number=200`; `scaling=True`; `alpha=1`; `n_jobs=1`; `save_coefs=False`. Official: `Net.fit_genes(...)`. Fast: `celloraclefast.fit_genes_fast(...)`.

| Arm | Three kernel times (s) | Median (s) | Peak RSS (kB) |
|---|---|---:|---|
| Fast | 2.339591, 2.513198, 2.412923 | **2.412923** | 297716, 296636, 297284 |
| Official | 147.622578, 149.432639, 141.002130 | **147.622578** | 297156, 296876, 297260 |

**Numeric:** `coef_mean` max abs `2.384185791015625e-07` (pass under 1e-6); all shared stats cols (`coef_mean` / `coef_abs` / `p` / `-logp`) max abs `9.941366454313538e-05` (within package test `atol=2e-4` for stats).

Round-2 / round-3 GSE tables elsewhere in this README are **historical** and are not this machine's paper-benchmark Net timing.

## Installation

Python ≥ 3.10. From this folder:

```bash
python -m pip install -e ".[test]"
python -m pytest
```

Optional GPU: CUDA-capable `torch` from the official wheels. CPU path needs no CUDA.

## Usage

```python
from celloraclefast import fit_genes_fast
report = fit_genes_fast(net, bagging_number=200, alpha=1, backend="auto")
net.updateLinkList()
```

For CPU work, `target_batch_size` bounds each solve's target tile and
`bag_batch_size` bounds the shared / summary path's bag tile. Identical full
ordered TF/state designs share one bootstrap design and factor across the
whole fit, even across target tiles. `save_coefs=False` merges bounded
coefficient blocks directly into summary tables; `save_coefs=True` retains
all requested bag coefficients. Metadata, shared-group response vectors and
required outputs are separate from these work-buffer bounds.
The sklearn sampling schedule is unchanged. The CPU *product* path now evaluates
the same intercept-fitted ridge as the GPU (batched Gram + Cholesky) instead of
calling `BaggingRegressor` once per target. `bagging_ridge_cpu` remains the
sklearn reference. CPU experiment commands and validation limits are in
[实验计划.md](实验计划.md).

### Reusing CPU work across targets

`fit_genes_fast` reuses an expression slice when targets anywhere in the fit
have exactly the same ordered predictor and state columns. The
expression source, scaling and cell order are fixed for that fit. Targets with
different columns or column order remain separate, even if their matrices
have the same size. Duplicate column names retain the existing
pandas/sklearn handling. Returned target order is unchanged.

Within a shared group, one Cholesky factor per bag solves all target
right-hand sides through triangular solves, without refactoring that factor
for every target. The one-predictor case uses two scalar divisions per
right-hand side. Singular cases retain the previous least-squares fallback.
The adapter also reuses its local sampling-index cache on CPU: identical
sample, predictor and bag counts reuse the exact `random_state=123` draws.
This cache is released at the end of the fit and retains index arrays while
active. Direct `bagging_ridge_cpu_many` callers may provide `schedule_cache`;
an explicit `schedule` takes precedence.

### Round 2 measurements (historical)

The earlier reproducible 800-cell comparison against snapshot `adb0d82` is
[`benchmark_celloracle.py`](../CellWorkflow/benchmarks/round2/benchmark_celloracle.py).
It uses the existing DoRothEA human A/B/C prior to form real TF-target
inputs. This prior is not a lung-specific chromatin-derived CellOracle
network. Both implementations receive the same targets, expression,
scaling, bagging draws and ridge penalty. Small floating-point changes
from the solve/matrix-product order are checked against both the saved
baseline outputs and the sklearn reference in unit tests.

On this slice, the retained prior has 460 edges, 32 TFs and 274 target
genes. Three fresh single-thread processes per implementation, with 200 bags
and 32 targets per batch, produced:

| Complete adapter | Median seconds | Median process peak RSS |
|---|---:|---:|
| Snapshot `adb0d82` | 0.933699 | 302.81 MiB |
| Round 2 implementation | 0.647605 | 308.88 MiB |

This is **1.44× faster**, with **2.0% higher process peak memory**. The
index cache and target buffers trade memory for speed; this result is not a
memory-reduction claim. Measured schedule generation fell from 41 to 9,
Cholesky factorizations from 54,800 to 39,600, and general linear systems
from 109,600 to 61,600. All 824 saved arrays passed comparison, including
target/column order and missing-bag positions. Maximum coefficient and
summary-statistic errors were `1.53e-15` and `6.54e-13` respectively.

The first attempt, before reusing CPU sampling indices and replacing the
shared response reduction with a matrix product, was **4% slower**; its
[measurement](../CellWorkflow/benchmarks/round2/results/celloracle_attempt1.json)
is retained alongside the [final results](../CellWorkflow/benchmarks/round2/results/celloracle.json).
These observations cover this small CPU workload, not other scales or GPUs.
At the end of round 2, tests reported 35 passed and 5 skipped because CUDA
was unavailable.

Cite Kamimoto et al., Nature (2023). Deep dive: `OPTIMIZATION_REPORT.md`.


### Round 3: whole-fit sharing and bounded coefficient summaries

The new CPU `bagging_ridge_cpu_many(..., summary_only=True)` returns the same
four-column summary tables as `stats_from_coefficients`; its default remains
`False` for callers requesting coefficients. Summary mode defaults to 16 bags
per block when `bag_batch_size` is omitted. The adapter chooses this mode for
`save_coefs=False`. Shared factors are reused across all target tiles.
Missing feature draws are omitted from counts, and original mean dtype,
column order, target publication order, duplicate-name behavior and solver
fallbacks are preserved. Duplicate-name / non-Cholesky reference paths and
GPU still materialize their coefficient tables.

A naive sum of block totals was rejected: float32 constants can acquire a
1-ULP mean change that alters finite versus infinite significance. The final
mean accumulator follows NumPy's contiguous-column pairwise order with eight
accumulation lanes and pending partial sums. This compatibility was validated
on **NumPy 2.5.3**; dependency changes require rerunning the constant,
near-constant and 128-value boundary tests. Shifted float64 squared deviations
avoid subtracting two large raw moments when variance is small.

An additional extreme-value review found that finite coefficients
`[1e154, 1e154, 0, 0]` can overflow those shifted squared deviations even
though the old statistic stays finite. The summary now detects overflow and
replays **only affected targets** through complete coefficient tables and the
original statistics, preserving both this finite result and the old mean /
variance overflow semantics. This rare fallback sacrifices the coefficient
memory bound; ordinary targets still use the bounded summary path. Public
API tests cover it without mocked regression coefficients.

The baseline here is the **frozen round-2 working tree**, including its then
uncommitted changes, not bare `adb0d82`. Same saved seed-21 GSE131907 800 cells,
2,000 genes and real DoRothEA A/B/C prior; 274 targets, 200 bags, one thread,
three fresh processes per arm and mode:

| Mode | Baseline → current median seconds | Speedup | Baseline → current peak RSS |
|---|---:|---:|---:|
| `save_coefs=False` | 0.649103 → 0.617904 | 1.050× | 312.56 → 269.50 MiB |
| `save_coefs=True` | 0.631520 → 0.530399 | 1.191× | 317.80 → 310.95 MiB |

These are the final measurements after the overflow fix; the earlier
attempt and its raw outputs are retained. No real-data run triggered the
fallback (`summary_overflow_replays=0`). Actual Cholesky factorizations fell
from **39,600 to 22,000** in both modes.
Without saved coefficients, the largest coefficient working array fell from
16,000 to 4,096 bytes, with a separate maximum 4,096-byte summary state.
The 13.8% process-memory reduction also comes from smaller bootstrap design
and response blocks: coefficients alone are small for this sparse prior.
When coefficients are saved, the largest coefficient array instead rises to
51,200 bytes as a complete shared group is retained; its 2.2% process-RSS
change is small relative to run variation. Exact mean reduction has a cost,
so summary mode is not claimed to be faster than saving coefficients.

All order, state, draw and result comparisons passed: 854 arrays in summary
mode and 1,402 in saved mode; maximum coefficient / summary error was
`1.28e-15` / `7.96e-13`. Tests: **87 passed, 5 CUDA skips**. The new tests include
0/1 observations, constants, near constants, large offsets with small
variance, float32/64, missing / infinite values, split-target sharing,
duplicate names, reference errors, and finite extreme coefficients that
require selective replay while preserving the old overflow behavior.

Full source/API discussion, before/after details, failed numerical attempt,
limitations and reproduction commands are in
[`celloracle.md`](../CellWorkflow/benchmarks/round3/celloracle.md). Run
[`benchmark_celloracle.py`](../CellWorkflow/benchmarks/round3/benchmark_celloracle.py)
with `--no-save-coefs` and `--save-coefs`; see
[summary results](../CellWorkflow/benchmarks/round3/results/celloracle_summary.json),
[saved results](../CellWorkflow/benchmarks/round3/results/celloracle_saved.json),
and the [round-2 baseline patch](../CellWorkflow/benchmarks/round3/baseline-round2.patch).
The generic human prior is not lung-specific chromatin evidence, and this
CPU validation does not cover the complete CellOracle biological workflow.
