# CellOracle-Fast optimization report

## 0.2.1: occupancy-aware GPU tiles + host-core schedule

### Amdahl audit

On Medium (200 targets × 2,000 cells × 100 predictors × 200 bags) the
warm 0.2.0 GPU path was 0.635 s. Stage split on a 32-target slice showed
centering + Gram + Cholesky at ~70% and the Python gather loop / per-batch
host transfers as the rest. Summary statistics were already cheap after
0.2.0.

### Changes (same estimator)

- Default GPU tiles 32 targets × 16 bags instead of 8 × 32. Same
  centered Cholesky; chunk invariance already holds at `2e-6` float32.
- Upload stacked `X`, `y`, and the shared schedule once; scatter
  coefficients on device; one download.
- `first_seen_feature_order` uses `numpy.unique` first-occurrence indices.
- Independent bag-index draws run on `os.cpu_count()` threads after the
  sequential `random_state=123` seed vector.
- `bagging_ridge_cpu_many`: `n_jobs=-1` stays sklearn bag-parallel (old
  Fast); positive `n_jobs` threads over targets with BLAS threads 1.

### Validation

`pytest -q`: **13 passed**.

Medium seed 21, three-run warm median, RTX 4090:

| 200×2000×100×200 | 0.2.0 | 0.2.1 | Speedup |
|---|---:|---:|---:|
| warm GPU coefficients | 0.635 s | 0.447 s | **1.42×** |

- coefficients vs frozen 0.2.0: `5.22e-8`
- summary p vs frozen 0.2.0: `5.36e-7`
- schedule feature/sample indices: exact match

Official CellOracle was not re-run (pins / not installed). Primary
control is frozen Fast 0.2.0.

## 0.2.0 iteration-v2: vectorized exact summary statistic

### Amdahl audit

On 16 targets × 1,000 cells × 50 predictors × 200 bags, the warm v1 GPU
ridge kernel took 0.032 s, while CellOracle-compatible summary generation
took 0.415 s. The remaining bottleneck was therefore not Gram construction:
the pandas `apply` loop dispatched `scipy.stats.ttest_1samp` once per
regulator and consumed about 93% of fit-plus-summary wall time.

### Mathematical rewrite

For every coefficient column after omitting NaNs, v1 computes
`ttest_1samp(x, 0)`. Version 0.2.0 evaluates its sufficient statistics in
one matrix pass:

    mean = sum(x) / n
    s²   = sum((x - mean)²) / (n - 1)
    t    = mean / sqrt(s² / n)
    p    = 2 * F_t(df=n-1, -abs(t))

This is the same two-sided one-sample Student t-test, not a changed
biological estimator. Empty/constant/one-observation degeneracies retain
CellOracle's effective `p=1` handling. Complexity remains `O(BP)` per target,
but Python/SciPy dispatch count falls from `O(P)` to one vectorized pass.
The ridge/Gram kernel and exact sklearn sampling schedule are unchanged.

### Validation

`pytest -q`: **11 passed**. Added random missing-value, float32, float64,
constant, and one-observation regression tests.

- coefficient matrices: unchanged by v2;
- v1→v2 p-value maximum absolute difference: `1.72e-7`;
- v1→v2 maximum across all summary fields: `9.61e-6` (`-logp`);
- GPU coefficients vs sklearn: `2.83e-7`, unchanged from v1;
- GPU summary p-values vs sklearn on this run: `1.27e-6`.

The latter remains within the existing float32 validation tolerance and is
caused primarily by CUDA/BLAS coefficient reduction order, not an estimator
change. Float64 summary tests use `1e-12` tolerance.

### Fair performance

Seed 21, `OMP_NUM_THREADS=8`, `OPENBLAS_NUM_THREADS=1`; one initialized
CUDA context and three measured runs (median):

| 16×1000×50×200 stage | v1 | v2 | Speedup |
|---|---:|---:|---:|
| GPU ridge coefficients | 0.0321 s | 0.0321 s | unchanged |
| summary statistics | 0.4150 s | 0.00354 s | 117× |
| GPU fit + summary | 0.4471 s | 0.0357 s | **12.5×** |

Sklearn coefficient fitting median was 1.475 s. Exact schedule generation
was 0.0300 s. First GPU compute was 0.244 s (schedule + compute 0.274 s).

Fresh-process internal timing (data allocated before timer), three-run
median for schedule + first GPU fit + summary:

- frozen v1: 0.878 s;
- v2: 0.516 s (**1.70×**).

Peak process RSS was effectively unchanged (~1.24 GB), because the ridge
bootstrap tensors—not summary statistics—set the peak.

## Scope

The accelerated path reproduces CellOracle 0.18/0.20
`get_bagging_ridge_coefs` semantics. Bayesian ridge and downstream simulation
are not reimplemented.

## Reference algorithm

For each target gene, CellOracle:

1. intersects the target-specific regulator list with detected genes;
2. removes the target from its own regulator list;
3. appends optional cell-state covariates;
4. creates a new `BaggingRegressor(random_state=123)`;
5. draws all cells with replacement and 80% of predictors without replacement;
6. fits a `Ridge(alpha=alpha, fit_intercept=True)` model per estimator; and
7. computes coefficient means and one-sample t-tests while ignoring missing
   coefficients from estimators that did not select a regulator.

## Optimizations

- Reproduce sklearn's private bagging-index generator exactly and cache its
  output by `(n_cells, n_predictors, n_estimators)`.
- Group targets with equal dimensions.
- Batch target and estimator dimensions on CUDA.
- Center every bootstrap replicate independently.
- Use batched Gram products and Cholesky solves.
- Preserve the first-seen feature ordering created by pandas concatenation.
- Keep sklearn as the CPU reference and automatic fallback.

## Validation environment

- NVIDIA GeForce RTX 4090, 24 GB
- PyTorch 2.9.0+cu128
- scikit-learn 1.9.0
- NumPy 2.4.6
- SciPy 1.16.3
- pandas 2.3.3

Eight tests cover exact sampling indices, float32/float64 coefficient parity,
summary statistics, chunk invariance, multi-target batching, single-predictor
input, and mutation of CellOracle-compatible object attributes.

Observed numerical differences:

- float32 coefficient maximum absolute difference: below `3e-7`
- float32 p-value maximum absolute difference: below `8e-7`
- float64 test tolerance: `1e-10`

## Performance

Synthetic benchmark with 16 targets, 1,000 cells, 50 predictors, and 200 bags:

- sklearn CPU: 2.774 s
- exact schedule generation: 0.063 s
- first GPU compute: 0.275 s
- first end-to-end GPU run: 0.338 s (8.2x)
- warm GPU run with cached schedule: 0.034 s (80.7x)

The first CUDA call has lazy linear-algebra initialization overhead.
Multi-target and multi-cluster fitting amortizes this cost.

## Windows

CellOracle-Fast itself is pure Python (`numpy` / `pandas` / `scipy` /
`scikit-learn` wheels; optional `torch`). There is no Cython, no shipped
`.so`/`.pyd`, no R, and no scanpy pin. The CPU bagging-ridge path can
run on native Windows. The GPU path needs a Windows CUDA PyTorch build.

Official CellOracle 0.18 docs state it **cannot be installed on Windows**
because dependencies (velocyto, pybedtools/bedtools, gimmemotifs, …)
do not build there. WSL is possible but unsupported and often very slow.
Full GUI / GRN tutorials therefore need Linux, macOS, or the Ubuntu
Docker image—not native Windows.

## Current limitations

- Full CellOracle 0.20 import validation could not be performed in the server's
  modern Python 3.12 environment. CellOracle pins NumPy 1.26.4, pandas <=1.5.3,
  matplotlib <3.7, and AnnData <=0.10.8; its pandas/matplotlib pins do not have
  the required Python 3.12 wheel path in this environment.
- The adapter was validated against the actual CellOracle source contract and
  mock objects carrying the same attributes. A dedicated Python 3.10/3.11
  CellOracle environment is still required for official tutorial-data
  end-to-end validation.
- GPU fallback for singular `alpha=0` systems uses least squares and is not
  promised to be bitwise identical to sklearn. Positive `alpha`, including
  CellOracle's default `alpha=1`, uses the validated Cholesky path.
- Floating-point bitwise identity across BLAS and CUDA is not expected.
