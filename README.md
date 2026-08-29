# CellOracle-Fast

Exact-algorithm CPU/GPU acceleration for CellOracle's `bagging_ridge`
gene-regulatory-network inference.

This package does not introduce a new GRN model. It preserves CellOracle's:

- per-target candidate regulator sets;
- `BaggingRegressor(random_state=123)` sampling schedule;
- bootstrap sampling of all cells;
- `floor(0.8 * n_predictors)` feature sampling without replacement;
- ridge penalty and fitted intercept;
- missing coefficients for regulators excluded from an estimator; and
- coefficient mean and one-sample t-test summaries.

Only `bagging_ridge` is accelerated. Bayesian ridge is outside the current
scope.

## Installation

Install into the Python environment used by CellOracle:

```bash
pip install /path/to/celloraclefast

# GPU support requires a CUDA-enabled PyTorch installation.
pip install torch
```

CellOracle 0.20 currently pins NumPy, pandas, matplotlib, and AnnData to older
versions. Use an environment in which CellOracle itself imports successfully;
CellOracle-Fast does not override those pins.

## Usage

```python
from celloraclefast import fit_genes_fast

report = fit_genes_fast(
    net,                       # existing celloracle.network.Net
    target_genes=None,         # all eligible genes
    bagging_number=200,
    scaling=True,
    alpha=1,
    backend="auto",            # "auto", "cpu", or "gpu"
    bag_batch_size=16,
    target_batch_size=8,
    save_coefs=False,
)

print(report)
net.updateLinkList()
```

The adapter mutates `fitted_genes`, `failed_genes`, `stats_dict`, and, when
requested, `coefs_dict`, so existing CellOracle downstream methods remain
usable.

The lower-level API accepts NumPy arrays:

```python
from celloraclefast import bagging_ridge

coefs, backend = bagging_ridge(
    X, y,
    feature_names=tf_names,
    n_estimators=200,
    alpha=1,
    backend="auto",
)
```

## Implementation

CellOracle fits every target and every bag as a separate sklearn estimator.
CellOracle-Fast:

1. reproduces sklearn's estimator seeds, feature indices, and sample indices;
2. caches the schedule for targets with equal dimensions;
3. groups targets with equal predictor counts;
4. batches target and bag dimensions on the GPU;
5. centers each bootstrap replicate independently; and
6. solves all ridge systems with batched Cholesky factorization.

The CPU backend calls the original sklearn definition and is the authoritative
fallback.

## RTX 4090 benchmark

Synthetic float32 data, sklearn 1.9, PyTorch 2.9 with CUDA 12.8:

| Workload | sklearn CPU | First GPU run | Warm GPU run | Speed-up |
|---|---:|---:|---:|---:|
| 16 targets, 1,000 cells, 50 predictors, 200 bags | 2.774 s | 0.338 s | 0.034 s | 8.2x first / 80.7x warm |

The first figure includes exact schedule generation and lazy CUDA linear
algebra initialization. Later target groups reuse both. The maximum coefficient
difference was `2.83e-7`; maximum p-value difference was `1.04e-6`.
Benchmark figures are machine- and version-specific.

## Numerical equivalence

GPU and CPU execute the same sampled ridge systems. Floating-point reduction
order differs across SciPy/BLAS and CUDA, so bitwise identity is not promised.
Tests require float32 coefficients within `2e-5` and float64 coefficients
within `1e-10`; observed float32 differences on the benchmark machine were
below `3e-7`.

## Scientific scope

CellOracle's t-test treats overlapping bootstrap fits as a coefficient
stability score; they are not independent biological replicates.
CellOracle-Fast preserves this statistic and does not change its interpretation.

Please cite the original CellOracle paper for the biological method:

Kamimoto K et al. *Dissecting cell identity via network inference and in
silico gene perturbation*. Nature (2023). DOI: 10.1038/s41586-022-05688-9.
