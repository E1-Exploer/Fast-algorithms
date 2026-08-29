# CellOracle-Fast optimization report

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
