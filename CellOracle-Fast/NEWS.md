# CellOracle-Fast 0.2.2

- CPU product path (`bagging_ridge_cpu_many`) uses the same Gram + Cholesky
  bagging ridge as the GPU path (operator A) instead of sklearn
  `BaggingRegressor` per target. Duplicate feature names and non-Cholesky
  solvers still call the sklearn reference (`bagging_ridge_cpu`).
- When every target shares one design matrix object, bootstrap gathers, the
  Gram and the Cholesky factor are computed once and reused across targets
  (operator D). Bootstrap tiles keep the gather near 64 MiB (operator C).
- Paper Medium 200×2000×100×200, seed 21, float64: 4.92 s vs sklearn
  `n_jobs=1` extrapolated 128 s (**26×**); coefficient max-abs `1.7×10⁻¹⁶`.
  Smaller shared-X checks: 16–38×, max-abs `≤5×10⁻¹⁶`.
- Unit tests: 31 passed (py312). GitHub push is held until confirmation.

# CellOracle-Fast 0.2.1

- GPU many-target: upload expression and the shared bagging schedule once,
  scatter coefficients on device, and default to 32-target × 16-bag tiles
  (was 8 × 32) so the Cholesky launch fills the GPU better.
- Vectorize `first_seen_feature_order`; generate independent bag indices
  with `ThreadPoolExecutor(os.cpu_count())`. Seeds stay sequential.
- Add `bagging_ridge_cpu_many` / `host_thread_count`. `n_jobs=-1` keeps
  sklearn's bag-level parallelism; a positive `n_jobs` threads over targets.
- Medium 200×2000×100×200 vs frozen 0.2.0: 0.635 → 0.447 s (**1.42×**);
  coefficient max-abs `5.22e-8`, p-value max-abs `5.36e-7`.

# CellOracle-Fast 0.2.0

- Replace one pandas/SciPy one-sample t-test dispatch per regulator with one
  vectorized sufficient-statistics pass and Student-t CDF evaluation.
- Preserve coefficient means, NaN omission, two-sided t-test semantics, and
  degenerate-column `p=1` behavior.
- On 16×1000×50×200 float32, summary time falls from 0.415 s to 0.00354 s
  (117×); warm GPU fit + summary falls from 0.447 s to 0.0357 s (12.5×).
- Coefficients are unchanged. Relative to the frozen v1 summary, maximum
  p-value difference is `1.72e-7` and maximum reported-field difference is
  `9.61e-6` (`-logp`).
- Add random-NaN, float32/float64, constant, and one-observation tests.

# CellOracle-Fast 0.1.0

- Reproduce CellOracle/sklearn bagging seeds, sample indices, and feature indices.
- Add float32/float64 CUDA batched ridge with fitted-intercept semantics.
- Add cross-target and cross-bag batching with schedule caching.
- Add an explicit sklearn CPU reference backend and automatic dispatch.
- Add a duck-typed adapter for CellOracle `Net` objects.
- Validate CPU/GPU coefficient and summary-statistic parity on RTX 4090.
