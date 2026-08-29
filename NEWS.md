# CellOracle-Fast 0.1.0

- Reproduce CellOracle/sklearn bagging seeds, sample indices, and feature indices.
- Add float32/float64 CUDA batched ridge with fitted-intercept semantics.
- Add cross-target and cross-bag batching with schedule caching.
- Add an explicit sklearn CPU reference backend and automatic dispatch.
- Add a duck-typed adapter for CellOracle `Net` objects.
- Validate CPU/GPU coefficient and summary-statistic parity on RTX 4090.
