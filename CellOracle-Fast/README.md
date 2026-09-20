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

For CPU work, `target_batch_size` also bounds expression slices and temporary
bag coefficients. For example, `fit_genes_fast(net, backend="cpu", n_jobs=4,
target_batch_size=16, save_coefs=False)` fits up to four targets at once and
keeps at most one 16-target batch of slices. Completed batches retain their
summary tables; `save_coefs=True` additionally retains all requested coefficients.
The sklearn sampling schedule is unchanged. The CPU *product* path now evaluates
the same intercept-fitted ridge as the GPU (batched Gram + Cholesky) instead of
calling `BaggingRegressor` once per target. `bagging_ridge_cpu` remains the
sklearn reference. CPU experiment commands and validation limits are in
[实验计划.md](实验计划.md).

Cite Kamimoto et al., Nature (2023). Deep dive: `OPTIMIZATION_REPORT.md`.
