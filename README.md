# Arboreto-Fast

Batch importance for **shared-plan depth-1 ExtraTrees-style stumps** — handy for exploratory GRN ranking. Fast on purpose. Not a silent GENIE3 clone.

## How we go faster

### Trick

Fix a `StumpPlan` (shared root candidate columns + thresholds), then sweep `X` once and accumulate MSE drop for every target. Self-TF outputs stay suppressed.

**0.2.1**: batch `os.cpu_count()` trees' root masks into one taller GEMM; optional target split when `n_targets ≥ 128`.

### Numbers (`pytest` 8 passed)

| Check | Result |
|---|---|
| Default output vs 0.1.0 | **Bit-identical** |
| Fixed-plan batch vs same-plan scalar loop | error `3.7×10⁻¹⁵`, **99.1×** (200×25×60×80) |
| Historical ~280× | **Performance-only** vs a different-RNG sklearn per-target `max_depth=1` loop — **not** an equivalence claim |

## Vs the original

| | arboreto / GENIE3 / GRNBoost2 / sklearn ET | This repo |
|---|---|---|
| Model | Full forest / GBM per target | **Depth-1 stumps on a shared candidate plan only** |
| Exact upstream acceleration? | — | **No** — please don't cite this as GENIE3 / GRNBoost2 / full ET |
| RNG | Independent stream per target | **Shared** plan; ≠ sklearn defaults |
| Self-loops | arboreto `clean()` drops self-predictors | Suppressed inside the shared plan |
| Dask / CLI | arboreto has them | **None here** |
| Requests for `genie3` / `grnboost2` | — | Explicit `NotImplementedError` (no quiet semantic swap) |
| Only legal backend name | — | `backend="stumps"` |

---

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
```

Cite Huynh-Thu (GENIE3) / Moerman (arboreto) for the science — and say out loud that this build is shared-plan depth-1 stumps.  
Details: `OPTIMIZATION_REPORT.md`.
