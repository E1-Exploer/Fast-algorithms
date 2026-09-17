# Arboreto-Fast optimization report

## Iteration 0.2.1: tree-batch GEMM (stumps only)

### Change

Batch `os.cpu_count()` trees' root masks into one taller GEMM, then
accumulate in original tree order. Target-axis pooling
(`stump_threadpool_workers`; `ARBORETOFAST_JOBS`) only when
`n_targets ≥ 128`. Never a hardcoded 8. Still **only** `backend="stumps"`;
this is not GENIE3 / GRNBoost2 / full ExtraTrees.

### Validation

- 9 tests passed.
- Medium 200×25×60×80 vs frozen 0.2.0: 0.00726→0.00631 s (**1.15×**),
  max abs **3.33×10⁻¹⁶**. Larger 400×40×400×80 **1.42×**.

## Iteration v2: scientific-scope lock (0.2.0)

### Why this release

The 0.1.0 kernel was fast but its historical `genie3_et` naming could be
misread as a full arboreto/GENIE3 replacement. That is scientifically
incorrect. Full arboreto GENIE3 fits a separate full-depth sklearn forest
for every target; GRNBoost2 is gradient boosting with early stopping.
This package evaluates depth-1 stumps from one candidate plan shared by all
targets.

Version 0.2.0 makes that boundary machine-checkable:

- `infer_grn(..., backend="stumps")` is the explicit high-level API.
- `"genie3"`, `"extra_trees"`, and `"grnboost2"` requests fail clearly.
- `GRNLinks.backend` and `.estimator_scope` expose the method in outputs.
- `StumpPlan` / `make_stump_plan` expose the exact random features and
  thresholds, enabling conditional estimator equivalence tests.
- Historical names remain compatibility aliases and are documented as
  stump-only.

### Exact subset

Conditional on the same `StumpPlan`, the batched matrix kernel and an
independent scalar target/feature/tree evaluator compute the same depth-1
impurity-decrease estimator. At 200 samples × 25 features × 60 targets ×
80 trees:

| Method | Warm median (3 runs) |
|---|---:|
| Batched shared-plan kernel | 0.006957 s |
| Scalar same-plan evaluator | 0.689800 s |
| Speedup | **99.1×** |

Maximum absolute importance difference is `3.7×10⁻¹⁵`.
The refactored default path is bitwise identical to frozen 0.1.0
(`max abs = 0`) for the fixed 200×25×60×80 regression case. Its median
runtime was 0.01000 s versus 0.01067 s for v1; no material v1→v2 speedup
is claimed. The release criterion is the substantive scientific-scope
correction and verifiable exact-subset API.

### What is not equivalent

- The candidate RNG stream is not sklearn's `RandomState`.
- Full arboreto uses target-specific forests rather than one shared plan.
- Full trees include recursive splits; this implementation stops at depth 1.
- Arboreto removes a target's self-TF from its predictor matrix before
  fitting. The batched estimator instead makes that candidate ineligible
  within the shared plan and suppresses self links.

Therefore, the prior 280× number is only a runtime comparison against a
per-target sklearn **depth-1** loop. It must not be reported as a speedup
for full arboreto, GENIE3, or GRNBoost2.

### Validation

Eight tests pass: exact shared-plan scalar comparison, explicit backend
rejection, output method metadata, planted signal, normalization,
self-output suppression, and input/plan validation.

## Context

Phase 2 after CellChat-Fast 0.2.0 verification. Local env has
`arboreto` and `pyscenic`. MAGIC / inferCNV are not installed.

## Reference defect

`arboreto.core.create_graph` builds one Dask task per target. Each
task calls `sklearn.ensemble.ExtraTreesRegressor` / `GBM` on the TF
matrix. For ExtraTrees the root candidates (`max_features` random
columns, uniform thresholds in `[min, max]`) do not depend on `y`.
Scoring them independently per target repeats the same `X` scans.

## Algorithm change

Keep depth-1 ExtraTrees (stumps). Draw candidates once per tree,
build boolean masks `(mtry, n_samples)`, then

    sum_L = mask @ Y
    sumsq_L = mask @ Y²

gives MSE decrease for every target. The winning feature accumulates
that decrease; rows are renormalized to sum to 1. The self-TF output is
forbidden, but candidate sampling is not identical to arboreto `clean()`
because arboreto first removes that predictor from the target-specific
matrix.

The root-node impurity formula is the same as sklearn ExtraTrees
`max_depth=1`, `bootstrap=False`, conditional on a candidate split.
The ensemble estimator is not the same: candidates are shared across
targets and use NumPy `Generator`, not sklearn's per-target
`random_state`.

## Validation

scikit-learn ExtraTreesRegressor, NumPy. `pytest`: 5 passed.

| Pair | Result |
|---|---|
| Planted `y = x[:,0] + noise` argmax | feature 0 |
| Importance row sum | `1` (`< 10⁻¹²`) |
| Self-TF diagonal | `0` |
| Spearman vs sklearn stumps | mean `> 0.2` (RNG differs) |

## Historical performance-only comparison

vs a Python loop of sklearn `ExtraTreesRegressor(max_depth=1)`:

| Size | Batched | sklearn loop | Speedup |
|---|---:|---:|---:|
| 80 × 15 × 20 × 40 | 0.0037 s | 0.35 s | **95×** |
| 200 × 25 × 60 × 80 | 0.009 s | 2.07 s | **230×** |
| 400 × 40 × 120 × 80 | 0.015 s | 4.3 s | **280×** |

These ratios are not scientific-equivalence claims.

## Limitations

Not GRNBoost2 (GBM + OOB early stop). Not full-depth RF. Not a Dask
drop-in. Importances are not bit-identical to sklearn.
