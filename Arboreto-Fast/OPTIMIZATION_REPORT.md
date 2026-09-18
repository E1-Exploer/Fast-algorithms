# Arboreto-Fast optimization report

## Iteration 0.2.2: shared preparation and stable stump scores

The default target worker selection now takes effect for at least 128
targets. Each tree block prepares its masks, left/right sample counts, and
valid-split flags once; workers share these read-only arrays and write to
different rows of one output. One pool is reused across tree blocks,
avoiding repeated preparation and a final copy of per-worker outputs.

For a split with child sizes `nL`, `nR` and means `meanL`, `meanR`, the
MSE decrease can be written equivalently as:

```text
decrease = (nL / n) * (nR / n) * (meanL - meanR)^2
```

The implementation first subtracts each target's mean, then evaluates this
formula with one matrix product for child sums. Translation does not change
the estimator. It removes the squared-response product and avoids
subtracting three nearly equal variance terms. Tree accumulation order,
the saved candidate plan, and forbidden-feature rules are retained.

Floating-point arithmetic still matters when candidates are almost tied.
Candidates whose error intervals overlap are recomputed using the original
scalar `np.var` formula, in their original order with strict `>` comparisons.
This does not declare nearby scores tied. Selected weights are also
recomputed when the mean-rounding error for a large-offset response could
matter. Earlier Fast versions could choose a different feature or weight;
the update does not promise bitwise identity to those numerical choices.

The original scalar `np.var` evaluator is the only accuracy reference, with
the existing `max_abs <= 2e-13` requirement. The unchanged sum/sumsq scalar
is retained as a diagnostic, alongside frozen Fast 0.2.1. Requiring both
scalar definitions to match would impose incompatible results at some
rounding-sensitive splits.

The [GSE131907 procedure](benchmarks/gse131907/README.md) reuses all 800 cells,
all 2000/10000 target genes, the first 256 expression-ranked predictors,
and the exact first-attempt plan (100 trees, 16 candidates, seed 666).
Predictors are candidate variables, without a transcription-factor prior.
The first attempt is preserved; the revised implementation uses a separate
second attempt with the same inputs and saved plan. This remains a shared-plan
depth-1 stump comparison, not a GENIE3, GRNBoost2, or full ExtraTrees benchmark.

### Complete second-attempt results

All 14 requested runs completed normally. The original scalar reference,
`fast_all`, and the two performance ablations satisfy `max_abs <= 2e-13`;
optimized acceptance is **PASS**. This does not mean every arm passed
accuracy: frozen Fast 0.2.1 and `fast_off_precision_fallback` retain explicit
`FAIL` status, while the sum/sumsq reference remains a diagnostic.

Common metadata: `algo=Arboreto`, `n_cells=800`, sampling `seed=21`, plan
seed 666, 100 trees and 16 candidates from 256 predictors. The recorded
commit is `04cd95c3f44c845cfd9872c2a48ffe3fa74aae49`; current Fast arms have
`working_tree_dirty=true`, while the frozen baseline and scalar snapshots
have `false`. Times cover only kernel evaluation. RSS is the complete fresh
process peak, in decimal GB. Arms ran sequentially with a physical-memory-
minus-2-GiB budget; these are single measurements, not repeated estimates.

| Target genes | Arm | Kernel s | RSS GB | Original np.var max-abs / RMSE | Sum/sumsq diagnostic max-abs / RMSE | Frozen baseline max-abs / RMSE | Status / original accuracy |
|---:|---|---:|---:|---:|---:|---:|---|
| 2000 | `official` | 43.883012 | 0.0548 | 0 / 0 | 0.0056646 / 1.98024e-05 | 0.0056646 / 1.94376e-05 | OK / PASS |
| 2000 | `scalar_sum_sumsq_reference` | 14.035546 | 0.0545 | 0.0056646 / 1.98024e-05 | 0 / 0 | 0.00433127 / 1.62124e-05 | OK / FAIL |
| 2000 | `baseline` | 0.219929 | 0.0967 | 0.0056646 / 1.94376e-05 | 0.00433127 / 1.62124e-05 | 0 / 0 | FAIL / FAIL |
| 2000 | `fast_all` | 0.160503 | 0.0973 | 5.82867e-15 / 8.23225e-17 | 0.0056646 / 1.98024e-05 | 0.0056646 / 1.94376e-05 | OK / PASS |
| 2000 | `fast_off_stump_gemm_pool` | 0.136209 | 0.0853 | 5.82867e-15 / 8.23225e-17 | 0.0056646 / 1.98024e-05 | 0.0056646 / 1.94376e-05 | OK / PASS |
| 2000 | `fast_off_shared_mask` | 0.167765 | 0.1123 | 5.82867e-15 / 8.23225e-17 | 0.0056646 / 1.98024e-05 | 0.0056646 / 1.94376e-05 | OK / PASS |
| 2000 | `fast_off_precision_fallback` | 0.185073 | 0.0915 | 0.0056646 / 1.94376e-05 | 0.00433127 / 1.62124e-05 | 0 / 0 | FAIL / FAIL |
| 10000 | `official` | 221.699246 | 0.1045 | 0 / 0 | 0.0185636 / 5.00972e-05 | 0.0185636 / 5.08531e-05 | OK / PASS |
| 10000 | `scalar_sum_sumsq_reference` | 70.356571 | 0.1129 | 0.0185636 / 5.00972e-05 | 0 / 0 | 0.00754746 / 1.68702e-05 | OK / FAIL |
| 10000 | `baseline` | 1.053765 | 0.3054 | 0.0185636 / 5.08531e-05 | 0.00754746 / 1.68702e-05 | 0 / 0 | FAIL / FAIL |
| 10000 | `fast_all` | 0.466735 | 0.2576 | 2.30926e-14 / 1.87788e-16 | 0.0185636 / 5.00972e-05 | 0.0185636 / 5.08531e-05 | OK / PASS |
| 10000 | `fast_off_stump_gemm_pool` | 0.634743 | 0.2522 | 2.30926e-14 / 1.87788e-16 | 0.0185636 / 5.00972e-05 | 0.0185636 / 5.08531e-05 | OK / PASS |
| 10000 | `fast_off_shared_mask` | 0.469231 | 0.3178 | 2.30926e-14 / 1.87788e-16 | 0.0185636 / 5.00972e-05 | 0.0185636 / 5.08531e-05 | OK / PASS |
| 10000 | `fast_off_precision_fallback` | 0.408932 | 0.2825 | 0.0185636 / 5.08531e-05 | 0.00754746 / 1.68702e-05 | 0 / 0 | FAIL / FAIL |

At 2000 targets the new default is 1.37× faster than frozen 0.2.1 in this
run, but RSS increases slightly (0.0967 to 0.0973 GB, +0.6%). One worker is
faster still: 0.136209 s versus the default pool's 0.160503 s. This scale
does not show a pool speed benefit.

At 10000 targets, frozen-to-new time decreases from 1.053765 to 0.466735 s
(2.26×), and RSS from 0.3054 to 0.2576 GB (-15.7%). Here the pool helps:
0.634743 s without it versus 0.466735 s with it (1.36×). Sharing masks
reduces RSS versus recomputing them in each worker by 13.3%/18.9% at the two
scales. Its time differences, especially 0.469231 versus 0.466735 s at
10000 targets, are too small in a single run to establish a stable gain.

The precision-off switch restores the complete old arithmetic path:
uncentered sums and squared sums, the second matrix product, and no scalar
precision refinement. It matches frozen 0.2.1's full output exactly at both
scales. It is a combined numerical-implementation ablation, not a measurement
of scalar fallback cost alone. Its errors against the original reference
remain 0.00566460/0.01856363; 7/81 target rows (14/166 entries) exceed the
original tolerance. The revised default and both performance ablations have
zero entries above tolerance. Differences from the old Fast output are the
recorded correction, not a claim that old and new are numerically identical.

Full outputs, logs, required protocol fields and verdict are retained in the
local validation output under `Arboreto/attempt2/`; first-attempt results
remain in `Arboreto/`. Reproduction instructions are in
[benchmarks/gse131907](benchmarks/gse131907/README.md).

## Historical iteration 0.2.1: tree-batch GEMM (stumps only)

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

## Historical iteration v2: scientific-scope lock (0.2.0)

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

## Historical 0.1.0 context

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
