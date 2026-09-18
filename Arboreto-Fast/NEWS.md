# Arboreto-Fast 0.2.2

- Fix default target scheduling: large target sets now use the selected
  worker count, including the `ARBORETOFAST_JOBS` override.
- Prepare candidate masks, left/right counts, and valid-split flags once
  per tree block and share them read-only across target workers.
- Reuse one thread pool and accumulate into disjoint rows of one output
  array, avoiding per-worker outputs followed by a full concatenation.
- Center each response and compute the equivalent MSE decrease from the
  difference between child means. This removes the squared-response matrix
  product and avoids subtracting nearly equal variance terms.
- Recompute rounding-sensitive candidate comparisons with the original
  scalar `np.var` calculation, in candidate order and using strict `>`.
  Recompute selected weights when large-offset mean rounding can matter.
  These changes correct earlier floating-point choices without changing
  the shared plan, estimator, or forbidden-feature rules.
- Use the original scalar `np.var` evaluator as the sole accuracy reference.
  Retain the independent sum/sumsq evaluator and frozen Fast 0.2.1 as
  diagnostics, including their complementary-split rounding differences.
  Preserve the first GSE131907 attempt and reuse its saved inputs and plan
  in a separate second attempt. Scope remains shared-plan depth-1 stumps only.

- Complete the second fixed-input GSE131907 attempt: 14 requested runs
  executed; the new implementation and both performance ablations pass the
  original scalar criterion. New max-abs errors are 5.83e-15/2.31e-14 for
  2000/10000 targets. Frozen 0.2.1 and the old-numerics ablation still fail;
  all first-attempt evidence remains preserved.
- In single runs, 10000-target kernel time changes from 1.053765 to
  0.466735 s (2.26×), and peak RSS from 0.3054 to 0.2576 GB (-15.7%).
  The pool helps at 10000 targets but is slower than one worker at 2000.
  The precision-off arm restores the whole old arithmetic path; it is not
  an isolated measurement of fallback cost.

# Arboreto-Fast 0.2.1

- Batch `os.cpu_count()` trees' root masks into one taller GEMM, then
  accumulate importances in original tree order (never a hardcoded 8).
- Independent targets may split across `stump_threadpool_workers` when
  `n_targets ≥ 128` so each worker still sees a wide `Y`.
- Medium 200×25×60×80 vs frozen 0.2.0: 0.00726→0.00631 s (**1.15×**),
  max abs `3.3×10⁻¹⁶`. Larger 400×40×400×80 **1.42×**. Still only
  `backend="stumps"`; not GENIE3 / GRNBoost2 / full ExtraTrees.

# Arboreto-Fast 0.2.0

- Lock the public scientific scope to `backend="stumps"`; unsupported
  `genie3`, full `extra_trees`, and `grnboost2` requests now fail clearly.
- Add `StumpPlan` / `make_stump_plan` so shared candidates are explicit,
  serializable, and independently testable.
- Add `batched_stump_importance` as the honest primary kernel name;
  historical `extra_trees_stump_importance` and `genie3_et` remain
  compatibility aliases but do not claim full arboreto equivalence.
- `GRNLinks` now reports `backend` and `estimator_scope`.
- Eight tests pass. Default v1/v2 outputs are bitwise identical. Against an
  independent scalar evaluator using the same plan, max absolute error is
  `3.7e-15`; 200×25×60×80 is 99× faster in the recorded benchmark.
- The 280×/current ~300× figure remains only a performance comparison with
  a per-target sklearn **depth-1** loop with a different RNG stream.

# Arboreto-Fast 0.1.0

- Batched ExtraTrees-stump GENIE3 importances: one `X` scan per
  candidate split, impurity for all targets at once.
- `genie3_et` long-form links with arboreto-style self-TF removal.
- Golden tests vs a planted signal and sklearn depth-1 ExtraTrees
  (rank agreement; RNG is not shared).
