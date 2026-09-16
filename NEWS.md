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
