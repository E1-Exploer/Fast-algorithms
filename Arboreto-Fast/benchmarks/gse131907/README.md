# Fixed GSE131907 shared-plan stump validation

This suite evaluates the shared-plan depth-1 stump estimator only. `official`
is the protocol arm name for the **original independent scalar `np.var`
reference**, not an official GENIE3/GRNBoost2/full ExtraTrees comparison.
The existing `max_abs <= 2e-13` criterion applies to that reference alone.
The later sum/sumsq scalar remains a diagnostic: the two arithmetic definitions
can choose different features at rounding-sensitive ties, so requiring both
would impose two incompatible reference results.

The first attempt and all its numerical differences remain unchanged. The
second attempt uses a separate output directory and reuses the first attempt's
saved input files, including its exact `StumpPlan`. It never regenerates a plan.
The scalar function bodies in `scalar_references.py` are unchanged copies from
the first-run source snapshot. Each attempt saves a fixed copy under
`references/` and all reference arms load that copy.

The saved seed-21 GSE131907 expression slices contain all 800 selected cells
and all 2000/10000 target genes. The first 256 expression-ranked genes are
candidate predictors, with no transcription-factor biological prior.
Self-predictor entries are forbidden. Normalization is inherited unchanged
from the slices. The saved plan uses 100 trees, `max_features="sqrt"` (16), and
algorithm seed 666; the sampling seed and algorithm seed are recorded separately.

Run from the package directory with the configured Python runtime, while no
other algorithm is being benchmarked. Set `PY` to that interpreter and
`FIRST_RUN` to the first attempt's result directory:

```bash
"$PY" benchmarks/gse131907/run_suite.py \
  --input-dir "$FIRST_RUN/derived_inputs" \
  --output-dir "$FIRST_RUN/attempt2" --check-inputs
"$PY" benchmarks/gse131907/run_suite.py \
  --input-dir "$FIRST_RUN/derived_inputs" \
  --output-dir "$FIRST_RUN/attempt2"
```

`--check-inputs` reads and verifies the existing saved inputs only. Missing
inputs cause an error rather than regeneration. Defaults resolve relative to
the package/workspace; `--source`, `--baseline`, `--input-dir`,
`--reference-file`, and `--output-dir` can override them. Existing timed
results are never overwritten. A directory containing first-attempt records
cannot be relabelled using the revised reference policy.

Arms execute sequentially in fresh processes:

| Arm | Evaluator |
|---|---|
| `official` | Original independent scalar target/candidate loops using `np.var`; sole accuracy reference |
| `scalar_sum_sumsq_reference` | Independent scalar sum/sumsq MSE; diagnostic only |
| `baseline` | Frozen Fast 0.2.1 public kernel, including its original numerical behavior |
| `fast_all` | Current public kernel with its default target scheduling and precision fallback |
| `fast_off_stump_gemm_pool` | Current kernel, `n_jobs=1` and `ARBORETOFAST_JOBS=1` |
| `fast_off_shared_mask` | Recompute masks/counts inside every target block; retain the precision fallback and all other settings |
| `fast_off_precision_fallback` | Disable the private precision-fallback switch to expose the previous numerical behavior |

Every complete importance matrix is compared against the original `np.var`
reference, the diagnostic sum/sumsq reference, and the frozen baseline. Results
retain max-abs, RMSE, exact difference counts, counts above `2e-13`, affected
target rows, and output-argmax differences. A failed or unavailable original
reference comparison gives Fast/baseline/ablation rows `status=FAIL`, even if
`execution_status=OK`. Historical baseline and precision-fallback-off failures
remain explicit evidence; they are not presented as passing results.

Optimized acceptance requires the `official` arm to complete normally and
`fast_all`, `fast_off_stump_gemm_pool`, and `fast_off_shared_mask` to pass the
original `np.var` criterion. Sum/sumsq disagreement does not fail optimized
acceptance; its execution failures are still recorded. The runner attempts
every requested arm before deciding the final exit status. A missing requested
arm means collection is incomplete. `attempt.json` records requested arms and
`verdict.json` records acceptance and missing results. The summary separates
optimized acceptance from historical/diagnostic results and does not claim
that every arm passed when baseline or diagnostic rows failed.

Kernel wall time excludes imports, input/plan loading, and result writing.
`/usr/bin/time -l` measures whole-process peak RSS; a psutil monitor enforces the
measured physical-memory-minus-2-GiB budget. An active budget stop is reported
as `FAIL`, not a fabricated OOM or timeout. One measurement is an observation
at these fixed dimensions, not evidence of a stable or universal speedup.

Results include complete `.npz` arrays, `.stats.json`, `.run.json`, stdout/stderr,
append-only `runs.jsonl`, and `SUMMARY.md`. `--summarize-only` collects completed
records after interruption using the same acceptance rule. Raw hardware
information belongs in the shared experiment `ENV.txt`; these reports do not
include hardware model names.

`commit` contains a pure Git SHA; dirty state is separate. The frozen baseline
uses its saved `base_commit` and `working_tree_dirty=false`. Copied scalar
references record their fixed snapshot path and `working_tree_dirty=false`;
current Fast arms record their actual package working-tree state.
