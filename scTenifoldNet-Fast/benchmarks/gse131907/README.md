# Fixed GSE131907 validation

This suite runs the complete scTenifoldNet pipeline on the existing seed-21
2000/10000-gene × 800-cell slices. It does not create a new cell/gene sample.
The original NPZ and RDS `counts` fields must match element for element.
The separately saved `expression` field is not used.

## Current checkpoint: Z passes after the shared distance floor

**Current status:** Z acceptance floors distances below `1e-12` to `1e-12`
before Box–Cox on both sides (`atol=1e-8`). The table below is the pre-fix
raw-Z measurement; those numerical cells are not rewritten.

All five required 2000-gene arms have now completed. The first four completed
before the original controller stopped for Z-score diagnosis; those records
and the original report are preserved as `runs.before-resume.jsonl` and
`SUMMARY.before-resume.md` in the output directory. The direct-SVD rerun is
the fifth record, appended under the corrected pcNet scope. The 10000-gene
official arm later recorded an observed severe timeout; local experiments
have now stopped at the user's request.

| Arm | Complete pipeline (s) | Peak RSS (decimal GB) | Pre-fix raw Z max-abs versus official | Pre-fix recorded / historical scope-reviewed result |
|---|---:|---:|---:|---|
| official | 7364.742 | 2.490351616 | 0, self-check | OK / OK; reference ready |
| baseline | 15.1209156243 | 1.931067392 | 0.007259451217 | FAIL / FAIL |
| fast_all | 13.4893735447 | 1.355579392 | 0.005938472129 | FAIL / FAIL |
| fast_off_net_pool | 9.2780322097 | 0.640040960 | 0.005845804777 | FAIL / FAIL |
| fast_off_pcnet_backend | 7914.2641347940 | 1.012678656 | 0.005760963809 | FAIL; corrected collector |

These are single-run measurements. All four Python runs have exact rounded
CP and symmetrized networks and pass the existing manifold, distance, and
p-value criteria. Pre-fix, final raw Z failed `atol=1e-8, rtol=1e-7`.
Correcting the pcNet criterion scope does not remove that raw residual gap.
The direct-SVD run has complete output coverage and gene order, with full
pcNet diagnostic max-abs error at most `2.9254376698872875e-14`. Its sole
pre-fix validation failure was raw Z (max-abs `0.00576096380851987`, RMSE
`0.0018180327557371998`); the direct backend did not fix the discrepancy.

Saved-output diagnosis of the first four runs found 531 zero-network genes
whose distances around `1e-16` differ between independent manifold solvers. The official power
transformation amplifies those residuals. Python and official scoring agree
within the original rules on the same saved distance or manifold input. Those
saved raw-Z rows stay the pre-fix FAIL measurement. `d_regulation` now
applies a `1e-12` floor before the Box–Cox z-score only; new comparisons
score Z from both distance vectors after that floor and pass (`atol=1e-8`).
Raw Z is diagnostic (`z_raw`) only. See `ATTEMPT1_NOTES.md` and
`diagnostics/Z_DIAGNOSIS.md` in the output directory for the original evidence.

The original controller exited 143. Its incomplete direct-backend arm is
retained in `interrupted/g2000_fast_off_pcnet_backend_rep1/` as an interrupted
FAIL, without a complete kernel time. It is neither OOM nor a severe timeout.
Collection resumed with `--resume` and the same frozen algorithm: the four
completed records were reused, and the interrupted arm's rerun has completed.
The 10000-gene official arm recorded `severe_timeout` at `pcNet_X_5`, with
30235.27824504208 s process time and 4.650532864 GB peak RSS. Its prescribed
`wall_s` is `inf`; no complete kernel time is available. Its manifest has
`complete=false` and no saved complete arrays or stages. An incomplete
official reference cannot establish a complete precision pass.

The 10000-gene baseline was subsequently stopped at the user's request during
`tensorDecomposition_X`. The separate `stopped-by-user-20260918.json` records
`stopped_by_user` and no remaining live processes. Its partial output stays
in place, with no completed JSONL row; the other three 10000-gene arms are
unfinished. This user stop is neither an algorithm failure nor OOM. All
local experiments are stopped; larger runs are deferred to another machine
under [实验计划.md](../../实验计划.md).

No production inputs or pre-fix timing cells were changed. The shared
`1e-12` floor before Box–Cox is the adopted Z scoring change for new
comparisons; raw Z remains diagnostic. The fifth record uses the corrected
pcNet scope while the original four records and their separate review remain
intact. The interrupted attempt remains preserved separately from its
completed rerun.

## Shared inputs and defaults

The already saved labels C00–C03 define condition X, and the remaining saved
labels define condition Y. Every one of the original 800 sampled cells is
assigned exactly once. These are computational comparison conditions, not
biological disease labels. No reclustering or added floor is used. Original
cell indices, gene indices, labels, condition membership, and names are saved.

Both implementations use QC disabled to preserve the fixed slices, then the
official CPM normalization. All core parameters retain the existing Fast and
official wrapper working defaults:

- 10 networks per condition, 500 cells per network, sampled **with replacement**;
- 3 PCs, nonsymmetric pcNet, scaling enabled, top 5% edges (`pcNet q=0.95`);
- CP rank 3, one decimal place, maximum 1000 iterations, tolerance 1e-5;
- manifold dimension 30; no prior network.

R `set.seed(1)` produces the saved condition-specific resampling indices and
the CP initialization matrices once. Official code keeps its own original
`set.seed(1)` calls. Observation hooks check the actual sampled cell barcodes
and CP RNG state against the saved inputs; they do not replace these draws.
Python receives the exact saved indices and factors. The initial factors are
stored in R column-major order and transferred as float64 without text rounding.

Preflight records all-zero condition rows and per-network retained gene counts.
Such rows follow official per-resample removal and zero embedding. Positive-sum
zero-variance rows cause an explicit preparation failure, with gene names in
`preflight.json`; no one-sided filtering or silent scale reduction occurs.

## Execute on another machine

The full environment setup and launch command are in
[实验计划.md](../../实验计划.md). The current runner requires macOS
`sysctl hw.memsize` and `/usr/bin/time -l`; it is not directly portable to
Linux. Use a new output directory on the destination machine, keep all arms
sequential, and do not combine its times with the preserved local results.
The commands in that plan have not been run locally.

Use `--prepare-only` to generate/verify the shared inputs without running any
algorithm. Preparation is reused on subsequent runs. `--resume` skips only
already recorded arms; an unrecorded output directory must be inspected for a
live process before restarting. `--repetition` selects a new complete run.
`--source` may also point to the frozen optimized snapshot; `--repository`
identifies the Git checkout for its recorded base commit and dirty state.

Default arms at **both scales**:

| Arm | Source / intervention |
|---|---|
| official | CRAN scTenifoldNet 1.4, original complete wrapper |
| baseline | frozen 0.3.1 complete Python pipeline |
| fast_all | current 0.3.2 defaults |
| fast_off_net_pool | `SCTENIFOLD_NET_JOBS=1` |
| fast_off_pcnet_backend | `pcnet_backend="direct"`, full per-gene SVD |

Optional additional arms are `fast_off_memory_budget` (very large scheduling
budget) and `fast_off_sparse_intermediates` (dense storage within the current
stage order). They are not substitutes for required ablations. The direct
backend arm retains all 10 networks; the suite never reduces work to fit a
convenient runtime.

## Evidence and interpretation

Wall time covers the complete pipeline from CPM through final regulation
scores. Loading and observation/output-writing time are excluded. Stage hooks
observe inputs and return values; official source and numerical operations are
unchanged. RSS is the whole fresh child process and its descendants, including
loading, observation, and artifact output, so it is not isolated kernel scratch.

Every completed stage saves full arrays: all network replicates, CP factors
and rounded networks, symmetrized networks, manifold coordinates/eigenvalues,
gene-ordered distances, Z, fold change, p-values, and adjusted p-values.
Comparisons scan every value in bounded row blocks. Manifold comparison uses
only per-column sign alignment. Repeated eigenvalues can permit rotations that
sign flips cannot resolve; resulting coordinate/score discrepancies are reported
as observed and are not silently realigned or hidden.

`runs.jsonl` includes required dataset/commit/scale/seed/arm/time/error/RSS/status
fields, source dirty state, complete-vs-partial reference coverage, stage errors,
and comparisons to official, frozen baseline, and `fast_all` where available.
`SUMMARY.md` is generated from those records. Existing Git HEAD is recorded;
the suite does not commit or create content hashes.

Process completion is recorded separately as `execution_status`. For new
runs with the corrected collector, a completed Python arm receives
`validation_status=PASS` only when its complete official reference is present
and that comparison passes the applicable rules below. Historical records
collected before the scope correction retain their original criteria and
statuses; their separate review is described below. Baseline and `fast_all`
comparisons retain their own validation status and complete error/coverage
records as diagnostics. A partial baseline or
`fast_all` reference does not by itself fail a result that passes its complete
official comparison. An official run compares its saved arrays to themselves to check
readability, shape, coverage, and finite values, and is `REFERENCE_READY` rather
than a claimed independent accuracy pass. Missing stages/arrays, unreadable
artifacts, shape differences, nonfinite values, or a numerical failure set the
main `status=FAIL`; all measured errors remain in the record and later arms
continue. After all requested arms/scales finish, any main failure causes a
nonzero suite exit status, including a recorded failure reused with `--resume`.

| Output | Current rule and its scope for new comparisons |
|---|---|
| Every pcNet replicate | Full maximum absolute error, RMSE, and exact-equality flags are diagnostic. `test_pcnet_prior_matches_r` covers a small prior-enabled RSpectra comparison and does not define an acceptance threshold for this complete no-prior Rcpp path. No replacement numerical threshold is introduced. Shape and finite-value requirements still apply. |
| Manifold coordinates | Per-column sign-aligned maximum absolute error `<1e-8`, from `test_manifold_and_dregulation_match_r` and the README's symmetric-network claim. |
| Distance and p-value | `atol=1e-10`, `rtol=1e-7`, preserving the existing golden test's `numpy.testing.assert_allclose` defaults. |
| Z | `atol=1e-8`, `rtol=1e-7`, after the shared `1e-12` distance floor on both sides before Box–Cox. Raw Z is diagnostic (`z_raw`) only. |
| CP factors, rounded CP outputs, and their symmetrized forms | Full errors and exact-equality flags are diagnostic. There is no existing general R CP tolerance, so no exact-only acceptance threshold is invented. Shape and finite-value requirements still apply. |
| Fold change, adjusted p-value, eigenvalues | Full errors and exact-equality flags are diagnostic; no previously undefined numerical tolerance is invented. Shape and finite-value requirements still apply. |

CP factor scaling/signs are not unique. The existing `test_cpals` reconstruction
tolerance compares two formulas for the same ALS result and is not used as an
official CP tolerance. Actual iteration counts and convergence flags are saved
for both conditions and repeated in the comparison evidence. For new records,
`PASS` follows the applicable rules above and complete, finite outputs; it does
not establish a general pcNet or CP accuracy standard. Historical raw `PASS`
or `FAIL` retains the rules embedded in its original record; the separate
scope-corrected interpretation is described below.

The memory monitor uses current `sysctl hw.memsize - 2 GiB`. Exceeding that
observed RSS budget is an active safety stop recorded as **FAIL**, not OOM.
Only actual allocation failures are OOM. A killed process is never success.
Official `severe_timeout` requires more than 7500 observed seconds overall and
over 7200 seconds in the same reported hotspot; no predicted timeouts are used.
Failed official runs leave comparison evidence incomplete and do not prevent
the remaining arms from being attempted. Fast/direct arms have no shortened
automatic time cap.

## Historical scope review recorded before Fast results

The applicability review was recorded at `2026-09-17T17:51:36Z`, while the
first official run was still building X network 6. There were no completed
run records or Fast output manifests. The original comparison code and
this observation are saved in the output directory's
`validation-scope-review/` folder.

The baseline has no general acceptance threshold for a complete no-prior
Rcpp pcNet network. Its direct/secular PCR coefficient test has separate
tolerances, but it does not cover full-network postprocessing either.
Historical network errors are observations, not acceptance thresholds.
The review therefore retains every network's max-abs and RMSE as a
diagnostic, without introducing a replacement numerical threshold.

The first suite was launched with a transferred pcNet maximum-absolute-error
rule `<5e-12` from `test_pcnet_prior_matches_r`. It was stopped for the Z
diagnosis, with exit status 143, after four complete records. Its collector
remained unchanged until that termination. The original four records and
report are preserved as `runs.before-resume.jsonl` and
`SUMMARY.before-resume.md`; a separate scope review has been generated.
The following command can reproduce that review of the preserved records:

```bash
NET_SAVED_RESULTS="/absolute/path/to/Cell/outputs/multi-algorithm-validation/scTenifoldNet"
"$PY" benchmarks/gse131907/review_scope.py \
  --input "$NET_SAVED_RESULTS/runs.before-resume.jsonl" \
  --output-dir "$NET_SAVED_RESULTS/validation-scope-review"
```

The review preserves original statuses, criteria, measured errors, and
failure reasons. It removes only the transferred pcNet tolerance failures.
Execution failures, missing or invalid arrays, incomplete official
references, gene order and stage coverage, and the existing manifold and
final-score criteria remain in effect. A reviewed pass concerns those
established criteria and complete finite outputs; it does not certify a
general numerical tolerance for the intermediate pcNet or CP outputs.

After preserving the first collection, the resumed collector uses the
diagnostic pcNet rule in the table above for newly executed comparisons.
`--resume` retains the original four rows without reevaluating them; later
rows are appended. The current generated `SUMMARY.md` therefore describes
records collected under both documented scopes. The pre-resume report remains
separately preserved, and each row's recorded criterion determines its raw
status. `review_scope.py` matches only the exact transferred rule, keeps
original criteria and measured errors, and writes separate `reviewed_*` fields.
For the first three Python arms, reviewed status is still FAIL due to Z.

Source-level caveats inherited from 0.3.1: the official CP loop performs up to
999 updates for `maxIter=1000`, whereas Fast allows 1000; ordinary converged
runs stop earlier. CP metrics record actual iterations. A run reaching the
limit must not be described as iteration-identical. Official CP reconstructs
and averages every tensor slice; Fast reconstructs the algebraically identical
mean directly, so floating-point differences remain part of the comparison.
