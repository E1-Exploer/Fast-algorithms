# CSOmapR 1.4.0 (2026-08-30)

## Fused exact symmetric CPU kernel

- Replaced the CPU `df=1` symmetric kernel's full `N x N` distance/Q
  workspace with two streaming pair passes: one computes the exact Q
  normalizer and one immediately fuses recomputed Q into gradient updates.
- The objective, pair order, strict IEEE-754 operations, and fixed-chunk
  reproducible reductions are unchanged. `CSOMAP_FUSED_KERNEL=0` retains
  the buffered kernel for regression and benchmarking.
- Buffered and fused outputs are bitwise identical in reproducible and fast
  modes, including costs and optimizer trajectories.
- At 6000 cells / 50 iterations / 8 threads, warm median CPU runtime improves
  from 3.414 s to 2.445 s (1.40x). Peak process RSS (20-iteration run) falls from 653,088 KiB
  to 372,632 KiB (42.9%); kernel scratch falls approximately 95.5%.
- Expanded regression coverage for buffered/fused equivalence, thread-count
  invariance, asymmetric and non-default-df fallbacks, tiny matrices, and
  uniform/tied affinities.

# CSOmapR 1.3.0 (2026-08-27)

## CUDA FP64 backend (optional)

- Added an exact t-SNE CUDA backend compiled automatically when `nvcc` is on
  `PATH` (disable with `CSOMAP_DISABLE_CUDA=1`); CPU-only builds fall back to
  a stub and behave exactly like 1.2.0.
- All optimizer state (P, Y, uY, gains) resides on device across iterations;
  only kernel launches happen per iteration.
- Row-parallel gradient with fixed reduction trees: deterministic run-to-run,
  atomics-free, thread-count independent.
- Compiled with `-fmad=false` and no fast-math to keep IEEE-754 double
  semantics; the df=1 path recomputes Q on the fly (no N x N scratch).
- New `backend` argument for `runExactTSNE_R` (`"auto"`, `"cpu"`, `"gpu"`)
  plus `cuda_available()` / `cuda_device_info()` helpers.

## Validation (RTX 4090 vs 16-thread EPYC 7543, 8,000 cells)

- 50 iterations: 0.94 s vs 3.92 s (18.8 vs 78.3 ms/iter, 4.2x).
- Full 800 iterations: 14.3 s GPU (17.9 ms/iter).
- Same-seed equivalence vs CPU golden: Procrustes SSR 1.8e-4,
  kNN@15 overlap 0.94, coordinate correlation 0.9999.
- 600-cell small-N: cost relative difference < 6e-12 for df 1 and 0.5.

# CSOmapR 1.2.0 (2026-08-26)

## Exact symmetric kernel

- Added an exact `df=1` pair kernel for symmetric affinity matrices.
- Computes each unordered cell pair once and updates both gradient endpoints.
- Reuses the distance buffer as Q, reducing the core 8k workspace from three
  `N x N` buffers (~1.43 GiB) to one (~0.48 GiB).
- Keeps the general kernel for asymmetric affinities and `df != 1`.
- Added `CSOMAP_SYMMETRIC_KERNEL=0` as a validation/debug fallback.

## Validation

- 8,000 cells / 50 iterations / 16 threads: 4.05 seconds.
- 36.5x versus the original 147.82-second single-thread baseline.
- Full 800-iteration comparison: Procrustes RMSD 8.3e-15 and identical
  connection and q-value matrices versus version 1.1.0.

# CSOmapR 1.1.0 (2026-08-26)

- Reused exact t-SNE workspaces and added OpenMP reductions.
- Added reproducible and fast reduction modes.
- Fixed user-supplied `Y_in` initialization.
- Added parallel affinity denoising and blocked exact significance.
- Added full optimizer-state checkpoint/resume.
