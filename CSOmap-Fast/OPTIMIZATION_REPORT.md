# CSOmap-Fast optimization report

## Iteration v2: fused exact CPU pair kernel (1.4.0)

### Amdahl/memory audit

The 1.3.0 symmetric CPU path computes pair distances into a dense
`N x N` buffer, converts that buffer to Q, then reads Q again for gradient
updates. This buffer is the dominant kernel scratch and creates multiple
full-memory passes per iteration. The dense input affinity P is required by
exact CSOmap and is not changed.

### Exact rewrite

For symmetric `df=1`, each pair has
`q_ij = 1 / (1 + ||y_i - y_j||^2)`. Version 1.4.0 uses:

1. a streaming unordered-pair pass to compute the same `sum_Q`;
2. a second streaming pass that recomputes the identical `q_ij` and
   immediately accumulates `(P_ij - q_ij/sum_Q) q_ij (y_i-y_j)`.

The second distance evaluation trades a few arithmetic operations for
eliminating all `N x N` distance/Q traffic. Fixed row chunks, ordered sums,
pair traversal, and endpoint gradient updates are preserved. The same
rewrite is used for periodic objective evaluation. General `df`, asymmetric
affinities, and CUDA retain their prior implementations.

### Validation

- Buffered and fused Y, costs, velocity, and gains are bitwise identical
  in reproducible mode.
- Fused output is identical across 1 and 2 threads in reproducible mode.
- Fast-mode buffered/fused output at 3000 cells / 20 iterations is also
  bitwise identical.
- Random symmetric tests at 2000 and 3000 cells have max absolute Y/cost
  error `0`.
- Asymmetric affinity and `df=2` select the unchanged general fallback.
- Tiny N=2/N=5 and uniform/tied affinities remain finite and bitwise match.

### Fair benchmark

Eight OpenMP threads, one BLAS thread, CPU, `df=1`, reproducible mode:

| Workload | 1.3.0 buffered | 1.4.0 fused | Result |
|---|---:|---:|---:|
| 6000 cells × 50 iterations, warm median of 3 | 3.414 s | 2.445 s | 1.40× |
| Cold process median | 2.30 s | 1.80 s | 1.28× |
| Peak process RSS | 653,088 KiB | 372,632 KiB | 42.9% lower |
| Approx. kernel scratch | 287.6 MiB | 12.9 MiB | 95.5% lower |
| Max absolute Y/cost error | — | 0 | bitwise identical |

At smaller random-affinity workloads, speedup is 1.04× (2000) and 1.17×
(3000), as expected before memory traffic dominates. Independent 6000-cell
20-iteration repeats gave 1.33× and 1.40×. The 50-iteration result
meets the 1.3× criterion, and the independently measured 42.9% process-RSS
reduction also meets the significant-memory criterion.

Reproduction script and raw timings are under `benchmarks/`.

## Scope

Exact-equivalent CPU/OpenMP and optional CUDA FP64 optimization of
CSOmapR exact 3D t-SNE and affinity. Not a new spatial-inference model.
R package name remains `CSOmapR`.

## Algorithm / implementation changes

- OpenMP exact t-SNE (`fast` / `reproducible` reductions).
- Symmetric `df=1` pair kernel: each unordered pair once; one `N × N`
  buffer instead of three (~1.43 GiB → ~0.48 GiB at 8k cells).
- Optional CUDA FP64 exact t-SNE (`-fmad=false`, no fast-math).
- Parallel affinity denoise and blocked exact significance.

The symmetric-kernel rewrite is a data-structure / complexity change,
not only threading.

## Validation (RTX 4090 vs 16-thread CPU, 8,000 cells)

| Backend | 50 iters | 800 iters | vs original 1-thread |
|---|---:|---:|---:|
| Original CSOmapR (1 thread) | 147.8 s | ~39 min | 1× |
| CSOmap-Fast CPU (16 threads) | 4.05 s | 59 s | ~36× |
| CSOmap-Fast GPU | 0.94 s | 14.3 s | ~102× (t-SNE stage) |

GPU vs CPU golden (same seed, 8k / 800 iters): Procrustes SSR `1.8×10⁻⁴`,
kNN@15 overlap 0.94, coordinate correlation 0.9999.
CPU v1.2 vs prior exact CPU: Procrustes RMSD `8.3×10⁻¹⁵`; connection and
q-value matrices identical.

Numbers are from NEWS.md / README on this machine (2026-08-26/27).
This packaging pass did not re-run the 8k-cell jobs.
