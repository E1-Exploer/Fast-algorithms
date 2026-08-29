# CSOmap-Fast optimization report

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
