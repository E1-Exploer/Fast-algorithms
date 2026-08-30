# CSOmap-Fast

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

Exact-equivalent CPU/OpenMP (and optional CUDA) optimization of [CSOmapR](https://github.com/lijxug/CSOmapR).

> This is **not** a new spatial-inference algorithm.  
> Affinity, exact 3D t-SNE, and significance definitions follow Ren et al. (2020).

GitHub: https://github.com/E1-Exploer/CSOmap-Fast  
R package name remains **`CSOmapR`** (`library(CSOmapR)`).

## Highlights

| Backend | 8,000 cells / 50 iters | 8,000 cells / 800 iters | vs original single-thread |
|---|---:|---:|---:|
| Original CSOmapR (1 thread) | 147.8 s | ~39 min | 1× |
| CSOmap-Fast CPU (16 threads) | 4.05 s | 59 s | ~36× |
| CSOmap-Fast GPU (RTX 4090, FP64) | 0.94 s | 14.3 s | ~102× (t-SNE stage) |

GPU vs CPU golden (same seed, 8k / 800 iters): Procrustes SSR 1.8e-4, kNN@15 overlap 0.94, coordinate correlation 0.9999.  
CPU v1.2 vs prior exact CPU: Procrustes RMSD 8.3e-15; connection and q-value matrices identical.

Version 1.4.0 fuses the exact symmetric CPU pair kernel without an
\(N \times N\) scratch buffer. At 6,000 cells / 50 iterations / 8 threads,
the warm median is 3.414 → 2.445 s (**1.40×**), and peak process RSS is
653,088 → 372,632 KiB (**42.9% lower**). The buffered and fused trajectories
and costs are bitwise identical.

No NVIDIA GPU? The package still builds and runs on CPU.

## Install

```r
# install.packages("devtools")
devtools::install_github("E1-Exploer/CSOmap-Fast")

# optional demo data
# devtools::install_github("lijxug/CSOmapR.demo")
```

CUDA is compiled automatically when `nvcc` is on `PATH`. Force CPU-only:

```bash
export CSOMAP_DISABLE_CUDA=1
```

Linux is the supported platform. Windows builds may fail.

## Runtime

```bash
export OMP_NUM_THREADS=16
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export CSOMAP_OMP_MODE=reproducible   # or fast
export CSOMAP_SYMMETRIC_KERNEL=1      # default
export CSOMAP_FUSED_KERNEL=1          # default; 0 keeps buffered validation path
```

```r
library(CSOmapR)

cuda_available()
# cuda_device_info()

affinityMat <- getAffinityMat(TPM, LR, verbose = TRUE)

coords_res <- runExactTSNE_R(
  X = affinityMat,
  no_dims = 3,
  max_iter = 800,
  rand_seed = 0,
  backend = "auto",   # "gpu" | "cpu" | "auto"
  verbose = TRUE
)
coords <- coords_res$Y
```

`backend = "auto"` uses CUDA when the binary was built with it; otherwise OpenMP.

## What changed (implementation only)

- OpenMP exact t-SNE (`fast` / `reproducible` reductions)
- Fused symmetric `df=1` pair kernel (two streaming passes, no
  \(N \times N\) kernel scratch; dense input affinity is still required)
- Optional CUDA FP64 exact t-SNE (`-fmad=false`, no fast-math)
- Parallel affinity denoise and blocked exact significance
- Optimizer-state checkpoint / resume

Exact CSOmap still stores a dense \(N \times N\) affinity matrix. An 8k-cell run fits a 24 GB GPU; full lung-scale (~10⁵ cells) does **not** (memory wall, not compute).

## Citation

Please cite the original CSOmap paper:

Ren, X., Zhong, G., Zhang, Q., Zhang, L., Sun, Y., and Zhang, Z. (2020). Reconstruction of cell spatial organization from single-cell RNA sequencing data based on ligand-receptor mediated self-assembly. *Cell Research*.

Upstream package: https://github.com/lijxug/CSOmapR

## License

GPL-3. See `LICENSE` and `THIRD_PARTY_NOTICES.md`.
