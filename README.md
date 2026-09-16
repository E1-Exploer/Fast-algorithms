# scTenifoldNet-Fast

Exact-equivalent speedups for [scTenifoldNet](https://github.com/cailab-tamu/scTenifoldNet) 1.4: `pcNet`, `priorNetwork`, sparse CP-ALS, manifold alignment, `dRegulation`. Same network math — less waiting on economy SVDs.

## How we go faster

### Trick

| Module | Upstream pain | Our move |
|---|---|---|
| pcNet | Full economy SVD per gene | One Gram + **secular rank-1** updates |
| CP-ALS | Dense g×g×n_net | CSR/CSC MTTKRP; rebuild only the mean network |
| prior | — | Same quantile soft-recovery as 1.4 |
| Manifold | Materialize 2n×2n (the +1 densifies it) | Structured matvec; **0.3.0** caches degrees; `auto` uses structured for n≥64 |

**0.3.1**: `make_networks` runs independent pcNets on `os.cpu_count()` workers (do not gene-chunk a single bisection by default).

### Numbers

| Scene | Figure |
|---|---|
| 400×200 secular vs full SVD | **121×** (0.156 vs 18.94 s) |
| prior vs 1.4 | `6.4×10⁻¹³` |
| Asymmetric manifold n=400 vs dense eig | **6.25×** |
| auto manifold n=200 v1→v2 | **3.93×** |
| `pytest` | 14 passed |

## Vs the original

| | Original scTenifoldNet 1.4 | This repo |
|---|---|---|
| PCR / prior / dRegulation estimators | Rcpp / RSpectra | **Same** (errors reported) |
| API | R package | Python — not a full R script wrapper |
| Default pcNet backend | Rcpp full SVD | **secular** when cells ≪ genes; optional direct/loo/gpu |
| Shared global PCA across genes | — | **Deliberately not** (would change the estimator) |
| CP init | `set.seed(1); rnorm` | Independent NumPy starts → **different random starts**; pass R factors to lock iterations |
| Asymmetric manifold coords | `Re(eigs$vectors)` — solver-phase dependent | Eigenvalues align; coords may follow phase; **symmetric** nets `<10⁻⁸` after sign alignment |
| Newton secular second try | — | **Rejected** — stable Brent / vectorized path instead |
| Full plotting workflow | Yes | Kernel-level delivery |

---

## Installation

Python ≥ 3.10. From this folder:

```bash
python -m pip install -e ".[test]"
python -m pytest
```

Optional GPU: CUDA-capable `torch`. Optional R goldens: `Rscript` on `PATH` or `RSCRIPT`, plus scTenifoldNet.

## Usage

```python
from sctenifoldfast import pcnet, tensor_decomposition_fast, manifold_alignment, d_regulation
network, backend = pcnet(X, n_comp=3, q=0.95, prior_network=edges, backend="auto")
```

Cite the scTenifoldNet paper. Deep dive: `OPTIMIZATION_REPORT.md`.
