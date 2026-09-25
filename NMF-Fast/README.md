# NMF-Fast

Exact-equivalent turbo for the R [NMF](https://cran.r-project.org/package=NMF) 0.28 **NNDSVD** seed and **Brunet (KL)** updates. Not the whole `nmf()` circus.

## How we go faster

### Trick

| Backend | Meaning |
|---|---|
| **exact** (default) | Partial eigendecomp on the Gram + Rayleigh–Ritz; ill-conditioned → LAPACK fallback |
| **full** | Full LAPACK — closest to R |
| **approx** | Randomized Halko — **only** with explicit `backend="approx"` |

**0.2.1**: Gram via BLAS `dsyrk` + `eigh(..., overwrite_a=True)`; BLAS threads follow `os.cpu_count()`.

### Numbers (historical; `pytest` 13 passed)

| Scale | full | exact | R | full→exact | R→exact |
|---|---:|---:|---:|---:|---:|
| 2000×800×20 | 0.403 s | 0.0670 s | 0.475 s | **6.02×** | **7.09×** |

RSS: 138.4→83.7 MiB. exact vs R: `<9.7×10⁻¹³`.

## Vs the original

| | Original R NMF | This repo |
|---|---|---|
| Scope | Full `nmf()` S4 (many algs / seeds) | **NNDSVD init** + **Brunet KL updates** |
| Lee updates | C `.Call` | **Not replaced** — keep using NMF |
| Brunet updates | C `.Call` / `brunet_R` | NumPy GEMM path (`brunet`) matched to `nmf_update.brunet_R` |
| `svd(A,k,k)` | Full LAPACK | exact is a math-equivalent subspace path; use `backend="full"` or share U,S,V to match R |
| Random densify | R `runif` | NumPy RNG — **same distribution, different sequence** |
| `backend="approx"` | — | **Different estimator** (randomized range finder) — never call it "exact" |
| API | S4 / formula | `nndsvd(A, k)` / `brunet(V, rank)` NumPy/CSR |

---


## This machine (paper-benchmark)

**Machine:** `AMD EPYC 7543 32-Core Processor`, 16 logical CPUs, `MemTotal` 96806260 kB (from `/proc/cpuinfo` and `/proc/meminfo`).

**Protocol:** three fresh processes; Fast then official within each repeat; `OPENBLAS` / `OMP` / `MKL` / algorithm threads = 1; kernel time after import and after data are in memory, before writes. Report median and the three times; peak RSS when recorded (`/usr/bin/time -v`, includes the interpreter).

**Scope:** Fast provides **NNDSVD initialization** and **Brunet (KL) iterative updates** (`brunet` / `brunet_update`). Lee updates are not replaced.

### Fast multik NNDSVD ablation (Fast-only)

**Parameters:** frozen PBMC expression 2000×800; one `gram_svd(k=12)` then factors for k=4, 8, 12 vs three separate `nndsvd` calls. Official iterative NMF **not** invoked on this row.

| Ablation | Three Fast kernel times (s) | Median (s) | Fast RSS median | max abs (k=4,8,12) |
|---|---|---:|---:|---|
| default (shared Gram) | 0.249659, 0.272817, 0.244644 | 0.249659 | 97.3 MB | 1.31e-14, 3.03e-14, 0.0 |
| separate | (see RESULTS ablations) | 0.774237 | — | — |

### Brunet iterative (author-matched)

**Parameters:** same `A.f64` as the official harness (2000×800, R column-major layout); `rank=8`, `n_iter=2000`, `seed='nndsvd'`, threads=1. Fast operators: A GEMM, B colSums(W)/rowSums(H), C optional row tiles, D reuse W during H update then recompute WH.

| Arm | Three kernel times (s) | Median (s) | Peak RSS (kB) | niter |
|---|---|---:|---|---:|
| Fast | 20.361, 19.566, 20.609 | **20.361** | 143604, 143728, 142936 | 2000 |
| Official | 75.184, 73.985, 73.266 | **73.985** | 340084, 340052, 340332 | 2000 |

**Speedup:** **3.63×** (median). **Numeric:** with shared R NNDSVD init, max abs WH vs official C brunet `1.70e-13` (pass ≪ 1e-6). Timed Fast arm includes Python `nndsvd(backend='full', densify='average')`; R nndsvd init differs when densify/zeros differ.

Synthetic / earlier R NNDSVD seed table above is **historical**.

## Installation

Python ≥ 3.10. From this folder:

```bash
python -m pip install -e ".[test]"
python -m pytest
```

Optional R goldens: R + NMF, `Rscript` on `PATH` or `RSCRIPT`.

## Usage

```python
from nmffast import nndsvd, brunet
W, H = nndsvd(A, k)                   # exact
W, H = nndsvd(A, k, backend="full")   # closest to R
W, H, n_iter = brunet(A, rank=8, n_iter=2000, seed="nndsvd")
```

Cite Boutsidis & Gallopoulos; Gaujoux & Seoighe. Deep dive: `OPTIMIZATION_REPORT.md`.
