# NMF-Fast

Exact-equivalent turbo for the R [NMF](https://cran.r-project.org/package=NMF) 0.28 **NNDSVD** seed. Not the whole `nmf()` circus — just the part that waits on SVD.

## How we go faster

### Trick

| Backend | Meaning |
|---|---|
| **exact** (default) | Partial eigendecomp on the Gram + Rayleigh–Ritz; ill-conditioned → LAPACK fallback |
| **full** | Full LAPACK — closest to R |
| **approx** | Randomized Halko — **only** with explicit `backend="approx"` |

**0.2.1**: Gram via BLAS `dsyrk` + `eigh(..., overwrite_a=True)`; BLAS threads follow `os.cpu_count()`.

### Numbers (`pytest` 13 passed)

| Scale | full | exact | R | full→exact | R→exact |
|---|---:|---:|---:|---:|---:|
| 2000×800×20 | 0.403 s | 0.0670 s | 0.475 s | **6.02×** | **7.09×** |

RSS: 138.4→83.7 MiB. exact vs R: `<9.7×10⁻¹³`.

## Vs the original

| | Original R NMF | This repo |
|---|---|---|
| Scope | Full `nmf()` S4 (many algs / seeds) | **NNDSVD initialization only** |
| Lee / Brunet updates | C `.Call` | **Not replaced** — keep using NMF |
| `svd(A,k,k)` | Full LAPACK | exact is a math-equivalent subspace path; use `backend="full"` or share U,S,V to match R |
| Random densify | R `runif` | NumPy RNG — **same distribution, different sequence** |
| `backend="approx"` | — | **Different estimator** (randomized range finder) — never call it "exact" |
| API | S4 / formula | `nndsvd(A, k)` NumPy/CSR |

---

## Installation

Python ≥ 3.10. From this folder:

```bash
python -m pip install -e ".[test]"
python -m pytest
```

Optional R goldens: R + NMF, `Rscript` on `PATH` or `RSCRIPT`.

## Usage

```python
from nmffast import nndsvd
W, H = nndsvd(A, k)                   # exact
W, H = nndsvd(A, k, backend="full")   # closest to R
W, H = nndsvd(A, k, backend="approx") # randomized, explicit
```

Cite Boutsidis & Gallopoulos; Gaujoux & Seoighe. Deep dive: `OPTIMIZATION_REPORT.md`.
