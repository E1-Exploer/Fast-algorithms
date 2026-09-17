# WGCNA-Fast

Exact-equivalent turbo for [WGCNA](https://cran.r-project.org/package=WGCNA) `TOMsimilarity` (adjacency → topological overlap). One GEMM to rule them all.

## How we go faster

### Trick

- Same closed form as 1.74: `diag←1`, connectivity, `AAᵀ`, five `TOMType` × `TOMDenom`
- One GEMM + broadcast normalize — no C pairwise loops
- **0.2.0**: write TOM **in-place** over the Gram; reuse the private adjacency as the denominator (fewer N×N temps)
- **0.2.1**: chunked broadcasts on `os.cpu_count()` workers for `min(k_i,k_j)-A_ij` (no extra full N×N)

### Numbers (`pytest` 19 passed)

| n | WGCNA 1.74 | Fast | Speedup | Error |
|---|---:|---:|---:|---|
| 400 | 0.270 s | 0.002 s | ~**135×** (incl. R wrap) | `5.6×10⁻¹⁶` |
| 800 warm | 0.283 s | 0.019 s | **14.7×** | `<10⁻¹²` |
| 4000 v1→v2 | 0.434→0.355 s | — | **1.22×**; RSS **-53%** | vs v1 **0** |

## Vs the original

| | Original WGCNA | This repo |
|---|---|---|
| `TOMsimilarity` estimator | `tomSimilarityFromAdj` | **Same** (six type × two denom tested) |
| `adjacency` / bicor / soft-threshold | Yes | **Not here** |
| Full `blockwiseModules` pipeline | Yes | **Not here** — TOM kernel only |
| API | R | Python `tom_similarity` |
| Input | Square adjacency | Same; **does not** mutate your matrix in place |
| Sparse TOM approx | — | **No** — still dense O(n²) storage |
| `suppressTOMForZeroAdjacencies` | C branch | Follows signed/Nowick branch semantics (see report) |

---

## Installation

Python ≥ 3.10. From this folder:

```bash
python -m pip install -e ".[test]"
python -m pytest
```

Optional R goldens: R + WGCNA, `Rscript` on `PATH` or `RSCRIPT`.

## Usage

```python
from wgcnafast import tom_similarity
tom = tom_similarity(adjacency, tom_type="unsigned", tom_denom="min")
```

Cite Langfelder & Horvath (2008). Deep dive: `OPTIMIZATION_REPORT.md`.
