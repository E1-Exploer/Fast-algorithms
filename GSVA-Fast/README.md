# GSVA-Fast

Exact-equivalent PLAGE / z-score / ssGSEA, matched to [GSVA](https://doi.org/10.1186/1471-2105-14-7) 2.4 — without the `lapply` tax.

## How we go faster

### Trick

| Path | Upstream pain | Our move |
|---|---|---|
| **PLAGE** | Full `svd` per gene set, keep only `v[,1]` | Leading eigenpair on the subset Gram, then map back |
| **ssGSEA** | Closed-form walk + double ranking via `lapply`/`vapply` | **One** stable sort → padded gather |
| **z-score** | `lapply` + `colSums` | Same gather / row-sum pattern |
| Kernel GSVA | Already in C | **We don't rewrite it** |

**0.2.1**: PLAGE per-set `eigh` on `os.cpu_count()` workers when there are ≥200 sets.

### Numbers (GSVA 2.4.4; warm median; `pytest` 9 passed)

| Method | Scale | Fast | R | vs R | v1→v2 |
|---|---|---:|---:|---:|---:|
| ssGSEA | 800×200×80×25 | 0.0212 s | 0.423 s | **20.0×** | **2.06×** |
| ssGSEA | 1500×400×120×40 | 0.1017 s | 1.010 s | **9.93×** | **1.59×** |
| PLAGE | 800×200×80×25 | 0.008 s | 0.037 s | **4.9×** | — |
| z-score | 800×200×80×25 | 0.002 s | 0.015 s | **8.8×** | — |

### Correctness

vs R: `< 10⁻¹²` (align PLAGE signs first). ssGSEA v1→v2: **bit-identical**.

## Vs the original

| | Original GSVA | This repo |
|---|---|---|
| Estimators (PLAGE / z / ssGSEA) | Hänzelmann / Tomfohr / Barbie | **Same** on the default path |
| API | `gsva()` + SummarizedExperiment / `gsvaParam` | Plain NumPy functions — **not** an S4 drop-in |
| Kernel GSVA | C implementation | **Not shipped** — keep using GSVA |
| PLAGE signs | SVD sign ambiguity | Same ambiguity; force ⟨Fast,R⟩≥0 per row before comparing |
| Gene-set input | Symbol names / GeneSetCollection | **0-based integer index** lists (you map names) |
| Parallelism | BiocParallel etc. | Vectorization first; no Bioc parallel wrapper |

---

## Installation

Python ≥ 3.10. From this folder:

```bash
python -m pip install -e ".[test]"
python -m pytest
```

Optional R goldens: R + Bioconductor GSVA, `Rscript` on `PATH` or `RSCRIPT`.

## Usage

```python
from gsvafast import plage, zscore, ssgsea
P = plage(X, gene_sets)   # X: genes × samples
S = ssgsea(X, gene_sets, alpha=0.25)
```

Cite Hänzelmann / Tomfohr / Barbie. Deep dive: `OPTIMIZATION_REPORT.md`.
