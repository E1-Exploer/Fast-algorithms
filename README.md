# AUCell-Fast

Same recovery-AUC math as AUCell / ctxcore ([pySCENIC](https://github.com/aertslab/pySCENIC)) — just without the waiting.

## How we go faster

### Trick

```text
AUC = Σ_g w_g · max(cutoff − rank, 0) / ((cutoff+1) · Σ w)
```

| Version | What changed |
|---|---|
| 0.1.0 | Closed-form formula + padded gather (bye-bye cell loops) |
| 0.2.0 | Numba fused kernel — **no** materialized `(C×R×K)` gather; NumPy chunked fallback |
| 0.2.1 | Bind Numba `prange` and NumPy cell tiles to `os.cpu_count()` (never a hardcoded 8) |

### Numbers (`pytest` 10 passed)

| Scale | v1 kernel | v2 kernel | ctxcore | v1→v2 | ctx→v2 |
|---|---:|---:|---:|---:|---:|
| 800×1000×150×25 | 0.0246 s | 0.00232 s | 0.175 s | **10.6×** | **75×** |
| 2000×2000×300×40 | 0.192 s | 0.0119 s | 2.11 s | **16.2×** | **178×** |

Peak RSS: 702→229 MB. End-to-end (with ranking): about **1.36–1.58×**. Unit-weight vs ctxcore: **error 0**.

## Vs the original

| | AUCell / ctxcore / pySCENIC | This repo |
|---|---|---|
| Estimator (recovery AUC) | `weighted_auc1d` | **Same algebra** |
| CLI / loom | pySCENIC `aucell` CLI | **Nope** — library functions only |
| Ranking | pandas `sample` column shuffle + sort | Built-in `rank_expression` RNG **may differ**; pass the same rank matrix to lockstep |
| Regulon filter | warn + zero if `<80%` genes missing | **Same rule** |
| Deps | ctxcore / optional numba | Numba recommended; NumPy fallback without it |
| Weighted floats | C/Numba accumulation order | ≤1 ulp possible; unit-weight path matches ctxcore golden at 0 |

---

## Installation

Python ≥ 3.10. From this folder:

```bash
python -m pip install -e ".[test]"
python -m pip install numba
python -m pytest
```

No Numba? The NumPy fallback still works. `pip install .` is fine too.

## Usage

```python
from aucellfast import aucell, aucell_from_ranks
ranks, auc = aucell(expression, gene_index_lists, auc_threshold=0.05, seed=1)
```

Cite Aibar et al. (SCENIC). Deep dive: `OPTIMIZATION_REPORT.md`.
