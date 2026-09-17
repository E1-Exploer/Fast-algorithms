# CellChat-Fast

The arithmetic inside CellChat 2.2 `computeCommunProb` — same answers, less coffee break.

## How we go faster

### Trick

- Batched Hill, complex geometric means, cofactors, population outer products, `P.spatial`
- Exact 1-NN region distances (same *estimator* as Annoy k=1, different implementation)
- **0.3.0**: cache-sized bootstrap integer counts — no full 4D probability cube
- **0.3.1**: fused-triMean + boot-parallel `cluster_means` (`os.cpu_count()`); R 4.x `sample.int` still serial

### Numbers (`pytest` 11 passed)

| Metric | Value |
|---|---|
| 80 LR expr+Hill vs CellChat R | **27×** |
| 100×500×20 hot kernel v0.2→0.3 | **1.82×** |
| Kernel / full-pipeline peak RSS | **-85.7% / -85.0%** |
| Prob/Pval vs frozen 0.2.0 | error **0** |

## Vs the original

| | Original CellChat | This repo |
|---|---|---|
| Estimators P1–P4 / Hill / p-values | `computeCommunProb` | **Same** (golden-tested) |
| Object model | S4 CellChat + DB | **Not** S4 — functional API |
| L/R database walk | Built-in | You pass gene index / name lists |
| Bootstrap RNG | `sample.int` | NumPy permutation — **not** bit-identical; share boot tensors to align p-values |
| Spatial 1-NN | Annoy (can approximate) | **Exact** pairwise min; noisy clouds can disagree with Annoy |
| Contact-dependent L–R | Rewrites `P.spatial` in-object | Caller passes `spatial * adj_contact` |
| Full CellChat workflow | Complete | **Communication-probability kernels only** |

---

## Installation

Python ≥ 3.10. From this folder:

```bash
python -m pip install -e ".[test]"
python -m pytest
```

Optional R goldens: install R + CellChat, put `Rscript` on `PATH`, or set `RSCRIPT`.

## Usage

```python
from cellchatfast import commun_prob, commun_prob_simple, spatial_kernel
out = commun_prob_simple(expression, labels, ligand_genes, receptor_genes, gene_names, n_boot=100, seed=1)
```

Cite Jin / Liu / Yuan et al. (CellChat). Deep dive: `OPTIMIZATION_REPORT.md`.
