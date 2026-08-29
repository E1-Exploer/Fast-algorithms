# nichenetfast 0.1.0 (2026-08-27)

## First release

Exact-equivalent acceleration of nichenetr 2.2.x ligand-activity scoring
and batched personalized PageRank. Not a new cell-cell communication model.

- Drop-in `predict_ligand_activities()` and
  `predict_single_cell_ligand_activities()` (`single = TRUE` only).
- Column-batched Wilcoxon AUROC (average ranks), ROCR-style trapezoidal
  AUPR with tie collapse on the geneset path, vectorized Pearson.
- Optional PyTorch float64 GPU (`backend = "auto"|"cpu"|"gpu"`).
- `ppr_batch()`: seed-matrix power iteration; dangling nodes teleport
  to the personalization vector.
- `cuda_available()` / `cuda_device_info()`.

## Validation (nichenetr 2.2.1.1 golden, RTX 4090)

- Ligand activity, 1,226 ligands x 200-gene set x 8,000 background:
  89.8 s nichenetr, 5.04 s CPU (18x), 2.84 s GPU (32x).
  AUROC / AUPR max |delta| < 2e-15.
- Single-cell, 1,000 cells x 200 ligands: GPU 0.28 s vs CPU 61.8 s (223x).
  AUROC / Pearson vs nichenetr: 1e-15; AUPR (no tie-collapse on the cell
  path) max |delta| ~ 9e-5, correlation 0.99997.
- PPR vs `igraph::page_rank(algo = "prpack")`, n = 800, 40 seeds:
  max relative error 2.2e-11, Pearson = 1.
- PPR scale, 15,000 nodes x 400 seeds: CPU 3.60 s, GPU 0.075 s (48x).
