# NicheNet-Fast optimization report

## Scope

Exact-equivalent acceleration of nichenetr 2.2.x ligand-activity scoring
and batched personalized PageRank. Multi-ligand random forest
(`single = FALSE`) is not reimplemented.

## Algorithm / implementation changes

nichenetr scores one ligand at a time through ROCR + `caTools::trapz` +
`cor.test` + `limma::wilcoxGST`. Single-cell mode repeats that per cell.

NicheNet-Fast:

- column-batched Wilcoxon AUROC (average ranks) and Pearson (one GEMM);
- trapezoidal AUPR with ROCR tie-collapse on the geneset path;
- single-cell: rank the ligand–target matrix once, then `Y %*% ranks`;
- optional PyTorch FP64 GPU;
- personalized PageRank as a batched power iteration.

These are batched / data-layout rewrites of the same estimators, not a
new communication model.

## Validation (nichenetr 2.2.1.1, RTX 4090)

| Task | nichenetr | CPU | GPU | Max error |
|---|---:|---:|---:|---|
| Ligand activity, 1,226 × 200 genes | 89.8 s | 5.04 s (18×) | 2.84 s (32×) | AUROC/AUPR/Pearson `< 2×10⁻¹⁵` |
| Single-cell, 1,000 × 200 ligands | ~2.3 h (extrapolated) | 61.8 s | 0.28 s | AUROC/Pearson `10⁻¹⁵`; AUPR ~`9×10⁻⁵` (no tie-collapse on cell path) |
| PPR, 800 nodes × 40 seeds vs igraph prpack | — | — | — | rel. `2.2×10⁻¹¹`, Pearson = 1 |
| PPR, 15,000 × 400 seeds | — | 3.60 s | 0.075 s (48×) | — |

Numbers are from the 2026-08-27 release notes / README on this machine.
This packaging pass did not re-run those wall-clock jobs.
