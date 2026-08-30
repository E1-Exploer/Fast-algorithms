# NicheNet-Fast

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

Exact-equivalent CPU/GPU acceleration of [nichenetr](https://github.com/saeyslab/nichenetr) ligand-activity scoring and batched personalized PageRank.

> This is **not** a new cell–cell communication algorithm.  
> Ligand–target priors, Wilcoxon AUROC, trapezoidal AUPR, Pearson, and
> personalized PageRank follow Browaeys, Saelens & Saeys (2020) / nichenetr 2.2.x.

GitHub: https://github.com/E1-Exploer/NicheNet-Fast  
R package name: **`nichenetfast`**.

## Highlights

Measured against nichenetr 2.2.1.1 on an RTX 4090 (FP64) with the v2
`ligand_target_matrix` (33,354 targets × 1,226 ligands):

| Task | nichenetr | NicheNet-Fast CPU | NicheNet-Fast GPU |
|---|---:|---:|---:|
| Ligand activity, 1,226 ligands × 200-gene set | 89.8 s | 5.04 s (**18×**) | 2.84 s (**32×**) |
| Single-cell, 4,000 genes × 200 ligands × 200 cells | — | **2.68 s** (0.1.0: 14.87 s) | 2.75 s exact / 0.031 s explicit no-tie approximation |
| PPR, 15,000 nodes × 400 seeds (100 iter) | — | 3.60 s | **0.075 s (48×)** |

Geneset path vs nichenetr: AUROC / AUPR / Pearson max ‖Δ‖ < 2×10⁻¹⁵.  
PPR vs `igraph::page_rank(algo="prpack")`: max relative error 2×10⁻¹¹, Pearson = 1.  
Single-cell 0.2.0 reuses one stable ligand ordering across all cells and
collapses tied scores exactly: warm CPU speedup is **5.55×**, no-tie AUPR
error is `<4.9×10⁻¹⁷`, and tied AUPR error versus the exact geneset scorer
is `<2.8×10⁻¹⁷`.
No NVIDIA GPU? `backend = "cpu"` still works (NumPy / SciPy).

## Install

Python 3.10+ with `numpy` and `scipy` is required. GPU needs PyTorch with CUDA.

```bash
pip install numpy scipy
# optional
pip install torch
```

```r
# install.packages("devtools")
devtools::install_github("E1-Exploer/NicheNet-Fast")
```

Point reticulate at the interpreter that has those packages, if it is not
the one R would pick by default:

```r
Sys.setenv(NICHENETFAST_PYTHON = "/path/to/python")  # optional
# or: Sys.setenv(RETICULATE_PYTHON = "/path/to/python")
```

## Runtime

```r
library(nichenetfast)

cuda_available()
# cuda_device_info()

ligand_activities <- predict_ligand_activities(
  geneset = geneset_oi,
  background_expressed_genes = background,
  ligand_target_matrix = ligand_target_matrix,
  potential_ligands = potential_ligands,
  backend = "auto"   # "gpu" | "cpu" | "auto"
)

single_cell <- predict_single_cell_ligand_activities(
  cell_ids, expression_scaled, ligand_target_matrix, potential_ligands,
  backend = "auto", aupr_ties = TRUE
)
```

`backend = "auto"` uses CUDA when it is visible **and** the problem is large
(`n_genes * n_ligands >= 5e6`, or the equivalent single-cell batch).

`single = FALSE` (multi-ligand random forest) is not reimplemented — call
nichenetr for that path.

## What changed (implementation only)

nichenetr scores **one ligand at a time** through `ROCR` + `caTools::trapz` +
`cor.test` + `limma::wilcoxGST` + iRegulon, then keeps only AUROC, AUPR,
AUPR_corrected, and Pearson. Single-cell mode repeats that for every cell.

NicheNet-Fast:

- Column-batched Wilcoxon AUROC (average ranks) and Pearson (one GEMM)
- Trapezoidal AUPR with ROCR tie-collapse on the geneset path
- Single-cell: one stable sort supplies average ranks and exact tied
  threshold endpoints; cell batches reuse it for AUROC/AUPR/Pearson
- Optional PyTorch FP64 GPU
- Personalized PageRank as a batched power iteration

`aupr_ties = TRUE` is the exact default on CPU and GPU. Setting it to
`FALSE` explicitly requests stable tie-breaking rather than ROCR tie
collapse; this can be much faster on GPU but is approximate when priors
contain tied scores.

Cite the original NicheNet method in papers; cite this repository for the
implementation.

## Citation

Browaeys R, Saelens W, Saeys Y. NicheNet: modeling intercellular communication
by linking ligands to target genes. *Nature Methods* (2020).
doi:10.1038/s41592-019-0667-5
