# Third-party notices

CellChat-Fast does not include CellChat source. It reproduces the Hill
communication score, complex/cofactor reductions, spatial `1/d`
kernel, bootstrap comparison, and the GNU R 4.x default
Mersenne-Twister `set.seed` / Rejection `sample.int` used by
CellChat 2.2 `computeCommunProb` to permute cell indices.

- CellChat (GPL), Jin / Yuan lab
- GNU R (GPL) RNG.c / random.c algorithms (Matsumoto–Nishimura MT19937
  with Ripley's initialization; Rejection `R_unif_index`)
- NumPy (BSD-3-Clause)

Cite Jin S. *et al.* Inference and analysis of cell-cell communication
using CellChat. *Nature Communications* (2021).
