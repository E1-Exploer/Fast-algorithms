# AddModuleScore-Fast optimization report

## 0.1.0

### Reference defect (unchanged estimator)

Seurat samples control genes in a Python-infeasible R RNG stream and
then reduces two submatrices with `colMeans`. The score only reads those
two means.

### Algorithm change

Bins are computed once (D). The score is a pair of reductions (A). The
sufficient control object is the unique index set (B).

### Validation

Mean-difference identity vs explicit `X[:, idx].mean`; shared-bin
sampling uniqueness; optional R `cut_number` check when ggplot2 exists.

### Limitations

NumPy sampling is not Seurat `sample()`. Pass `control_indices` for an
exact given control set.
