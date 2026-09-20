# UCell-Fast optimization report

## 0.1.0

### Reference defect

UCell ranks once per cell chunk then loops signatures in R. The U
statistic is a clipped rank sum.

### Algorithm change

One `rankdata` (A, D). Closed-form U from the rank sum (B).

### Validation

Formula tests including ties, missing-gene impute, and negative-set clip.
500 genes × 800 cells × 25 sets vs per-cell Python loops: max-abs 0,
0.0009 s vs 0.169 s.

### Limitations

Does not parse `GENE-` name suffixes; pass `(pos, neg)` index tuples.
kNN smoothing is a downstream smoother, not this Φ.
