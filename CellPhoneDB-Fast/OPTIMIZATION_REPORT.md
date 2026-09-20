# CellPhoneDB-Fast optimization report

## 0.1.0

### Reference defect (unchanged estimator)

Official statistical analysis materialises cluster means, then a Python
loop over ligand–receptor rows and a list of shuffled-mean DataFrames.
The p-value only reads the count of `shuffled > real`.

### Algorithm change

Cluster means are `X @ onehot / n_c` (A). Pair scores are a broadcast
outer mean. Permutations accumulate an integer count (B) and overwrite
the mean buffer (C). One label shuffle is shared by all pairs (D).

### Validation

`tests/test_statistical.py` vs a naive triple loop, seed 21: max-abs 0
on means, percent mask, and p-values. Same host: 800 cells × 10
clusters × 30 LR × 80 permutations, Fast 0.0095 s vs naive permutation
loop 0.083 s (8.7×).

### Limitations

Not the CellPhoneDB database, DEG mode, or microenvironment filter.
LIANA's arithmetic mean of partner means is a **different** Φ.
