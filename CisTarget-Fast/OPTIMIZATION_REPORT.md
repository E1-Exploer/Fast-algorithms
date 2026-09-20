# CisTarget-Fast optimization report

## 0.1.0

### Reference defect

ctxcore builds a recovery curve with `bincount` + `cumsum` per feature.
The AUC only reads `Σ_k<cutoff rcc[k]`, which equals
`Σ_g w_g max(cutoff − rank_g, 0)`.

### Algorithm change

Closed-form clip and weighted sum (A+B). NES is a z-score over features.

### Validation

`tests/test_recovery.py` vs an explicit recovery-curve sum: max-abs ~0.

### Limitations

No ranking DB I/O, no leading-edge table. GENIE3 is out of scope.
