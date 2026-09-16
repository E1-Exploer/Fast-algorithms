# NMF-Fast optimization report

## Iteration 0.2.1: SYRK Gram + host-core LAPACK

### Change

Dense Gram via `scipy.linalg.blas.dsyrk`, then `eigh(..., overwrite_a=True)`.
`nndsvd_blas_threads()` / `NMFFAST_NUM_THREADS` wraps LAPACK with
threadpoolctl at `os.cpu_count()`. Never a hardcoded 8. Scope remains
NNDSVD seed only (not `nmf()` S4).

### Validation

- 13 tests passed.
- 2000×800×20 exact vs frozen 0.2.0: 0.2616→0.2589 s (**1.01×**),
  `|W|` max abs **0**.
- Official NMF 0.28 `.nndsvd.internal` 400×200×8 vs Fast `backend="full"`:
  0.0240 vs 0.0246 s, max abs **5.95×10⁻¹⁴**.

## 0.2.0 iteration-v2: exact leading-subspace backend

### Scientific backend separation

Version 0.1.0 defaulted to randomized truncated SVD. Version 0.2.0 makes
the semantics explicit:

- `backend="exact"` (default): deterministic Gram eigenproblem plus
  Rayleigh--Ritz refinement;
- `backend="full"`: full LAPACK SVD, retained for closest R alignment;
- `backend="approx"`: the existing randomized Halko range finder.

The approximate path is never silently selected by the exact default.
Legacy `method="truncated"` and `method="full"` remain supported aliases.

### Exact algorithm

For `m >= n`, form `G = AᵀA` and compute only its largest `k`
eigenvectors `V₀`; for `m < n`, use `G = AAᵀ` symmetrically. Then:

    Q = qr(A V₀)
    U_b, S, Vᵀ = svd(Qᵀ A)
    U = Q U_b

The wide case applies the same construction from the right. This recovers
the same leading singular invariant subspace as SVD in exact arithmetic.
Rayleigh--Ritz restores orthonormal vectors after the normal-equation seed.
If the smallest retained Gram eigenvalue is within
`eps * min(m,n) * lambda_max`, the implementation falls back to full
LAPACK because normal equations square the condition number.

The asymptotic dense cost remains `O(mn min(m,n))` because forming the Gram
is cubic in the smaller dimension, but it is one GEMM plus a partial
Hermitian eigensolve and `O(mnk)` refinement rather than computing all
singular vectors. Output remains only `O((m+n)k)`.

### Validation

`pytest -q`: **13 passed**, including tall/wide exact-vs-full, sparse input,
rank-deficient fallback, legacy aliases, explicit approximate selection,
and all R NMF golden tests.

- exact vs full NNDSVD factors on benchmark matrices:
  maximum absolute difference `2.4e-13` to `5.1e-13`;
- exact vs R NMF 0.28 at 2000×800×20:
  W `<8.7e-13`, H `<9.7e-13`;
- reconstruction-norm difference vs full: at machine precision
  (`≤5e-16` in measured cases);
- shared-SVD NNDSVD algebra remains `<1e-15` vs R.

These are floating-point solver differences, not estimator changes. Repeated
or nearly repeated singular values have non-unique bases; `backend="full"`
remains available when LAPACK-near output is required.

### Fair performance

Seed 7, `OMP_NUM_THREADS=8`, `OPENBLAS_NUM_THREADS=1`, one warm-up,
three timed runs (median):

| Size | v1/full | v2 exact | R NMF | full→exact | R→exact |
|---|---:|---:|---:|---:|---:|
| 400×200×15 | 0.0114 s | 0.00341 s | 0.011 s | 3.35× | 3.22× |
| 1000×400×20 | 0.0633 s | 0.0125 s | 0.082 s | 5.05× | 6.54× |
| 2000×800×20 | 0.403 s | 0.0670 s | 0.475 s | 6.02× | 7.09× |

Fresh-process 2000×800×20 medians:

- full: 0.69 s wall, 138.4 MiB peak RSS;
- exact: 0.37 s wall, 83.7 MiB peak RSS;
- peak RSS reduction: 39.5%.

The unchanged `backend="approx"` measured 0.0214 s at 2000×800×20, but
is reported separately and is not used to claim exact speedup.

## Context

After AUCell-Fast 0.1.0. Local R NMF **0.28**, RcppML 0.3.7, sklearn
NMF (already uses randomized SVD). MAGIC / inferCNV are not installed.

## Reference defect

`NMF:::.nndsvd.internal` (seed `"nndsvd"`):

```r
s = svd(A, k, k)          # full LAPACK; s$d length is min(m, n)
for (i in seq(2, k)) {    # scalar pos/neg outer products
    ...
}
```

On this machine `svd(A, k, k)` and `svd(A)` both take ~0.4 s for
2000×800. sklearn already switched NNDSVD to `_randomized_svd`; R NMF
did not.

Lee / Brunet Euclidean updates are already `.Call` C (`euclidean_update_H/W`).
They are not the bottleneck.

## Algorithm change

1. Halko–Martinsson–Tropp range finder with per-iteration QR, then SVD
   of the small `QᵀA`. Cost `O(m n k)` (plus oversamples and power
   iterations). Sparse CSR stays sparse.
2. Vectorized Boutsidis NNDSVD: clip / norms / `termp >= termn` over
   all `k−1` components at once. Ties use R’s `>=`, not sklearn’s `>`.

## Validation

R NMF 0.28 on this machine. `pytest`: 8 passed.

| Pair | Max abs |
|---|---:|
| vectorized vs R loop on shared U,S,V | `< 10⁻¹⁵` |
| `nndsvd_from_svd` vs R (R’s SVD) | `< 10⁻¹⁵` |
| `method='full'` vs R | `< 10⁻¹³` |
| nndsvda vs R flag 1 | `< 10⁻¹³` |

## Performance

`OMP_NUM_THREADS=8`, `OPENBLAS_NUM_THREADS=1`, warmed.

| Size | Truncated | Full (NumPy) | R NMF | vs R |
|---|---:|---:|---:|---:|
| 400 × 200 × 15 | 0.002 s | 0.010 s | 0.011 s | **5.4×** |
| 1000 × 400 × 20 | 0.007 s | 0.065 s | 0.088 s | **13.2×** |
| 2000 × 800 × 20 | 0.024 s | 0.406 s | 0.508 s | **21.3×** |

## Limitations

Not a full `nmf()` replacement. Randomized SVD is not bit-identical to
LAPACK. Random densify RNG differs from R.
