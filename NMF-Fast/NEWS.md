# NMF-Fast 0.2.1

- Build the Gram with BLAS `dsyrk` (one triangle) instead of a full GEMM,
  then `eigh(..., overwrite_a=True)`. LAPACK/BLAS threads follow
  `os.cpu_count()` (`nndsvd_blas_threads`; `NMFFAST_NUM_THREADS`).
  Never a hardcoded 8.
- Medium 2000×800×20 exact vs frozen 0.2.0: 0.262→0.259 s (**1.01×**),
  `|W|` max abs `0`. vs R NMF 0.28 `.nndsvd.internal` at 400×200×8:
  max abs `5.95×10⁻¹⁴` (`backend="full"`).

# NMF-Fast 0.2.0

- Make a deterministic, mathematically exact Gram eigenproblem plus
  Rayleigh--Ritz refinement the default `backend="exact"`.
- Compute only the leading `k` eigenvectors, then recover orthonormal singular
  vectors through a thin QR and small SVD; fall back to full LAPACK when the
  retained spectrum is numerically rank deficient.
- Rename the randomized range finder to explicit `backend="approx"`; it no
  longer silently occupies the default exact path.
- Keep `backend="full"` for closest LAPACK/R numerical alignment and preserve
  legacy `method="full"` / `method="truncated"` keyword aliases.
- Exact backend is 3.35×–6.02× faster than v1 full on tested dense matrices;
  2000×800×20 peak RSS drops from 138.4 MiB to 83.7 MiB.

# NMF-Fast 0.1.0

- Vectorized NNDSVD matching R NMF 0.28 `.nndsvd.internal`.
- Randomized range-finder SVD (`O(mnk)`) instead of R `svd(A, k, k)`
  which still runs a full LAPACK decomposition.
- Sparse CSR path does not densify `A`.
- Golden tests vs local NMF 0.28 (from-SVD max abs `< 10^{-15}`).
