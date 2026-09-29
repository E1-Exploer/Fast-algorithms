# WGCNA-Fast 0.2.2

- Normalize all TOM families in bounded row blocks, including type-2 and
  suppression paths. Workers share `working_memory_mb=64.0` MiB of scratch
  instead of simultaneously building full-size denominator temporaries.
- Preserve the original GEMM, connectivity reduction and elementwise operation
  order. Input matrices, including read-only and noncontiguous inputs, remain
  unchanged.
- Bound NaN and negative-value scan masks, and connect the existing official R
  tests to the portable `RSCRIPT`/`R`/PATH discovery helper.
- Inputs, the private adjacency, final Gram, BLAS and connectivity workspace
  are outside the normalization budget; one row is the minimum block.

# WGCNA-Fast 0.2.1

- Replace the remaining Python row walk that filled `min(k_i,k_j)-A_ij`
  with chunked broadcasts on `os.cpu_count()` workers
  (`tom_threadpool_workers`). Extra memory is `chunk×n`, not another
  full `n×n`. Never a hardcoded 8. `WGCNAFAST_TOM_JOBS` overrides.
- n=4000 unsigned/min vs frozen 0.2.0: 0.292→0.241 s (**1.21×**), max abs
  `0`. vs WGCNA 1.74 at n=400: 0.252→0.0035 s (**73×**), `5.55×10⁻¹⁶`.

# WGCNA-Fast 0.2.0

- Reworked TOM normalization as an in-place pipeline over the GEMM result.
- For the common non-`* 2` path, the private adjacency copy is reused row by
  row as the denominator, avoiding separate `denom_base`, denominator,
  numerator, zero-output, and final TOM matrices.
- All six TOM types, both denominators, suppression flags, NaNs, isolated
  nodes, and input immutability match frozen 0.1.0 exactly.
- At n=4000, warm median improves from 0.4342 s to 0.3551 s (1.22×), while
  cold-process peak RSS falls from 941,980 KiB to 442,368 KiB (53.0%).
- Expanded from 6 to 19 tests, retaining WGCNA 1.74 goldens.

# WGCNA-Fast 0.1.0

- GEMM + broadcast rewrite of WGCNA 1.74 `TOMsimilarity`.
- Types: unsigned, signed, signed Nowick, and the `* 2` variants.
- Denominators: min, mean.
- Golden tests against the installed WGCNA package.
