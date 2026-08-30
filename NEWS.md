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
