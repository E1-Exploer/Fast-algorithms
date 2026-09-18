# GSVA-Fast 0.2.2

- Process ssGSEA samples in bounded blocks and normalize once over the
  complete score matrix. Preserve integer average ranks and stable ties.
- Gather real-sized gene sets for PLAGE, z-score and ssGSEA, avoiding the
  all-set padded three-dimensional arrays. PLAGE keeps the same full
  eigensolver and existing worker policy.
- Reuse the owned centered array when scaling genes.
- Add `ssgsea(..., working_memory_mb=64, sample_chunk=None)`; explicit
  `sample_chunk` overrides the temporary-workspace budget.
- Connect optional official-R tests to the existing `RSCRIPT` / `R` /
  `PATH` discovery helper.
- Complete 22 controlled GSE131907 comparisons and ablations at 2,000 and
  10,000 genes; all pass the existing accuracy criterion. At 10,000 genes,
  ssGSEA is 1.52× faster with 69.9% lower peak RSS than 0.2.1 in this single run.

# GSVA-Fast 0.2.1

- PLAGE per-set `eigh` uses `os.cpu_count()` workers when there are at
  least 200 sets (`gsva_threadpool_workers`; `GSVAFAST_NUM_THREADS`).
  Never a hardcoded 8. ssGSEA tie correction stays serial (empty-tie
  samples are cheaper than a thread-pool join).
- Medium 800×200×80×25 ssGSEA vs frozen 0.2.0: 0.0209→0.0208 s
  (**1.01×**), max abs `0`. vs GSVA 2.4.4 at 200×40×12×15: **14.5×**,
  `5.68×10⁻¹⁴`.

# GSVA-Fast 0.2.0

- Fuse ssGSEA integer average ranking and stable descending ordering into one
  stable column sort. Version 0.1.0 sorted every sample once in SciPy
  `rankdata` and again to recover walk positions.
- Preserve GSVA 2.4 tie semantics: average ranks are truncated to integer and
  original gene order is retained within descending ties.
- Add tied-expression regression coverage against Bioconductor GSVA 2.4.4.
- Fixed-seed, 8-thread, three-run warm medians: 2.06× faster than 0.1.0 at
  800×200×80×25 and 1.59× at 1500×400×120×40; output max absolute
  difference is zero.

# GSVA-Fast 0.1.0

- PLAGE via batched Gram + rank-1 eigh (GSVA 2.4 uses full `svd` per set).
- Vectorized z-score (`colSums / sqrt(k)` after one row-scale).
- Vectorized ssGSEA matching `.fastRndWalk` (no sample × set R loop).
- Golden tests vs local GSVA 2.4.
