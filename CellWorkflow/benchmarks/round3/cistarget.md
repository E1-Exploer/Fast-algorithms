# Shared recovery over real motif rankings

This comparison concerns cisTarget recovery AUC and NES. It does not use
expression ranks as a motif database, infer a regulatory network, or run
the complete pySCENIC workflow. The current GSE131907 seed-21 800-cell slice
defines the gene list for matching; the scored rows are actual database
motifs, not those cells.

## Real input

The source is the authors' public
[`hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr` database](https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc9nr/gene_based/hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.genes_vs_motifs.rankings.feather).
Its original background is 27,015 genes. All 24,453 motifs are retained.
Hallmark v7.5 members are matched to the saved 2,000-gene, 800-cell slice
and that database; sets with at least two matched genes are retained.
This yields 49 signatures and an 897-gene member union. Their weights are
one per retained member, with 1,803 total member occurrences. The ranking matrix has shape
`24453 × 897`, stored as int16, with its original zero-based ranks unchanged.

`prepare_cistarget.py` reads the selected columns with Arrow IPC and HTTP
byte ranges: 45,036,193 bytes were retrieved from the 1,271,446,522-byte
source. Database access and gene matching are input preparation, outside
the timed comparison. `inputs.json` records the source, matching policy,
runtime and original cell identities; its companion `cell_identity.npz`
keeps the existing cell selection. A partial gene list does not change
the original rank background or the complete motif axis.

## What changed

Previously each signature separately selected its ranking columns,
converted them to float64, clipped ranks at the AUC cutoff and summed its
weighted members. `CisTargetPlan` now prepares actual-length members and
weights once, collects their unique gene union, and clips that union once
per block of motifs. It gathers the original member occurrences and uses
segmented weighted sums; repeated members are not silently removed.
The original single-signature entry points remain available unchanged.

For motif `f`, signature `s`, and its member occurrences `j`, both paths
calculate:

```text
c = round(auc_threshold × original_total_genes) - 1
AUC[f,s] = Σ_j w[s,j] × max(c - original_rank[f,g[s,j]], 0)
           / ((c+1) × Σ_j w[s,j])
NES[:,s] = (AUC[:,s] - mean(AUC[:,s])) / std(AUC[:,s], ddof=0)
```

The new path shares only the `max(c-rank, 0)` values. It retains original
database ranks, cutoff, weight sums and the complete motif axis for NES.
No motif block is normalized independently. Zero-variance signatures
retain zero NES. AUC is stored with contiguous motif columns so that each
mean and standard deviation uses the original single-signature reduction
order. This matters for nonzero constant or nearly constant AUC: changing
that order can change a tiny computed standard deviation. Segmented
weighted summation can differ slightly
from separate NumPy sums; equivalence is checked with absolute and relative
tolerances of `1e-12` in this experiment.

## Cost and limits

With `F` motifs, `S` signatures, `M` total member occurrences, `U` unique
members, and block size `B`, clipping processes `F × U` rather than
`F × M` values. Weighted reduction still visits `F × M` occurrences.
Temporary storage scales with `B × (U + M)`; the final AUC and NES arrays
each occupy `F × S` values, and their normalization also uses output-sized
temporary storage. The overall additional workspace therefore includes
both `B × (U + M)` and `F × S` terms. For many disjoint signatures, the larger
combined block can outweigh the saved clipping. The block size controls
that tradeoff. `preselected=True` and NumPy memmaps also permit callers
to load only the union and stream motif blocks, but the benchmark
materializes the same input in both arms before timing.

## Tests

The package tests cover the explicit recovery-curve identity, positive
total signed weights accepted by the old API, unequal lengths, duplicate
members, singleton sets, constant and NaN columns, original database
background, complete-axis NES, one-row and larger blocks, input ownership,
and read-only memmaps. They use small arrays. No test requires expanding
the existing 800-cell input. Cross-review added explicit nonzero-constant
and nearly constant NES cases, plus rejection of unsigned indices outside
the native index range. All 28 package tests passed in 0.17 seconds before
the final formal measurement.

## Benchmark protocol

`benchmark_cistarget.py` compares the frozen complete second-round working
tree at `work/shared-optimization-round3/baseline` with the new code. The
baseline includes the earlier uncommitted improvements; it is not merely
commit `adb0d82`. Its recorded provenance is beside that directory.

Each arm runs three fresh processes, in alternating order, with one CPU
thread. Both use the same integer ranking matrix, complete motif axis,
gene-column identities, signatures and original database size. Timing
includes output allocation, signature column selection, preparation and
scoring, and lightweight counters of the actual `np.clip` calls and input
sizes. It excludes imports, database I/O, common metadata preparation and
output serialization. There is no warmup.

Whole-process peak RSS is sampled immediately after computation and before
output serialization. macOS `ru_maxrss` is already bytes; Linux values are
converted from KiB. This includes runtime, loaded input, temporary arrays
and output, rather than reporting only one algorithm buffer.

The input contract is `rankings.npy` plus `inputs.json`. The latter records
`total_genes`, `gene_names`, `motif_names`, and `gene_sets`, each with a
`name`, column `indices`, and optional per-occurrence `weights`. Additional
database and matching provenance is copied to the report. Only original
zero-based motif ranks are valid here. Scores are saved outside the
repository in `outputs/shared-optimization-round3/cistarget`.

```bash
/Users/xiehongjie/Documents/Cell/work/cellchat-optimization/runtime/env/bin/python \
  CellWorkflow/benchmarks/round3/benchmark_cistarget.py
```

The generated `results/cistarget.json` records all six measurements, the
runtime, input provenance, settings, equivalence checks, counters and full
reproduction command.

## Measured result

The initial measurement is retained in `results/cistarget_attempt1.json`
with its original output arrays. Cross-review identified two defects:
strided multi-column normalization could return a nonzero NES for constant
AUC, and a very large unsigned gene index could wrap to a negative index.
The final code keeps each complete motif column contiguous and rejects
indices beyond the native integer range before conversion. The results
below are a fresh six-process measurement after both fixes and all 28
tests passed. Final arrays are isolated under `cistarget/attempt2`.

The 2026-09-22 measurement used NumPy 2.5.3 and Python 3.12.14 on macOS,
with 256 motifs per block. Each input already contains exactly the gene
union, so the new arm uses `preselected=True`; no extra input preparation
is charged only to the old arm. Its calls are the unchanged independent
`cistarget_auc_nes` on each signature, with preallocated final output arrays.

| Measurement | Frozen old Fast | Prepared Fast |
|---|---:|---:|
| Median scoring time | 0.213862 s | 0.121666 s |
| Individual times | 0.229100 / 0.213862 / 0.202841 s | 0.123235 / 0.121615 / 0.121666 s |
| Median whole-process peak RSS | 323.61 MiB | 156.31 MiB |
| Actual rank values passed to clipping | 44,088,759 | 21,934,341 |
| Actual clipping calls | 49 signatures | 96 motif blocks |

The median calculation is 1.758 times faster. Median whole-process peak
RSS is approximately 51.7% lower. Clipping handles 50.2% fewer values;
the larger call count reflects bounded motif blocks, not repeated gene
work. Weighted reduction still includes all 1,803 member occurrences.

All saved gene, motif and signature identities agree across all runs.
AUC and NES arrays are identical, with maximum absolute differences both
zero. The original combined absolute and relative `1e-12` tolerance was
not changed. The measured input has unit weights; weighted
and duplicate-member behavior is covered by the small tests, not a separate
real-data timing claim. These results describe this 49-signature recovery
calculation only and do not establish full cisTarget pipeline performance.
