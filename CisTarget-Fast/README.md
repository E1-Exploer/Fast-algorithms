# CisTarget-Fast

pySCENIC / ctxcore cisTarget recovery AUC and NES for **provided motif or
track rankings**. This package scores gene signatures against a ranking
database; it does not infer a gene regulatory network, load that database,
annotate motifs, or perform the complete pySCENIC workflow.

Ranks are zero-based: zero is the best rank in the original database.
`total_genes` is that database's original gene universe, even if only a
subset of columns has been loaded. An expression ranking is not a motif
ranking and cannot support the same biological interpretation.

## Single signature

The original API and its return shapes are unchanged:

```python
from cistargetfast import cistarget_auc_nes

# rankings: motifs × signature members, with original database ranks
# weights: one value per member, including any repeated members
result = cistarget_auc_nes(rankings, weights, total_genes=20000)
result.auc, result.nes  # each has shape (n_motifs,)
```

## Multiple signatures and bounded temporary memory

```python
from cistargetfast import CisTargetPlan

# Indices refer to columns of the supplied motif × gene matrix.
plan = CisTargetPlan(
    [[0, 2, 2], [2, 4]],
    weights=[[1.0, 0.5, 0.2], [1.0, 2.0]],
    total_genes=20000,
    auc_threshold=0.05,
)
result = plan.score(rankings, block_size=256)
result.auc, result.nes  # each has shape (n_motifs, 2)

# Alternatively read only these genes from the real database, in this order:
required_columns = plan.targets
# selected_rankings has columns corresponding exactly to required_columns.
result = plan.score(selected_rankings, preselected=True, block_size=256)
```

The plan copies member indices and weights once. It retains repeated
members as separate terms, stores actual lengths rather than padded sets,
and shares the rank clipping for genes that occur in multiple signatures.
Weights default to one per occurrence. As in the original API, a signature
must have a positive total weight; member weights are not silently
renormalized or deduplicated.

The ranking array may be a NumPy memmap. Each block covers motif rows, not
cells. Only the participating gene union is converted to floating point,
and the input is not modified. Reuse a plan only when the gene-column order,
signatures, weights and ranking background remain the same.

## Formula and numerical behavior

For database size `N`, cutoff `c`, motif `f`, and member occurrence `j` of
signature `s`:

```text
c        = round(auc_threshold × N) - 1
AUC[f,s] = sum_j weights[s,j] × max(c - rank[f, gene[s,j]], 0)
           / ((c + 1) × sum_j weights[s,j])
NES[:,s] = (AUC[:,s] - mean(AUC[:,s])) / std(AUC[:,s], ddof=0)
```

The former single-signature calculation clips once for every occurrence
in every signature. The prepared calculation clips the gene union once
per motif block, gathers occurrences in their original signature order,
and performs a weighted sum for each signature. The cutoff, original
database ranks, original weight sums and complete motif background are
unchanged. A zero standard deviation returns zero NES, as before. NES is
calculated after all motif blocks, never normalized separately per block.
Motif columns are stored contiguously to retain the original single-column
mean and standard-deviation reduction order, including constant AUC cases.

The formulas are equivalent; NumPy's segmented sum can introduce small
floating-point differences from separate per-signature sums. No approximate
ranking or lower-precision arithmetic is introduced.

Let `F` be motifs, `S` signatures, `M` total member occurrences, `U` unique
members, and `B` the motif block size. Values clipped fall from `F × M` to
`F × U`; weighted reductions still process `F × M` occurrences. Temporary
recovery storage scales with `B × (U + M)`, while final AUC and NES each need
`F × S` values. Their normalization also uses an `F × S` temporary array.
This bounds recovery blocks, not total process memory. Small or nearly
disjoint sets may benefit little; combining many sets can use more memory
than one independent set unless the block size is chosen appropriately.


## This machine (paper-benchmark)

**Machine:** `AMD EPYC 7543 32-Core Processor`, 16 logical CPUs, `MemTotal` 96806260 kB (from `/proc/cpuinfo` and `/proc/meminfo`).

**Protocol:** three fresh processes; Fast then official within each repeat; `OPENBLAS` / `OMP` / `MKL` / algorithm threads = 1; kernel time after import and after data are in memory, before writes. Report median and the three times; peak RSS when recorded (`/usr/bin/time -v`, includes the interpreter).

### 5-motif test feather (timed; **pass**)

**Parameters:** ctxcore mc9nr **test** feather (5 motifs), **not** Hallmark and **not** full hg38; 25 frozen PBMC genes and two signatures; recovery AUC/NES vs ctxcore.

| Arm | Three kernel times (s) | Median (s) | Peak RSS (kB) |
|---|---|---:|---|
| Fast | 0.000463, 0.000427, 0.000468 | 0.000463 | 138792, 138640, 139592 (Fast median RSS ~135.5 MB in RESULTS) |
| Official | 4.982724, 4.599482, 4.761755 | 4.761755 | 337472, 337256, 336740 |

**Numeric:** max abs `0.0`, **pass**. This is **not** a full-database benchmark.

### Full hg38 mc9nr (~1.27 GB) — **censored**

Download failed / incomplete (`partial_bytes=0`; connect timeout). **No full-DB kernel time is claimed.** See `MISSING_RUNS.md` / `cistarget_db/download_attempt.log`.

Round-3 prepared-API numbers elsewhere remain **historical**.

## Validation and reproduction

Run `PYTHONPATH=src python -m pytest tests -q` from this package directory.
Tests cover the explicit recovery curve identity, uneven and repeated
members, weights, original background size, complete-axis NES, different
block sizes, input ownership and read-only memmaps. All examples in these
unit tests are small synthetic formula checks, not biological analyses.
All 28 tests passed, including nonzero constant and nearly constant AUC
normalization and rejection of overflowing unsigned gene indices.

The third-round comparison uses the complete frozen second-round Fast
working tree as its baseline. Its script, measurement protocol and real
motif input provenance are documented in
[`../CellWorkflow/benchmarks/round3/cistarget.md`](../CellWorkflow/benchmarks/round3/cistarget.md).
It compares old independent signature scoring with the new prepared API;
it does not time the database download or complete cisTarget pipeline.

On the real hg38 database input (24,453 motifs, 49 matched Hallmark sets,
897 unique genes; original background 27,015 genes), three fresh processes
per arm with one CPU thread gave the final measurements below. They follow
fixes preserving constant-column NES behavior and rejecting overflowing
input indices; the initial report is retained as `cistarget_attempt1.json`.

| Measurement | Frozen old Fast | Prepared Fast |
|---|---:|---:|
| Median scoring time | 0.21386 s | 0.12167 s |
| Median whole-process peak RSS | 323.61 MiB | 156.31 MiB |
| Actual rank values clipped | 44,088,759 | 21,934,341 |

That is 1.76 times faster for this input, with 51.7% lower whole-process
peak RSS. Both AUC and NES are identical. The original `atol=rtol=1e-12`
check was not relaxed. The detailed report records all runs, scope, source
data and reproduction instructions.

## Earlier measurements

`benchmarks/paper_scale_ladder.json`, `实验计划.md`, and the earlier shared
`five_kernels` experiment tested the recovery formula using synthetic or
cell-expression rankings. Their row counts were described as cells.
**These are recovery-kernel checks, not real motif enrichment results.**
They do not establish a full cisTarget speedup. The old paper-scale table
also mixed ctxcore import/startup work into its reference timing and should
not be compared directly with the current I/O-excluded kernel measurements.
Cell-wise AUCell remains a separate package, `aucellfast`.
