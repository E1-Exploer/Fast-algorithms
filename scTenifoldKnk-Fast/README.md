# scTenifoldKnk-Fast

[scTenifoldKnk](https://github.com/cailab-tamu/scTenifoldKnk) 1.1 virtual-knockout pipeline, powered by **scTenifoldNet-Fast** kernels. Knock out genes, not your afternoon.

## Runtime (historical)

| Cells | Genes | Official (published) | Local Fast |
|------:|------:|---------------------:|-----------:|
| 300 | 1000 | 3.45 min | 1.58 s |
| 1000 | 1000 | 4.25 min | 2.13 s |
| 1000 | 5000 | 171.88 min | 16.01 s |
| 2500 | 5000 | 175.29 min | 15.25 s |
| 5000 | 5000 | 188.88 min | 22.67 s |
| 5000 | 7500 | 189.51 min | 32.36 s |
| 7500 | 5000 | 615.45 min | 18.65 s |
| 7500 | 7500 | 616.12 min | 43.92 s |

## How we go faster

### Trick

- No reinvented secular PCR — `makeNetworks` calls Fast `pcNet`
- Vectorized `strictDirection` / row-zero KO
- **0.2.0**: CSR sparse nets; cached manifold degrees; `sc_tenifold_knk_many` **shares the WT tensor**
- **0.2.1**: `make_networks` and multi-KO scoring on `os.cpu_count()` workers (BLAS pinned to 1 per net)
- **2026-09-18 CPU/memory update**: share WT statistics across row knockouts,
  remove redundant network copies, and bound direction-filter temporaries.
  Only short correctness checks have run; planned large comparisons are in
  [实验计划.md](实验计划.md). The speed figures below are historical results.

### Numbers (`pytest` 11 passed)

| Job | v0.1 | v0.2 | Speedup |
|---|---:|---:|---:|
| Single KO, 200 genes | 0.164 s | 0.104 s | **1.57×** |
| 8 KO batch @200 | 1.176 s | 0.251 s | **4.68×** |
| vs R `makeNetworks` (small) | — | — | ~**7×** (v1 report) |

WT/KO vs v1: error **0**.

## Vs the original

| | Original scTenifoldKnk 1.1 | This repo |
|---|---|---|
| KO / direction / manifold / dRegulation | R | **Same** (fixed-network downstream tested) |
| pcNet | scTenifoldNet 1.4 | **scTenifoldNet-Fast** (secular etc.) |
| Cell resampling | `set.seed` + `sample.int` | NumPy — **not** bit-identical; replay with `cell_indices=` |
| CP init | `rnorm` | Same as Net-Fast: share factors for iter-by-iter match |
| QC | `scQC` | Approx fivenum hinges; demos often use `qc=False` |
| `plotKO` etc. | Yes | **Not shipped** |
| Deps | Standalone R package | Install sibling `scTenifoldNet-Fast` **first** |
| Newton secular | — | **Not** rewritten — follows Net-Fast |

---


## This machine (paper-benchmark)

**Machine:** `AMD EPYC 7543 32-Core Processor`, 16 logical CPUs, `MemTotal` 96806260 kB (from `/proc/cpuinfo` and `/proc/meminfo`).

**Protocol:** three fresh processes; Fast then official within each repeat; `OPENBLAS` / `OMP` / `MKL` / algorithm threads = 1; kernel time after import and after data are in memory, before writes. Report median and the three times; peak RSS when recorded (`/usr/bin/time -v`, includes the interpreter).

No new author-matched scTenifoldKnk paper-benchmark medians were recorded on this host for the GSE131907 slice (same missing-slice note as scTenifoldNet-Fast). The cell×gene table under **Runtime (historical)** stays historical and is not replaced by this section.

## Installation

Python ≥ 3.10. Install **scTenifoldNet-Fast** first, then this package:

```bash
python -m pip install -e "../scTenifoldNet-Fast"
python -m pip install -e ".[test]"
python -m pytest
```

Optional R goldens: `Rscript` on `PATH` or `RSCRIPT`, plus scTenifoldKnk / scTenifoldNet.

## Usage

```python
from sctenifoldknkfast import sc_tenifold_knk, sc_tenifold_knk_many
result = sc_tenifold_knk(counts, gene_ko="GATA1", gene_names=ids, qc=False)
batch = sc_tenifold_knk_many(counts, ["GATA1", "SPI1"], gene_names=ids)
```

`knockout_tensor_network(raw_tensor, ["GATA1", "SPI1"], gene_names=ids)`
continues from an existing directed CP output. Supply the tensor **before**
Net's symmetrization and before Knk's direction filter or transpose. The
function copies it, preserves Knk's direction/transpose rules, and shares
the WT matrix across all knockouts. Upstream filtering, gene order,
resampling, quantile and CP settings must describe the desired experiment.
The explicit common-configuration example is in
[`CellWorkflow`](../CellWorkflow/src/cellworkflow/network.py); existing
`sc_tenifold_knk` and `sc_tenifold_knk_many` defaults remain unchanged.

Cite Osorio / Cai et al. Deep dive: `OPTIMIZATION_REPORT.md`.

## Returning regulation scores without retaining knockout networks

`sc_tenifold_knk`, `sc_tenifold_knk_many` and `knockout_tensor_network` accept
`scores_only=True`. The default remains False. In score-only mode the
result retains `regulation`, `gene_names` and `manifold_info`; `wild_type`,
`knockout`, `manifold` and `networks` are None, including when
`keep_networks=True` was also supplied.

For the structured path with unique gene names, the knockout is represented
by the shared wild-type matrix and the outgoing row to clear. No dense
gene × gene knockout matrix is allocated. Coordinates are still computed
to obtain the same regulation scores, then released. Explicit dense/net
backends and the duplicate-name fallback still construct a temporary
knockout matrix because their original algorithms require it; they only
benefit from omitting retained outputs. No eigensolver, gene matching,
direction, rounding or knockout semantics are changed by this option.

```python
scores = sc_tenifold_knk_many(
    counts, ["GATA1", "SPI1"], gene_names=ids, scores_only=True,
)
regulation = scores[0].regulation
```

The fresh-process baseline comparison is in
[`benchmark_tenifold.py`](../CellWorkflow/benchmarks/round2/benchmark_tenifold.py).

On the saved GSE131907 seed-21 input, using the first 128 selected genes
and three KO genes, the structured path constructs **3 → 0** dense KO
matrices. Retained WT/KO/coordinate arrays fall from **536,576 → 0 bytes**.
Regulation and eigenvalue arrays are bit-identical when both benchmark
arms use the same explicit seed-21 ARPACK initial vector; this controls
the solver's otherwise unspecified random start without changing package
defaults.

Across three fresh single-thread processes per arm, median time is
0.01093 → 0.01089 s and whole-process peak RSS is **102.36 → 105.86 MiB**.
This small case establishes removal of the arrays, not an overall RSS or
speed improvement. Scores and alignment metadata still occupy memory.
The unchanged default Net + three-KO workflow also returns bit-identical
recorded outputs on 128 genes and the same 800 cells split 400/400; it
takes 0.08827 → 0.08868 s. This is not a full 2000-gene workflow test.
See [measurements, retained bytes and comparisons](../CellWorkflow/benchmarks/round2/results/tenifold.json).
