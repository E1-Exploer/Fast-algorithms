# scTenifoldKnk-Fast

[scTenifoldKnk](https://github.com/cailab-tamu/scTenifoldKnk) 1.1 virtual-knockout pipeline, powered by **scTenifoldNet-Fast** kernels. Knock out genes, not your afternoon.

## Runtime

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
