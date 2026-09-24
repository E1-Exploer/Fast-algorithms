# singscore-Fast

Partial kernel for [singscore](https://doi.org/10.1186/s12859-018-2435-4) `rankGenes` + `simpleScore` / `multiScore`. Not stable-gene centering, unknown-direction mode, or plots.

One `ties.method="min"` ranking is reused across signatures. Means are batched. MAD stays a median absolute deviation (R constant 1.4826), not a sum. NumPy `rankdata(method="min")` matches `matrixStats::colRanks`.

Paper benchmark protocol: [`../benchmarks/paper_benchmark/PROTOCOL.md`](../benchmarks/paper_benchmark/PROTOCOL.md).

## This machine (paper-benchmark)

**Machine:** `AMD EPYC 7543 32-Core Processor`, 16 logical CPUs, `MemTotal` 96806260 kB (from `/proc/cpuinfo` and `/proc/meminfo`).

**Protocol:** three fresh processes; Fast then official within each repeat; `OPENBLAS` / `OMP` / `MKL` / algorithm threads = 1; kernel time after import and after data are in memory, before writes. Report median and the three times; peak RSS when recorded (`/usr/bin/time -v`, includes the interpreter).

**Parameters:** frozen subsets; Hallmark 7.5 (one KEGG row on PBMC); official singscore 1.30 `rankGenes` + `simpleScore`; pass if max abs < 1e-6.

| Subset | Sets | Fast median (s) | Fast three (s) | Official median (s) | Official three (s) | Fast RSS median | max abs | numeric |
|---|---|---:|---|---:|---|---:|---:|---|
| pbmc3k `c800_g2000` | hallmark | 0.094082 | 0.094539, 0.094082, 0.087340 | 2.725 | 2.828, 2.599, 2.725 | 162.2 MB | 0.0 | pass |
| pbmc3k `c800_g2000` | kegg | 0.100644 | 0.097116, 0.103121, 0.100644 | 7.307 | 7.023, 8.550, 7.307 | 162.2 MB | 0.0 | pass |
| kang `c800_g2000` | hallmark | 0.085926 | 0.085926, 0.080729, 0.087010 | 2.619 | 2.568, 2.619, 2.790 | 162.4 MB | 0.0 | pass |
| luad `c800_g2000` | hallmark | 0.104084 | 0.104084, 0.096822, 0.109080 | 3.082 | 2.916, 3.093, 3.082 | 162.0 MB | 0.0 | pass |
| ov_cd4 `c788_g2000` | hallmark | 0.104834 | 0.102100, 0.110686, 0.104834 | 3.260 | 3.581, 3.005, 3.260 | 161.3 MB | 0.0 | pass |
| gse39582 `n585_g2000` | hallmark | 0.129237 | 0.129237, 0.126999, 0.136066 | 2.407 | 2.407, 2.169, 2.434 | 162.8 MB | 0.0 | pass |
| gse17536 `n177_g2000` | hallmark | 0.048322 | 0.050122, 0.048322, 0.045869 | 0.696 | 0.717, 0.664, 0.696 | 121.0 MB | 0.0 | pass |

Thread-scan rows (4 / 16) are in `RESULTS.md` and are not averaged with the 1-thread table. Unpublished mouse samples are excluded from this README.

