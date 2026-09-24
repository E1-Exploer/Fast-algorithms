# PAGODA2-Fast

PC1 variance stage of pagoda2 `testPathwayOverdispersion`: shared column means, a leading Gram eigenvalue per gene set, and a separate same-width random control for each set.

Not included: `scde` error models, effective-cell fitting, Wishart p-values, or aspect clustering. The installed pagoda2 method stops without `scde`, so the official arm in the paper benchmark is the same `irlba` centering step pagoda2 calls, not the full method.

Random controls are per set. Comparisons that need identical draws pass `control_indices`.

Paper benchmark protocol: [`../benchmarks/paper_benchmark/PROTOCOL.md`](../benchmarks/paper_benchmark/PROTOCOL.md).

## This machine (paper-benchmark)

**Machine:** `AMD EPYC 7543 32-Core Processor`, 16 logical CPUs, `MemTotal` 96806260 kB (from `/proc/cpuinfo` and `/proc/meminfo`).

**Protocol:** three fresh processes; Fast then official within each repeat; `OPENBLAS` / `OMP` / `MKL` / algorithm threads = 1; kernel time after import and after data are in memory, before writes. Report median and the three times; peak RSS when recorded (`/usr/bin/time -v`, includes the interpreter).

**Parameters:** Hallmark; ≤20 sets of width 10–200; 5 per-set controls; shared column means. Two PC1 definitions are labeled separately.

### `pagoda_pc1` — Fast Gram leading singular value vs official `irlba` (`exact_vs_irlba`)

| Subset | Fast median (s) | Fast three (s) | Official median (s) | Official three (s) | Fast RSS median | max abs | numeric |
|---|---:|---|---:|---|---:|---:|---|
| pbmc3k `c800_g2000` | 0.022962 | 0.024045, 0.022481, 0.022962 | 0.253 | 0.338, 0.253, 0.252 | 77.1 MB | 9.04e-9 | exact_vs_irlba |
| ov_cd4 `c788_g2000` | 0.025608 | 0.025608, 0.026915, 0.025523 | 0.334 | 0.334, 0.268, 0.406 | 76.8 MB | 1.41e-9 | exact_vs_irlba |

### `pagoda_pc1_irlba` — both arms call R `irlba` (author-matched)

| Subset | Fast median (s) | Fast three (s) | Official median (s) | Official three (s) | Fast RSS median | max abs | numeric |
|---|---:|---|---:|---|---:|---:|---|
| pbmc3k `c800_g2000` | 1.018719 | 0.946784, 1.018719, 1.071660 | 0.287 | 0.361, 0.263, 0.287 | 178.0 MB | 8.70e-9 | pass |
| ov_cd4 `c788_g2000` | 1.377905 | 1.592420, 0.943451, 1.377905 | 0.333 | 0.422, 0.333, 0.252 | 178.7 MB | 2.05e-8 | pass |

### Full `pagoda2::testPathwayOverdispersion` (official note)

Full pathway overdispersion now runs on integer counts after `adjustVariance` (earlier segfault was log-normalized input without variance weights). Three official processes, **median kernel 0.167 s**, 10 pathways in the returned table. Fast still covers only the PC1 stage rows above.

