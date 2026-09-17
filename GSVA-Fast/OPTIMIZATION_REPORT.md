# GSVA-Fast optimization report

## Iteration 0.2.1: PLAGE eigh pool (ssGSEA ranking unchanged)

### Change

PLAGE per-set `eigh` pools only if `n_sets ≥ 200`
(`gsva_threadpool_workers`; `GSVAFAST_NUM_THREADS`). Never a hardcoded 8.
ssGSEA tie correction stays serial (empty-tie samples are cheaper than a
join). No kernel GSVA.

### Validation

- 10 tests passed.
- ssGSEA 800×200×80×25 vs frozen 0.2.0: 0.0209→0.0208 s (**1.01×**),
  max abs **0**.
- Official GSVA 2.4.4 ssGSEA 200×40×12×15: 0.0830 vs Fast 0.0057 s
  (**14.5×**), max abs **5.68×10⁻¹⁴**.

## 0.2.0 iteration-v2: fused exact ssGSEA ranking

The 0.1.0 ssGSEA path first called SciPy `rankdata` independently for every
sample and then performed a second stable sort of those ranks to obtain walk
positions. Both passes are `O(s g log g)` and move the full genes × samples
matrix.

Version 0.2.0 performs one stable ascending column sort. Its permutation gives
1-based ranks directly and, reversed by value group, gives stable descending
positions. Only tied runs are corrected: each run receives its average rank,
then integer truncation reproduces GSVA's `mode(R) <- "integer"`; original gene
order is retained within descending ties. This is an exact data-layout rewrite:
the ssGSEA estimator and asymptotic complexity remain `O(s g log g)`, but the
leading sort count falls from two to one.

Validation adds tied-expression and official-GSVA regression coverage.
All **9 tests pass**. Tied random integer expression and continuous
inputs both match GSVA 2.4.4 within `1e-12`; v1 and v2 are bit-identical on the
fixed benchmark (`max abs = 0`).

Warm results below use seed 7, `OMP_NUM_THREADS=8`,
`OPENBLAS_NUM_THREADS=1`, one warm-up, and three timed repetitions (median).
The official R process is warmed and likewise measured three times.

| genes × samples × sets × set size | v1 | v2 | v1→v2 | GSVA 2.4.4 | official→v2 |
|---|---:|---:|---:|---:|---:|
| 800 × 200 × 80 × 25 | 0.0437 s | 0.0212 s | 2.06× | 0.423 s | 20.0× |
| 1500 × 400 × 120 × 40 | 0.1619 s | 0.1017 s | 1.59× | 1.010 s | 9.93× |

Cold process wall time at 1500 × 400 × 120 × 40 was 0.68 s median for v1
and 0.66 s median for v2. Peak RSS was 165.6 MiB for v1 and 180.2 MiB for
v2: the fused path is faster but uses about 14.7 MiB (8.9%) more peak memory
for simultaneous rank and permutation arrays. No memory improvement is claimed.

Rejected iteration-v2 attempts are reported, not published as wins:

- Batched PLAGE `eigh` grouped by set size was 0.81×, 0.82×, and 0.99× the
  v1 speed on three audited workloads, so the scalar LAPACK dispatch was kept.
- A safeguarded vectorized Newton replacement for scTenifoldNet secular
  bisection was slower at 400 × 200 and lost valid sign brackets on clustered
  spectra. It was fully reverted; no scTenifoldNet v2 is published.

## Context

After NMF-Fast 0.1.0. Local Bioconductor GSVA **2.4.4**. MAGIC /
inferCNV are not installed. slingshot / palantir were skipped.

## Reference defects

1. **PLAGE** (`rightsingularsvdvectorgset`): `svd(Z[set, ])` then
   `s$v[, 1]`. Full economy SVD per gene set; only the leading right
   vector is used.
2. **ssGSEA**: the Barbie walk `.fastRndWalk` is already closed form,
   but GSVA `lapply`s samples and `vapply`s gene sets with `match` /
   `order`.
3. **z-score**: `lapply` + `colSums(Z[set, ]) / sqrt(k)` after the
   same row-scale.

Kernel GSVA is compiled C (`gsva_score_genesets_R`) and is not the
target.

## Algorithm change

- PLAGE: batched gather, Gram `Z_s Z_s^T` (`g × g`), one `eigh` for
  the leading pair, `v = Z_s^T u`. Same vector as SVD, no unused
  singular vectors.
- ssGSEA: one `colRanks`-compatible rank matrix, one stable argsort,
  padded gather of weights and ranks, closed-form in/out walk.
- z-score: the same padded gather / row sum.

## Validation

GSVA 2.4.4 on this machine. `pytest`: 7 passed.

| Pair | Max abs |
|---|---:|
| z-score vs `GSVA:::zscore` | `< 10⁻¹²` |
| PLAGE vs `GSVA:::plage` (sign-aligned) | `< 10⁻¹²` |
| ssGSEA raw vs `normalization=FALSE` | `< 10⁻¹²` |
| ssGSEA range-normalized vs R | `< 10⁻¹²` |

## Performance

`OMP_NUM_THREADS=8`, `OPENBLAS_NUM_THREADS=1`, warmed R.

| Method | Size (genes × samples × sets × set size) | Fast | R GSVA | Speedup |
|---|---|---:|---:|---:|
| ssGSEA | 800 × 200 × 80 × 25 | 0.044 s | 0.446 s | **10.3×** |
| ssGSEA | 1500 × 400 × 120 × 40 | 0.132 s | 1.114 s | **8.4×** |
| PLAGE | 800 × 200 × 80 × 25 | 0.008 s | 0.037 s | **4.9×** |
| PLAGE | 1500 × 400 × 120 × 40 | 0.035 s | 0.162 s | **4.6×** |
| z-score | 800 × 200 × 80 × 25 | 0.002 s | 0.015 s | **8.8×** |
| z-score | 1500 × 400 × 120 × 40 | 0.018 s | 0.046 s | **2.6×** |

## Limitations

Not an S4 / `gsvaParam` wrapper. Kernel GSVA is omitted. PLAGE sign
must be aligned before comparing matrices.
