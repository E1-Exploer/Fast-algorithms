# WGCNA and GSVA on fixed GSE131907 slices

The [published results summary](RESULTS.md) covers GSVA, Arboreto and
scTenifoldNet (historical WGCNA numbers remain in that file). Raw data, generated matrices and local runtime environments
are not included in this repository update.

AddModuleScore and CisTarget use the **same
seed-21 GSE131907 slices** on the test machine. Procedure and `config.env`
template: [five_kernels](five_kernels/README.md). Do not mix those walls with
the synthetic 7500×7500 ladders.

These scripts reuse the existing seed-21, 800-cell slices at 2,000 and 10,000
genes. They never resample the cells or genes. Prepare the inputs once, then
run each algorithm separately while no other benchmark is running.

```sh
"$PY" prepare_wgcna_gsva.py --slices "$SLICE_DIR" \
  --output-root "$OUT_ROOT" --gmt "$HALLMARK_GMT"

R_LIBS_USER="$R_LIB" "$PY" suite_wgcna_gsva.py \
  --python "$PY" --rscript "$RS" --source-root "$FAST_ROOT" \
  --baseline-root "$BASELINE_ROOT" --output-root "$OUT_ROOT" --algo WGCNA

R_LIBS_USER="$R_LIB" "$PY" suite_wgcna_gsva.py \
  --python "$PY" --rscript "$RS" --source-root "$FAST_ROOT" \
  --baseline-root "$BASELINE_ROOT" --output-root "$OUT_ROOT" --algo GSVA
```

`FAST_ROOT` is the current checkout; `BASELINE_ROOT` contains the unmodified
packages saved before the optimization. Record the original commit and save
the modified source before measuring. The scripts do not commit or push.
The measurement runner uses macOS `sysctl` and `/usr/bin/time -l`.

WGCNA receives the same saved unsigned adjacency matrix in every arm:
`abs(Pearson correlation)^6`, with constant-gene correlations set to zero and
the diagonal set to one. The measured operation is unsigned TOM with the
minimum denominator. GSVA receives the same saved expression matrix and
Hallmark 7.5 gene sets. Constant rows are removed once for all arms, and sets
with fewer than two intersecting genes are removed once. Metadata records the
actual retained counts and mapping. PLAGE, z-score and ssGSEA are measured
separately; ssGSEA uses alpha 0.25 and global score-range normalization.

Each arm runs in a fresh subprocess. Imports, file loading, preprocessing and
output writing are outside kernel timing. Peak RSS covers the entire process,
including these operations. BLAS threads are fixed to one in these subprocesses;
Fast uses its CPU-count worker setting. The observed memory budget is physical
memory minus 2 GiB. An active budget stop is `FAIL`, not an observed OOM.

Both scales run official, frozen baseline, current defaults, and the required
thread-pool ablation. Extra arms disable WGCNA normalization tiling or ssGSEA
sample tiling. Hallmark has only 50 sets, below PLAGE's existing 200-set parallel
threshold, so disabling its pool does not change the executed path here.

Every output element is compared, with per-row sign alignment for PLAGE only.
The existing strict `max_abs < 1e-12` threshold is unchanged; RMSE and exact
difference counts are also recorded. Accuracy failures remain `FAIL` while the
other arms continue to collect evidence. Original output arrays, process logs,
per-arm timing files and append-only `runs.jsonl` are retained. Existing runs
are never overwritten; use a separate output root for a repeated full suite.
