# Shared GSE131907 preparation and GSVA validation

The current shared runners support **GSVA**, plus **AddModuleScore / CisTarget**
in [five_kernels](five_kernels/README.md). That directory keeps its historical
name; only those two scoring kernels remain selectable.

The [results summary](RESULTS.md) is a historical record from before the package
removals. Its WGCNA results do not describe a current installation or validation
entry point. Raw data, generated matrices and local runtime environments are
not included in this repository.

## Shared expression slices

Reuse existing seed-21, 800-cell slices at 2,000 and 10,000 genes when available.
Do not resample existing experiments. The preparation scripts now live here and
do not require any removed package or ligand-receptor database.

For a new machine with the original GSE131907 XDR data.frame RDS:

```sh
BENCH="$FAST_ROOT/benchmarks/gse131907"
"$PY" "$BENCH/extract_rds.py" --input "$GSE_RDS" \
  --out "$SLICE_DIR" --memory-bytes "$MEMORY_BYTES"
"$PY" "$BENCH/prepare_slices.py" --slice-dir "$SLICE_DIR"
```

`extract_rds.py` streams the original gzip-compressed RDS and keeps the same
800 cells selected with `numpy.random.default_rng(21)`. `prepare_slices.py`
retains the original stable raw-count mean gene ranking, nested gene sets,
all-gene library-size normalization, per-slice maximum scaling and one shared
Louvain partition. It requires NumPy, scikit-learn and NetworkX; extraction
requires NumPy. The RDS reader supports this dataset's serialization, not
arbitrary RDS files.

Each `gse131907_seed21_g{2000,10000}_c800` stem has NPZ and JSON files containing
expression, raw counts, gene names, cell and gene indices, barcodes, labels and
normalization metadata. The original numeric binary files are also retained.
If an R consumer such as the scTenifoldNet comparison needs matching slice RDS
files, use R with jsonlite:

```sh
"$RS" --vanilla "$BENCH/write_slice_rds.R" \
  "$SLICE_DIR/gse131907_seed21_g2000_c800" \
  "$SLICE_DIR/gse131907_seed21_g10000_c800"
```

The writer preserves expression/counts matrices and labels; it does not attach
ligand-receptor interactions. Its expression round-trip binary remains available
for comparison. Existing compatible NPZ/JSON/RDS slices remain usable.

## GSVA validation

Prepare the GSVA inputs once, then run while no other benchmark is running:

```sh
"$PY" "$BENCH/prepare_gsva.py" --slices "$SLICE_DIR" \
  --output-root "$OUT_ROOT" --gmt "$HALLMARK_GMT"

R_LIBS_USER="$R_LIB" "$PY" "$BENCH/suite_gsva.py" \
  --python "$PY" --rscript "$RS" --source-root "$FAST_ROOT" \
  --baseline-root "$BASELINE_ROOT" --output-root "$OUT_ROOT" --algo GSVA
```

`FAST_ROOT` is the current checkout; `BASELINE_ROOT` contains the unmodified
GSVA-Fast saved before the optimization. Record the original commit and save
the modified source before measuring. These scripts do not commit or push.
The runner uses macOS `sysctl` and `/usr/bin/time -l`; Python needs NumPy and
psutil, and the official arm needs R GSVA, BiocParallel and jsonlite.

GSVA receives the same saved expression matrix and Hallmark 7.5 gene sets.
Constant rows and sets with fewer than two intersecting genes are removed once
for all arms. Metadata records the retained counts and mapping. PLAGE, z-score
and ssGSEA are measured separately; ssGSEA uses alpha 0.25 and global score-range
normalization.

Each arm runs in a fresh subprocess. Imports, loading, preprocessing and output
writing are outside kernel timing; peak RSS covers the entire process. BLAS
threads are fixed to one and Fast uses its CPU-count worker setting. The observed
memory budget is physical memory minus 2 GiB. A budget stop is `FAIL`, not an
observed OOM.

Both scales run official, frozen baseline and current defaults. PLAGE also
disables its gene-set thread pool; ssGSEA also disables sample tiling. Hallmark
has only 50 sets, below PLAGE's existing 200-set parallel threshold, so disabling
its pool does not change the executed path here.

Every output element is compared, with per-row sign alignment for PLAGE only.
The existing `max_abs < 1e-12` threshold is unchanged; RMSE and exact difference
counts are also recorded. Accuracy failures remain `FAIL` while other arms
continue. Arrays, logs, per-arm timing and `runs.jsonl` are retained. Existing
runs are not overwritten; use a separate output root for a repeated suite.
