# scLazy Public Benchmarks

All benchmarks use 100% public single-cell datasets (`10x Genomics pbmc3k` and `paul15`), automatically downloaded by `scanpy.datasets`.

## Run Commands

```bash
# Core benchmarks: Official R (GSVA, AUCell, Seurat) + naive-py + Scanpy + 1k-20k streaming + scTenifold GRN
python benchmarks/reproduce_full.py

# Extended benchmarks: paul15 second dataset, 10-500 gene sets, 1-8 threads, downstream Spearman/Jaccard/ARI
python benchmarks/reproduce_extended.py
```

## Outputs
- `sclazy_full_results.json`: Core single-method, official R, 1k–20k cell scaling, and `scTenifold` sharing results.
- `sclazy_extended_results.json`: Second-dataset (`paul15`), gene-set count scaling, multi-thread scaling, and downstream concordance results.
