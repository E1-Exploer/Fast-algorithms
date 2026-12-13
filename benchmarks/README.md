# scLazy Public Benchmarks

All benchmarks use 100% public single-cell and spatial datasets:
- `10x Genomics pbmc3k` & `paul15` (auto-downloaded via `scanpy.datasets`)
- `10x Genomics PBMC-10k v3` (`11,537 × 5,154`) & `PBMC-68k` (`68,551 × 4,817`)
- Human MSigDB Hallmark gene sets & human `CollecTRI` regulons
- CZ CELLxGENE Discover human T/NK/ILC atlas (`03a99fe4-e8ce-47c6-b912-d088271cc319`) & human 108,717-cell atlas (`3b751975-34bb-409a-a9b7-98380f0450ea.h5ad`)
- `10x Genomics Visium V1_Human_Lymph_Node` (`4,035 × 19,813` filtered spots/genes)

## Run Commands

```bash
# 1. Core single-method decomposition, Official R (GSVA, AUCell, Seurat), 1k-20k streaming & scTenifold sharing
python benchmarks/reproduce_full.py

# 2. Extended benchmarks: paul15 second dataset, 10-500 gene sets, 1-8 threads, downstream Spearman/Jaccard/ARI
python benchmarks/reproduce_extended.py

# 3. Same-machine matched-core official R scTenifoldKnk / scTenifoldNet comparison
python benchmarks/reproduce_tenifold_same_machine.py

# 4. Real PBMC-10k + MSigDB Hallmark & NK-cell case study + CD226 virtual knockout
python benchmarks/reproduce_real_world.py
python benchmarks/reproduce_nk_cd226_ko.py

# 5. Rigor verification: direct R GSVA 2.4.4 score export, VAM fixed-perm split, warmed decoupler & native sparse R AUCell/UCell
python benchmarks/reproduce_rigor_fixes.py

# 6. PBMC-10k pyVIPER / pyucell comparison + 68k 4-method shared-sorting ablation + 108,717-cell backed='r' out-of-core streaming
python benchmarks/reproduce_scale68k_and_competitors.py
python benchmarks/reproduce_68k_108k_ablation.py

# 7. Cross-modality 10x Visium human lymph-node single-graph spatial validation
python benchmarks/reproduce_visium_and_perturb.py
```

## Archived JSON Outputs
- `sclazy_full_results.json` & `sclazy_extended_results.json`: Core decomposition, `paul15`, gene-set/thread ladders, and concordance.
- `sclazy_tenifold_same_machine.json`: Same-machine 1-core and 8-core `scTenifoldKnk`/`scTenifoldNet` comparisons.
- `sclazy_real_world_results.json` & `sclazy_nk_cd226_results.json`: `PBMC-10k`, NK-cell 10-method workflow, and `CD226` virtual knockout.
- `sclazy_rigor_results.json`: Exact R `GSVA 2.4.4` errors, `VAM` distance/CDF split, warmed `decoupler`, and native sparse R `AUCell`/`UCell`.
- `sclazy_scale68k_competitors.json` & `sclazy_68k_108k_results.json`: `pyVIPER`/`pyucell`, `PBMC-68k` 4-method shared-sorting ablation, sparse moments, and `108,717`-cell `backed='r'` out-of-core streaming (`psutil` OS RSS).
- `sclazy_visium_perturb_results.json`: `10x Visium` human lymph-node spatial `Moran's I`, `Hotspot`, and `VISION` single-graph validation.
