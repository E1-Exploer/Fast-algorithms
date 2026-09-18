"""Derive immutable WGCNA/GSVA inputs from the existing GSE131907 slices."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import numpy as np


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--slices', required=True)
    p.add_argument('--output-root', required=True)
    p.add_argument('--gmt', required=True)
    args = p.parse_args()
    root = Path(args.output_root)
    gmt = []
    for line in Path(args.gmt).read_text().splitlines():
        name, url, *genes = line.split('\t')
        gmt.append((name, genes))
    for scale in (2000, 10000):
        source = Path(args.slices) / f'gse131907_seed21_g{scale}_c800.npz'
        with np.load(source) as data:
            expression = data['expression']
            genes = data['gene_names']
            cell_ids = data['cell_indices']
            gene_ids = data['gene_indices']
        source_meta = json.loads(source.with_suffix('.json').read_text())
        common = dict(data_path=source_meta['data_path'], bytes=source_meta['bytes'],
                      source_slice_path=str(source), source_rds_path=str(source.with_suffix('.rds')),
                      requested_n_genes=scale, n_cells=expression.shape[1], seed=21,
                      source_orientation='genes_by_cells', normalization=source_meta['normalization'],
                      cell_indices=cell_ids.tolist(), original_gene_indices=gene_ids.tolist())
        for algo in ('WGCNA', 'GSVA'):
            folder = root / algo / 'inputs' / f'g{scale}'
            folder.mkdir(parents=True, exist_ok=True)
            dest = folder / 'input.f64'
            meta_path = folder / 'input.json'
            if dest.exists() or meta_path.exists():
                raise FileExistsError(f'Reuse the already prepared input: {folder}')
            if algo == 'WGCNA':
                with np.errstate(invalid='ignore', divide='ignore'):
                    array = np.corrcoef(expression)
                np.nan_to_num(array, copy=False, nan=0.0)
                np.abs(array, out=array)
                np.power(array, 6, out=array)
                np.fill_diagonal(array, 1.0)
                extra = dict(n_genes=len(genes), gene_names=genes.tolist(), orientation='genes_by_genes',
                             preprocessing='unsigned adjacency abs(Pearson correlation)^6; constant-gene NaN correlations -> 0; diagonal 1',
                             tom_type='unsigned', tom_denom='min')
            else:
                # R scale cannot process a constant row. Apply the same removal
                # once for every implementation, before mapping gene sets.
                variable = np.ptp(expression, axis=1) != 0
                array = expression[variable]
                selected_genes = genes[variable]
                index = {str(name): i for i, name in enumerate(selected_genes)}
                sets = [(name, sorted({index[g] for g in members if g in index}))
                        for name, members in gmt]
                sets = [(name, values) for name, values in sets if len(values) >= 2]
                extra = dict(n_genes=len(selected_genes), gene_names=selected_genes.tolist(), orientation='genes_by_cells',
                             shared_gene_indices=gene_ids[variable].tolist(),
                             constant_rows_removed=int((~variable).sum()),
                             preprocessing='shared saved expression; remove constant rows once; Hallmark intersection min size 2',
                             set_names=[name for name, _ in sets], gene_sets=[values for _, values in sets],
                             gmt_path=str(Path(args.gmt).resolve()), gmt_bytes=Path(args.gmt).stat().st_size,
                             alpha=0.25, normalize=True)
            np.asarray(array, dtype='<f8', order='C').tofile(dest)
            metadata = dict(common, **extra, shape=list(array.shape), dtype='little-endian float64',
                            storage_order='C', input_path=str(dest.resolve()))
            meta_path.write_text(json.dumps(metadata, ensure_ascii=False, indent=2))
            print(algo, scale, array.shape, flush=True)
            del array


if __name__ == '__main__':
    main()
