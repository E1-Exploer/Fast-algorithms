"""Run exactly one Python arm; imports/loading/saving are outside core timing."""
from __future__ import annotations
import argparse
import importlib
import json
from pathlib import Path
import sys
import time
import numpy as np


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--source', required=True)
    p.add_argument('--meta', required=True)
    p.add_argument('--algo', required=True, choices=['WGCNA', 'GSVA'])
    p.add_argument('--arm', required=True)
    p.add_argument('--method', required=True)
    p.add_argument('--output', required=True)
    args = p.parse_args()
    sys.path.insert(0, str(Path(args.source) / 'src'))
    metadata = json.loads(Path(args.meta).read_text())
    array = np.fromfile(metadata['input_path'], dtype='<f8').reshape(metadata['shape'])
    settings = {}
    if args.algo == 'WGCNA':
        from wgcnafast import tom_similarity
        kwargs = dict(tom_type=metadata['tom_type'], tom_denom=metadata['tom_denom'])
        if args.arm == 'fast_off_tom_chunk_pool':
            kwargs['n_jobs'] = 1
        if args.arm == 'fast_off_normalization_tile':
            kwargs['working_memory_mb'] = 8192.0
        settings.update(kwargs)
        t0 = time.perf_counter()
        result = tom_similarity(array, **kwargs)
        elapsed = time.perf_counter() - t0
    else:
        from gsvafast import gsva
        method = getattr(gsva, args.method)
        gene_sets = [np.asarray(values, dtype=np.intp) for values in metadata['gene_sets']]
        kwargs = {}
        if args.method == 'ssgsea':
            kwargs.update(alpha=metadata['alpha'], normalize=metadata['normalize'])
            if args.arm == 'fast_off_sample_tile':
                kwargs['sample_chunk'] = array.shape[1]
        if args.arm == 'fast_off_plage_eigh_pool':
            gsva.gsva_threadpool_workers = lambda n: 1
            settings['gene_set_workers'] = 1
        settings.update(kwargs)
        t0 = time.perf_counter()
        result = method(array, gene_sets, **kwargs)
        elapsed = time.perf_counter() - t0
    np.save(args.output + '.npy', result)
    stats = dict(wall_s=elapsed, output_shape=list(result.shape), settings=settings,
                 timing_scope='core entry point only; file/package loading and saving excluded')
    Path(args.output + '.stats.json').write_text(json.dumps(stats, indent=2))
    print(json.dumps(stats), flush=True)


if __name__ == '__main__':
    main()
