"""One CPU NNDSVD run per process; prepare/load/save outside the timer."""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import resource
import sys
import time

import numpy as np
from scipy import sparse


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepare', type=Path, help='write a shared synthetic nonnegative .npy input')
    parser.add_argument('--shape', type=int, nargs=2, default=(2000, 800))
    parser.add_argument('--input', type=Path, help='.npy dense or scipy sparse .npz')
    parser.add_argument('--from-svd', type=Path, help='shared .npz with U, S, V (not Vh)')
    parser.add_argument('--source', type=Path, help='package src directory to import')
    parser.add_argument('--output', type=Path, help='result prefix (.json and .npz)')
    parser.add_argument('--rank', type=int, default=20)
    parser.add_argument('--backend', choices=['exact', 'full', 'approx'], default='exact')
    parser.add_argument('--densify', choices=['none', 'average', 'random'], default='none')
    args = parser.parse_args()
    if args.prepare:
        args.prepare.parent.mkdir(parents=True, exist_ok=True)
        np.save(args.prepare, np.random.default_rng(21).random(args.shape))
        return
    if not args.output or (args.input is None) == (args.from_svd is None):
        parser.error('supply --output and exactly one of --input / --from-svd')
    if args.source:
        sys.path.insert(0, str(args.source.resolve()))
    import nmffast
    if args.from_svd:
        parts = np.load(args.from_svd)
        U, S, V = parts['U'], parts['S'], parts['V']
        shape = [U.shape[0], V.shape[0]]
        fn = lambda: nmffast.nndsvd_from_svd(U, S, V)
    else:
        A = sparse.load_npz(args.input) if args.input.suffix == '.npz' else np.load(args.input)
        shape = list(A.shape)
        fn = lambda: nmffast.nndsvd(A, args.rank, backend=args.backend, densify=args.densify, rng=21)
    cpu = time.process_time()
    wall = time.perf_counter()
    W, H = fn()
    wall = time.perf_counter() - wall
    cpu = time.process_time() - cpu
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    rss_bytes = rss if sys.platform == 'darwin' else rss * 1024
    result = dict(stage='factors' if args.from_svd else 'nndsvd', shape=shape, rank=W.shape[1],
                  backend=args.backend, densify=args.densify, wall_s=wall, cpu_s=cpu,
                  peak_rss_bytes=rss_bytes, source=nmffast.__file__,
                  threads=os.environ.get('NMFFAST_NUM_THREADS'), numpy=np.__version__,
                  finite=bool(np.isfinite(W).all() and np.isfinite(H).all()),
                  nonnegative=bool((W >= 0).all() and (H >= 0).all()))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez(args.output.with_suffix('.npz'), W=W, H=H)
    args.output.with_suffix('.json').write_text(json.dumps(result, indent=2))
    print(json.dumps(result))


if __name__ == '__main__':
    main()
