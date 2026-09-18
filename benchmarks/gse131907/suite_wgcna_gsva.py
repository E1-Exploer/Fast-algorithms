"""Sequential real-input official/baseline/optimized/ablation comparisons."""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import time
import numpy as np
import psutil


def compare_files(actual_path, reference_path, align_sign=False):
    a = np.load(actual_path, mmap_mode='r')
    b = np.load(reference_path, mmap_mode='r')
    if a.shape != b.shape:
        raise ValueError(f'Output shapes differ: {a.shape} vs {b.shape}')
    max_abs, sum_squared, count, different = 0.0, 0.0, 0, 0
    for start in range(0, a.shape[0], 64):
        aa = a[start:start + 64]
        bb = b[start:start + 64]
        if align_sign:
            signs = np.where(np.sum(aa * bb, axis=1, keepdims=True) < 0, -1.0, 1.0)
            aa = aa * signs
        delta = aa - bb
        if not np.all(np.isfinite(delta)):
            raise ValueError('Non-finite output comparison')
        max_abs = max(max_abs, float(np.max(np.abs(delta))))
        sum_squared += float(np.sum(delta * delta))
        count += delta.size
        different += int(np.count_nonzero(delta))
    return dict(max_abs=max_abs, rmse=float(np.sqrt(sum_squared / count)),
                different_elements=different, sign_aligned=align_sign)


def official_to_npy(prefix, shape):
    raw = np.memmap(str(prefix) + '.f64', dtype='<f8', mode='r', shape=tuple(shape), order='F')
    output = np.lib.format.open_memmap(str(prefix) + '.npy', mode='w+', dtype=np.float64, shape=tuple(shape))
    for start in range(0, shape[0], 64):
        output[start:start + 64] = raw[start:start + 64]
    output.flush()
    del output, raw


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--python', required=True)
    p.add_argument('--rscript', required=True)
    p.add_argument('--source-root', required=True)
    p.add_argument('--baseline-root', required=True)
    p.add_argument('--output-root', required=True)
    p.add_argument('--algo', required=True, choices=['WGCNA', 'GSVA'])
    p.add_argument('--scales', nargs='+', type=int, default=[2000, 10000])
    args = p.parse_args()
    root = Path(args.output_root)
    script_dir = Path(__file__).resolve().parent
    repo = Path(args.source_root)
    commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=repo, text=True).strip()
    memory = int(subprocess.check_output(['sysctl', '-n', 'hw.memsize'], text=True).strip())
    limit = memory - 2 * 1024**3
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1',
               VECLIB_MAXIMUM_THREADS='1', NUMEXPR_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
    workers = os.cpu_count() or 1
    env.update(WGCNAFAST_TOM_JOBS=str(workers), GSVAFAST_NUM_THREADS=str(workers))
    methods = ['tom'] if args.algo == 'WGCNA' else ['plage', 'zscore', 'ssgsea']
    accuracy_failed = False
    for scale in args.scales:
        meta_path = root / args.algo / 'inputs' / f'g{scale}' / 'input.json'
        meta = json.loads(meta_path.read_text())
        for method in methods:
            arms = ['official', 'baseline', 'fast_all']
            if args.algo == 'WGCNA':
                arms += ['fast_off_tom_chunk_pool', 'fast_off_normalization_tile']
            elif method == 'plage':
                arms += ['fast_off_plage_eigh_pool']
            elif method == 'ssgsea':
                arms += ['fast_off_sample_tile']
            results = {}
            for arm in arms:
                folder = root / args.algo / ('ablation' if arm.startswith('fast_off_') else 'results')
                folder.mkdir(parents=True, exist_ok=True)
                prefix = folder / f'g{scale}_{method}_{arm}'
                stats_file = Path(str(prefix) + '.stats.json')
                if stats_file.exists() or Path(str(prefix) + '.stderr.log').exists():
                    raise FileExistsError(f'Do not overwrite existing measurement: {prefix}')
                if arm == 'official':
                    command = [args.rscript, '--vanilla', str(script_dir / 'run_wgcna_gsva.R'),
                               args.algo, method, str(meta_path), str(prefix)]
                else:
                    source = (Path(args.baseline_root) if arm == 'baseline' else repo) / f'{args.algo}-Fast'
                    command = [args.python, str(script_dir / 'run_wgcna_gsva.py'), '--source', str(source),
                               '--algo', args.algo, '--method', method, '--arm', arm,
                               '--meta', str(meta_path), '--output', str(prefix)]
                start = time.monotonic()
                monitored_peak, budget_stop = 0, False
                stderr_path = Path(str(prefix) + '.stderr.log')
                print(f'START {args.algo} {scale} {method} {arm}', flush=True)
                with Path(str(prefix) + '.stdout.log').open('w') as stdout, stderr_path.open('w') as stderr:
                    proc = subprocess.Popen(['/usr/bin/time', '-l', *command], stdout=stdout, stderr=stderr, env=env)
                    while proc.poll() is None:
                        try:
                            parent = psutil.Process(proc.pid)
                            processes = [parent, *parent.children(recursive=True)]
                            rss = sum(x.memory_info().rss for x in processes if x.is_running())
                            monitored_peak = max(monitored_peak, rss)
                            if rss > limit:
                                budget_stop = True
                                for child in reversed(processes):
                                    try:
                                        child.kill()
                                    except psutil.NoSuchProcess:
                                        pass
                                break
                        except (psutil.NoSuchProcess, psutil.AccessDenied):
                            pass
                        time.sleep(0.05)
                    returncode = proc.wait()
                process_elapsed = time.monotonic() - start
                log = stderr_path.read_text()
                found = re.search(r'(\d+)\s+maximum resident set size', log)
                peak = int(found.group(1)) if found else monitored_peak
                stats = json.loads(stats_file.read_text()) if stats_file.exists() else {}
                record = dict(algo=args.algo, method=method, arm=arm, commit=commit,
                              source_state='clean frozen baseline' if arm == 'baseline' else ('unmodified official package' if arm == 'official' else 'modified working tree; source snapshot saved before formal run'),
                              n_genes=meta['n_genes'], requested_n_genes=scale, n_cells=meta['n_cells'], seed=21,
                              wall_s=stats.get('wall_s'), error=None, rss_gb=peak / 1e9,
                              peak_rss_bytes=peak, status='OK' if returncode == 0 and stats else 'FAIL',
                              returncode=returncode, data_path=meta['data_path'], bytes=meta['bytes'],
                              slice_path=meta['source_slice_path'], slice_rds_path=meta['source_rds_path'],
                              input_path=meta['input_path'], input_metadata=str(meta_path),
                              orientation=meta['orientation'], source_orientation=meta['source_orientation'],
                              **{'hw.memsize': memory},
                              memory_limit_bytes=limit, process_wall_s=process_elapsed,
                              rss_scope='entire fresh process including runtime and loading; macOS time -l',
                              subprocess_command=command, settings=stats.get('settings', {}),
                              output_prefix=str(prefix), repetitions=1)
                execution_failed = record['status'] != 'OK'
                if execution_failed:
                    record['failure_stderr'] = log[-8000:]
                    if budget_stop:
                        record['failure_reason'] = 'Observed RSS exceeded memory-minus-2GiB budget; stopped proactively, not an observed OOM'
                    elif returncode in (-9, 137):
                        record['status'] = 'jetsam_or_killed'
                    elif 'MemoryError' in log or 'cannot allocate vector' in log or 'vector memory limit' in log:
                        record['status'] = 'OOM'
                else:
                    if arm == 'official':
                        official_to_npy(prefix, stats['output_shape'])
                    result = str(prefix) + '.npy'
                    results[arm] = result
                    for ref_arm, field in [('official', 'error'), ('baseline', 'error_vs_baseline')]:
                        if ref_arm in results:
                            record[field] = compare_files(result, results[ref_arm], align_sign=method == 'plage')
                    if record['error'] is not None:
                        tolerance = 1e-12
                        record['accuracy_tolerance'] = tolerance
                        record['accuracy_status'] = 'PASS' if record['error']['max_abs'] < tolerance else 'FAIL'
                        if record['accuracy_status'] == 'FAIL':
                            record['status'] = 'FAIL'
                            record['failure_reason'] = 'Full-output error exceeds the existing 1e-12 tolerance'
                            accuracy_failed = True
                with (root / args.algo / 'runs.jsonl').open('a') as f:
                    f.write(json.dumps(record, ensure_ascii=False, allow_nan=False) + '\n')
                print(f'DONE {arm}: {record["status"]}, wall={record["wall_s"]}, RSS={record["rss_gb"]:.3f} GB, error={record["error"]}', flush=True)
                if execution_failed:
                    raise RuntimeError(f'Arm failed; inspect {stderr_path}')
    if accuracy_failed:
        raise RuntimeError('All arms collected, but at least one full-output comparison failed')


if __name__ == '__main__':
    main()
