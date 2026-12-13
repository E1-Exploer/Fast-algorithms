"""Track B engineering ceiling benchmarks (isolated subprocess RSS + pure wall time):

1. PBMC-68k sparse CSR (68,551 cells x 4,817 genes, 50 Hallmark + CollecTRI TFs):
   - Controlled 4-method shared-sorting ablation (AUCell + ssGSEA + JASMINE + VIPER/aREA):
     4 separate chunked runs (274,204 vectors sorted) vs 1 shared-sort run_rank_family (68,551 vectors sorted) at 1t & 4t,
     measuring wall time, subprocess psutil peak RSS (baseline vs execution peak), and 68k-wide max_abs_err.
   - Moment-family sparse CSR evaluation (AddModuleScore + GSVA z-score) without dense matrix materialization.
2. Real 108,717-cell .h5ad out-of-core backed='r' streaming (data/cellxgene_100k/human_108k.h5ad):
   - Cold backed='r' open time, genes, nnz, peak RSS, delta RSS, memmap disk size, wall time,
     and exactness vs in-memory Session on a 512-cell subset.
"""

from __future__ import annotations

import argparse
import gc
import json
import os
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")
os.environ.setdefault("AUCELLFAST_NUM_THREADS", "1")

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import psutil
from scipy import sparse

import sclazy
from reproduce_real_world import get_real_hallmark_sets
from reproduce_scale68k_and_competitors import load_collectri_cached

ROOT = Path(__file__).resolve().parents[1]
BENCH_DIR = Path(__file__).resolve().parent
PBMC68K_PATH = ROOT / "data" / "pbmc_68k" / "pbmc_68k_hvg.h5ad"
HUMAN108K_PATH = ROOT / "data" / "cellxgene_100k" / "human_108k.h5ad"


class RSSMonitor:
    """Background psutil RSS sampler (in MiB) to capture true peak OS memory without slowing Python loops."""

    def __init__(self, interval_s: float = 0.005):
        self.proc = psutil.Process(os.getpid())
        self.interval_s = interval_s
        self.peak_bytes = self.proc.memory_info().rss
        self._stop = threading.Event()
        self._thread = threading.Thread(target=self._run, daemon=True)

    def _run(self) -> None:
        while not self._stop.is_set():
            try:
                rss = self.proc.memory_info().rss
                if rss > self.peak_bytes:
                    self.peak_bytes = rss
            except Exception:
                pass
            time.sleep(self.interval_s)

    def start(self) -> float:
        gc.collect()
        base = self.proc.memory_info().rss
        self.peak_bytes = base
        self._thread.start()
        return base / (1024.0 * 1024.0)

    def stop(self) -> float:
        self._stop.set()
        self._thread.join(timeout=1.0)
        rss = self.proc.memory_info().rss
        if rss > self.peak_bytes:
            self.peak_bytes = rss
        return self.peak_bytes / (1024.0 * 1024.0)


def build_collectri_plan_from_symbols(gene_symbols: list[str], var_names: list[str], min_targets: int = 30):
    """Build VIPER AreaPlan mapping CollecTRI symbol targets onto unique var_names."""
    from viperfast import AreaPlan, Regulon

    sym_to_var: dict[str, str] = {}
    for sym, vname in zip(gene_symbols, var_names):
        if sym not in sym_to_var:
            sym_to_var[sym] = vname

    ct = load_collectri_cached()
    ct_f = ct[ct["target"].isin(sym_to_var)].copy()
    ct_f["var_target"] = ct_f["target"].map(sym_to_var)
    ct_f = ct_f.drop_duplicates(subset=["source", "var_target"]).copy()
    tf_counts = ct_f.groupby("source")["var_target"].nunique()
    valid_tfs = sorted(tf_counts[tf_counts >= min_targets].index.tolist())
    ct_f = ct_f[ct_f["source"].isin(valid_tfs)].copy()

    regulons = {}
    for tf, grp in ct_f.groupby("source", sort=True):
        targets = grp["var_target"].astype(str).tolist()
        mode = grp["weight"].to_numpy(dtype=np.float64)
        likelihood = np.ones(len(targets), dtype=np.float64)
        regulons[str(tf)] = Regulon(targets=targets, mode=mode, likelihood=likelihood)
    plan = AreaPlan(list(map(str, var_names)), regulons, minsize=min_targets)
    return plan, len(valid_tfs), int(len(ct_f))


def load_pbmc68k_inputs():
    ad68 = ad.read_h5ad(PBMC68K_PATH)
    if not sparse.issparse(ad68.X):
        ad68.X = sparse.csr_matrix(ad68.X)
    else:
        ad68.X = ad68.X.tocsr()
    var_names = list(map(str, ad68.var_names))
    _, set_names, idx_sets, _ = get_real_hallmark_sets(var_names, min_genes=5)
    plan, n_tfs, n_edges = build_collectri_plan_from_symbols(var_names, var_names, min_targets=30)
    return ad68, idx_sets, set_names, plan, n_tfs, n_edges


def warmup_rank_jit(n_genes: int, area_plan, n_sets: int) -> None:
    rng = np.random.default_rng(7)
    x_w = np.abs(rng.normal(size=(32, n_genes))).astype(np.float64)
    w_sets = [list(range(min(15, n_genes))) for _ in range(min(3, n_sets))]
    _ = sclazy.Session(x_w).run_rank_family(w_sets, seed=21, sample_chunk=16, n_jobs=1, area_plan=None)
    if area_plan is not None:
        from cellworkflow.ranking import shared_expression_ranks

        sh = shared_expression_ranks(np.ascontiguousarray(x_w.T), seed=21)
        _ = area_plan.score_from_ranks(sh.average, block_size=32, method="auto")


def worker_pbmc68k_separate_1t(out_dir: Path | None) -> dict:
    from aucellfast import AUCellPlan
    from cellworkflow.ranking import _matrix_tail_shift_from_blocks, shared_expression_ranks
    from gsvafast import SSGSEAPlan
    from sclazy.jasmine import _build_membership_csr, _jasmine_block

    ad68, idx_sets, set_names, plan, n_tfs, n_edges = load_pbmc68k_inputs()
    warmup_rank_jit(ad68.n_vars, plan, len(idx_sets))
    X = ad68.X
    n_cells, n_genes = X.shape
    sample_chunk = 256
    chunks = [(s, min(s + sample_chunk, n_cells)) for s in range(0, n_cells, sample_chunk)]
    method = "loop" if len(plan.targets) > 1000 else "matrix"

    mon = RSSMonitor()
    base_mib = mon.start()
    t0 = time.perf_counter()

    # Pass 1: AUCell chunked (independent sort)
    auc_plan = AUCellPlan(idx_sets, n_genes, auc_threshold=0.05)
    out_auc = np.empty((n_cells, len(idx_sets)), dtype=np.float64)
    for s, e in chunks:
        blk = np.ascontiguousarray(X[s:e].toarray().astype(np.float64, copy=False).T)
        sh = shared_expression_ranks(blk, seed=21)
        out_auc[s:e] = auc_plan.score(sh.aucell.T, n_jobs=1)

    # Pass 2: ssGSEA chunked (independent sort)
    ss_plan = SSGSEAPlan(idx_sets, n_genes)
    ss_raw = np.empty((n_cells, len(idx_sets)), dtype=np.float64)
    for s, e in chunks:
        blk = np.ascontiguousarray(X[s:e].toarray().astype(np.float64, copy=False).T)
        sh = shared_expression_ranks(blk, seed=21)
        ss_raw[s:e] = ss_plan.score(sh.average, sh.descending_positions, alpha=0.25, normalize=False).T
    span = float(np.ptp(ss_raw))
    out_ss = ss_raw / (span if span > 0 and np.isfinite(span) else 1.0)

    # Pass 3: JASMINE chunked (independent sort)
    membership, set_sizes = _build_membership_csr(idx_sets, n_genes)
    membership_t = membership.T.tocsr()
    mr = np.empty((n_cells, len(idx_sets)), dtype=np.float64)
    en = np.empty((n_cells, len(idx_sets)), dtype=np.float64)
    for s, e in chunks:
        blk = np.ascontiguousarray(X[s:e].toarray().astype(np.float64, copy=False).T)
        sh = shared_expression_ranks(blk, seed=21)
        m_blk, e_blk = _jasmine_block(blk, sh.average, membership_t, set_sizes, "oddsratio")
        mr[s:e] = m_blk.T
        en[s:e] = e_blk.T
    mr_min, en_min = mr.min(axis=0), en.min(axis=0)
    mr_span = np.where((mr.max(axis=0) - mr_min) == 0, 1.0, mr.max(axis=0) - mr_min)
    en_span = np.where((en.max(axis=0) - en_min) == 0, 1.0, en.max(axis=0) - en_min)
    out_jas = 0.5 * ((mr - mr_min) / mr_span + (en - en_min) / en_span)

    # Pass 4: VIPER/aREA chunked (independent sort)
    shift = None
    if method == "matrix" and plan.unsigned.nnz:
        blocks = (X[s:e].toarray().astype(np.float64, copy=False).T for s, e in chunks)
        shift = _matrix_tail_shift_from_blocks(n_genes, blocks)
    out_ves = np.empty((n_cells, len(plan.names)), dtype=np.float64)
    out_vnes = np.empty((n_cells, len(plan.names)), dtype=np.float64)
    for s, e in chunks:
        blk = np.ascontiguousarray(X[s:e].toarray().astype(np.float64, copy=False).T)
        sh = shared_expression_ranks(blk, seed=21)
        area = plan.score_from_ranks(sh.average, block_size=e - s, method=method, matrix_tail_shift=shift)
        out_ves[s:e] = area.es.T
        out_vnes[s:e] = area.nes.T

    wall_s = time.perf_counter() - t0
    peak_mib = mon.stop()

    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        np.save(out_dir / "aucell.npy", out_auc)
        np.save(out_dir / "ssgsea.npy", out_ss)
        np.save(out_dir / "jasmine.npy", out_jas)
        np.save(out_dir / "viper_es.npy", out_ves)
        np.save(out_dir / "viper_nes.npy", out_vnes)

    return {
        "mode": "pbmc68k_separate_1t",
        "n_cells": int(n_cells),
        "n_genes": int(n_genes),
        "nnz": int(X.nnz),
        "n_hallmark_sets": len(idx_sets),
        "n_collectri_tfs": n_tfs,
        "n_collectri_edges": n_edges,
        "area_method_used": method,
        "expression_vectors_sorted": int(4 * n_cells),
        "wall_s": float(wall_s),
        "baseline_rss_mib": float(base_mib),
        "peak_rss_mib": float(peak_mib),
        "delta_rss_mib": float(peak_mib - base_mib),
    }


def worker_pbmc68k_shared(n_jobs: int, out_dir: Path | None) -> dict:
    ad68, idx_sets, _, plan, n_tfs, n_edges = load_pbmc68k_inputs()
    warmup_rank_jit(ad68.n_vars, plan, len(idx_sets))
    sess = sclazy.Session(ad68)

    mon = RSSMonitor()
    base_mib = mon.start()
    t0 = time.perf_counter()
    res = sess.run_rank_family(idx_sets, area_plan=plan, seed=21, sample_chunk=256, n_jobs=n_jobs)
    wall_s = time.perf_counter() - t0
    peak_mib = mon.stop()

    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        for k, arr in res.items():
            np.save(out_dir / f"{k}.npy", arr)

    return {
        "mode": f"pbmc68k_shared_{n_jobs}t",
        "n_cells": int(ad68.n_obs),
        "n_genes": int(ad68.n_vars),
        "n_hallmark_sets": len(idx_sets),
        "n_collectri_tfs": n_tfs,
        "n_collectri_edges": n_edges,
        "expression_vectors_sorted": int(sess.stats["expression_vectors_sorted"]),
        "wall_s": float(wall_s),
        "baseline_rss_mib": float(base_mib),
        "peak_rss_mib": float(peak_mib),
        "delta_rss_mib": float(peak_mib - base_mib),
    }


def worker_pbmc68k_sparse_moments() -> dict:
    from addmodulescorefast import add_module_score
    from gsvafast import zscore

    ad68, idx_sets, _, _, _, _ = load_pbmc68k_inputs()
    sess = sclazy.Session(ad68)

    mon_z = RSSMonitor()
    base_z = mon_z.start()
    t0 = time.perf_counter()
    z_sparse = sess.gsva_zscore(idx_sets)
    wall_z_s = time.perf_counter() - t0
    peak_z_mib = mon_z.stop()

    mon_a = RSSMonitor()
    base_a = mon_a.start()
    t1 = time.perf_counter()
    ams_sparse = sess.add_module_score(idx_sets, nbin=24, ctrl=50, seed=1)
    wall_ams_s = time.perf_counter() - t1
    peak_ams_mib = mon_a.stop()

    # Exactness vs dense on a 1,500-cell slice
    ad_sub = ad68[:1500].copy()
    x_sub = ad_sub.X.toarray().astype(np.float64)
    z_sub_sparse = sclazy.Session(ad_sub).gsva_zscore(idx_sets)
    z_sub_dense = zscore(x_sub.T, idx_sets).T
    ams_sub_sparse = sclazy.Session(ad_sub).add_module_score(idx_sets, nbin=24, ctrl=50, seed=1)
    ams_sub_dense = add_module_score(x_sub, idx_sets, nbin=24, ctrl=50, seed=1)

    return {
        "mode": "pbmc68k_sparse_moments",
        "n_cells": int(ad68.n_obs),
        "n_genes": int(ad68.n_vars),
        "n_sets": len(idx_sets),
        "gsva_zscore": {
            "wall_s": float(wall_z_s),
            "baseline_rss_mib": float(base_z),
            "peak_rss_mib": float(peak_z_mib),
            "delta_rss_mib": float(peak_z_mib - base_z),
            "subset1500_max_abs_err_vs_dense": float(np.max(np.abs(z_sub_sparse - z_sub_dense))),
            "shape": list(z_sparse.shape),
        },
        "add_module_score": {
            "wall_s": float(wall_ams_s),
            "baseline_rss_mib": float(base_a),
            "peak_rss_mib": float(peak_ams_mib),
            "delta_rss_mib": float(peak_ams_mib - base_a),
            "subset1500_max_abs_err_vs_dense": float(np.max(np.abs(ams_sub_sparse - ams_sub_dense))),
            "shape": list(ams_sparse.shape),
        },
    }


def load_human108k_backed():
    t0 = time.perf_counter()
    ad_b = ad.read_h5ad(HUMAN108K_PATH, backed="r")
    cold_open_s = time.perf_counter() - t0
    with h5py.File(HUMAN108K_PATH, "r") as hf:
        nnz = int(hf["X"]["data"].shape[0])

    var_names = list(map(str, ad_b.var_names))
    feat_syms = list(map(str, ad_b.var["feature_name"].astype(str)))
    sym_to_idx: dict[str, int] = {}
    for idx, sym in enumerate(feat_syms):
        if sym not in sym_to_idx:
            sym_to_idx[sym] = idx

    from reproduce_real_world import load_hallmark_cached
    hm = load_hallmark_cached()
    hm_f = hm[hm["target"].isin(sym_to_idx)].copy()
    counts = hm_f.groupby("source")["target"].nunique()
    valid_sources = sorted(counts[counts >= 5].index.tolist())
    idx_sets = []
    for src in valid_sources:
        genes = sorted(hm_f.loc[hm_f["source"] == src, "target"].unique().tolist())
        idx_sets.append(sorted({sym_to_idx[g] for g in genes}))

    plan, n_tfs, n_edges = build_collectri_plan_from_symbols(feat_syms, var_names, min_targets=30)
    return ad_b, cold_open_s, nnz, idx_sets, plan, n_tfs, n_edges


def worker_human108k_backed_rank() -> dict:
    ad_b, cold_open_s, nnz, idx_sets, plan, n_tfs, n_edges = load_human108k_backed()
    warmup_rank_jit(ad_b.n_vars, plan, len(idx_sets))

    # First verify slice exactness against in-memory dense Session on 512 cells
    sub_slice = ad_b[:512].to_memory()
    sub_mem = sub_slice.copy()
    sub_mem.X = sub_mem.X.toarray().astype(np.float64)
    res_mem = sclazy.Session(sub_mem).run_rank_family(idx_sets, area_plan=plan, seed=21, sample_chunk=128, n_jobs=1)

    with tempfile.TemporaryDirectory() as td_sub:
        ad_b_sub = ad_b[:512]
        res_backed_sub = sclazy.Session(ad_b_sub).run_rank_family(
            idx_sets, area_plan=plan, seed=21, sample_chunk=128, n_jobs=1, memmap_dir=td_sub
        )
        slice_errs = {k: float(np.max(np.abs(res_backed_sub[k] - res_mem[k]))) for k in res_mem}
        del res_backed_sub
        gc.collect()

    sess = sclazy.Session(ad_b)
    mon = RSSMonitor()
    base_mib = mon.start()
    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        t0 = time.perf_counter()
        res = sess.run_rank_family(
            idx_sets,
            area_plan=plan,
            seed=21,
            sample_chunk=256,
            n_jobs=1,
            memmap_dir=td_path,
        )
        wall_s = time.perf_counter() - t0
        peak_mib = mon.stop()
        disk_bytes = sum(f.stat().st_size for f in td_path.glob("*") if f.is_file())
        del res
        gc.collect()

    return {
        "mode": "human108k_backed_rank",
        "n_cells": int(ad_b.n_obs),
        "n_genes": int(ad_b.n_vars),
        "nnz": int(nnz),
        "n_hallmark_sets": len(idx_sets),
        "n_collectri_tfs": n_tfs,
        "n_collectri_edges": n_edges,
        "cold_open_s": float(cold_open_s),
        "wall_s": float(wall_s),
        "baseline_rss_mib": float(base_mib),
        "peak_rss_mib": float(peak_mib),
        "delta_rss_mib": float(peak_mib - base_mib),
        "memmap_disk_mib": float(disk_bytes / (1024.0 * 1024.0)),
        "expression_vectors_sorted": int(sess.stats["expression_vectors_sorted"]),
        "subset512_backed_vs_inmemory_max_abs_err": slice_errs,
    }


def worker_human108k_backed_moments() -> dict:
    ad_b, cold_open_s, nnz, idx_sets, _, _, _ = load_human108k_backed()
    sess = sclazy.Session(ad_b)

    mon_z = RSSMonitor()
    base_z = mon_z.start()
    t0 = time.perf_counter()
    z = sess.gsva_zscore(idx_sets)
    wall_z_s = time.perf_counter() - t0
    peak_z_mib = mon_z.stop()

    mon_a = RSSMonitor()
    base_a = mon_a.start()
    t1 = time.perf_counter()
    ams = sess.add_module_score(idx_sets, nbin=24, ctrl=50, seed=1)
    wall_ams_s = time.perf_counter() - t1
    peak_ams_mib = mon_a.stop()

    return {
        "mode": "human108k_backed_moments",
        "n_cells": int(ad_b.n_obs),
        "n_genes": int(ad_b.n_vars),
        "nnz": int(nnz),
        "n_sets": len(idx_sets),
        "gsva_zscore": {
            "wall_s": float(wall_z_s),
            "baseline_rss_mib": float(base_z),
            "peak_rss_mib": float(peak_z_mib),
            "delta_rss_mib": float(peak_z_mib - base_z),
            "shape": list(z.shape),
        },
        "add_module_score": {
            "wall_s": float(wall_ams_s),
            "baseline_rss_mib": float(base_a),
            "peak_rss_mib": float(peak_ams_mib),
            "delta_rss_mib": float(peak_ams_mib - base_a),
            "shape": list(ams.shape),
        },
    }


def run_worker_subprocess(worker_name: str, out_dir: Path | None = None) -> dict:
    cmd = [sys.executable, str(Path(__file__).resolve()), "--worker", worker_name]
    if out_dir is not None:
        cmd.extend(["--out-dir", str(out_dir)])
    env = os.environ.copy()
    env["PYTHONUTF8"] = "0"
    env["PYTHONPATH"] = f"{ROOT / 'src'};{BENCH_DIR}"
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"Worker {worker_name} failed:\nSTDOUT:{proc.stdout}\nSTDERR:{proc.stderr}")
    for line in reversed(proc.stdout.splitlines()):
        if line.startswith("WORKER_JSON:"):
            return json.loads(line[len("WORKER_JSON:") :])
    raise RuntimeError(f"Worker {worker_name} did not emit WORKER_JSON:\n{proc.stdout}\n{proc.stderr}")


def main() -> None:
    print("=== Track B: 68k Shared-Sort Ablation, Sparse Moments & 108k Out-of-Core Streaming ===")
    n_cells_68k, n_genes_68k = 68551, 4817
    shared_ranks_gib = (n_cells_68k * n_genes_68k * (8 + 4 + 4)) / (1024**3)
    with_expr_gib = (n_cells_68k * n_genes_68k * (8 + 4 + 4 + 8)) / (1024**3)

    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        sep_dir = tmp_path / "sep"
        sh1_dir = tmp_path / "sh1"

        print("[1/5] Running PBMC-68k 4-method SEPARATE chunked (AUCell+ssGSEA+JASMINE+VIPER, 1t)...")
        r_sep = run_worker_subprocess("pbmc68k_separate_1t", sep_dir)
        print(f"  Separate 1t: wall={r_sep['wall_s']:.2f}s | sorted={r_sep['expression_vectors_sorted']} | peak_rss={r_sep['peak_rss_mib']:.1f} MiB (delta={r_sep['delta_rss_mib']:.1f} MiB)")

        print("[2/5] Running PBMC-68k 4-method SHARED-SORT run_rank_family (1t)...")
        r_sh1 = run_worker_subprocess("pbmc68k_shared_1t", sh1_dir)
        print(f"  Shared 1t:   wall={r_sh1['wall_s']:.2f}s | sorted={r_sh1['expression_vectors_sorted']} | peak_rss={r_sh1['peak_rss_mib']:.1f} MiB (delta={r_sh1['delta_rss_mib']:.1f} MiB)")

        print("[3/5] Running PBMC-68k 4-method SHARED-SORT run_rank_family (4t)...")
        r_sh4 = run_worker_subprocess("pbmc68k_shared_4t", None)
        print(f"  Shared 4t:   wall={r_sh4['wall_s']:.2f}s | sorted={r_sh4['expression_vectors_sorted']} | peak_rss={r_sh4['peak_rss_mib']:.1f} MiB (delta={r_sh4['delta_rss_mib']:.1f} MiB)")

        exact_68k = {}
        for key in ("aucell", "ssgsea", "jasmine", "viper_es", "viper_nes"):
            a = np.load(sep_dir / f"{key}.npy")
            b = np.load(sh1_dir / f"{key}.npy")
            exact_68k[key] = float(np.max(np.abs(a - b)))
        print(f"  68k full-matrix exactness (shared vs separate max_abs_err): {exact_68k}")

    print("[4/5] Running PBMC-68k sparse CSR Moment family (GSVA z-score + AddModuleScore)...")
    r_mom68 = run_worker_subprocess("pbmc68k_sparse_moments", None)
    print(f"  68k GSVA zscore sparse: wall={r_mom68['gsva_zscore']['wall_s']:.2f}s | delta_rss={r_mom68['gsva_zscore']['delta_rss_mib']:.1f} MiB | err1500={r_mom68['gsva_zscore']['subset1500_max_abs_err_vs_dense']:.2e}")
    print(f"  68k AddModuleScore sparse: wall={r_mom68['add_module_score']['wall_s']:.2f}s | delta_rss={r_mom68['add_module_score']['delta_rss_mib']:.1f} MiB | err1500={r_mom68['add_module_score']['subset1500_max_abs_err_vs_dense']:.2e}")

    print("[5/5] Running real 108,717-cell human_108k.h5ad backed='r' out-of-core rank + moments...")
    r_108_rank = run_worker_subprocess("human108k_backed_rank", None)
    print(
        f"  108k backed rank-family (4 methods, 1t, memmap): cold_open={r_108_rank['cold_open_s']:.3f}s | "
        f"wall={r_108_rank['wall_s']:.2f}s | peak_rss={r_108_rank['peak_rss_mib']:.1f} MiB (delta={r_108_rank['delta_rss_mib']:.1f} MiB) | "
        f"disk_memmap={r_108_rank['memmap_disk_mib']:.1f} MiB | err512={r_108_rank['subset512_backed_vs_inmemory_max_abs_err']}"
    )
    r_108_mom = run_worker_subprocess("human108k_backed_moments", None)
    print(
        f"  108k backed moments: zscore={r_108_mom['gsva_zscore']['wall_s']:.2f}s (delta_rss={r_108_mom['gsva_zscore']['delta_rss_mib']:.1f} MiB), "
        f"ams={r_108_mom['add_module_score']['wall_s']:.2f}s (delta_rss={r_108_mom['add_module_score']['delta_rss_mib']:.1f} MiB)"
    )

    out = {
        "pbmc68k_theoretical_memory": {
            "shared_ranks_only_1f64_2u32_gib": float(shared_ranks_gib),
            "shared_ranks_plus_dense_expr_f64_gib": float(with_expr_gib),
        },
        "pbmc68k_4method_ablation": {
            "separate_1t": r_sep,
            "shared_1t": r_sh1,
            "shared_4t": r_sh4,
            "speedup_shared1t_vs_separate1t": float(r_sep["wall_s"] / r_sh1["wall_s"]),
            "speedup_shared4t_vs_separate1t": float(r_sep["wall_s"] / r_sh4["wall_s"]),
            "exactness_shared1t_vs_separate1t_max_abs_err": exact_68k,
        },
        "pbmc68k_sparse_moments": r_mom68,
        "human108k_backed_rank_family": r_108_rank,
        "human108k_backed_moments": r_108_mom,
    }
    out_path = BENCH_DIR / "sclazy_68k_108k_results.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--worker", default=None)
    parser.add_argument("--out-dir", default=None)
    args = parser.parse_args()
    if args.worker:
        out_dir = Path(args.out_dir) if args.out_dir else None
        dispatch = {
            "pbmc68k_separate_1t": lambda: worker_pbmc68k_separate_1t(out_dir),
            "pbmc68k_shared_1t": lambda: worker_pbmc68k_shared(1, out_dir),
            "pbmc68k_shared_4t": lambda: worker_pbmc68k_shared(4, out_dir),
            "pbmc68k_sparse_moments": worker_pbmc68k_sparse_moments,
            "human108k_backed_rank": worker_human108k_backed_rank,
            "human108k_backed_moments": worker_human108k_backed_moments,
        }
        res = dispatch[args.worker]()
        print("WORKER_JSON:" + json.dumps(res))
    else:
        main()
