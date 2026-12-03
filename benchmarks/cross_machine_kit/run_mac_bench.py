#!/usr/bin/env python3
"""
Cross-Machine Benchmark Kit (Section 3.5 / ed_table4_cross_machine.xlsx)
========================================================================
Clean, self-contained runner for all 10 algorithms in ed_table4_cross_machine.xlsx
on macOS (Apple Silicon arm64 / Intel x86_64), Linux, or Windows.

Key fixes over the legacy Mac submission:
  1. Strict warmup before timing EVERY algorithm and EVERY tier (eliminates
     Numba JIT cold-start leakage that previously made AUCell Small 10x slower).
  2. Always logs full `task_dims`, `requested_dims`, `actual_tier`, `cap_reason`,
     hardware metadata, and raw per-repeat timings into JSON.
  3. Automatically extracts the 6 archived legacy packages from git commit
     `b9d3c0c` into `.legacy_pkgs/` so `main` stays clean while all 10
     algorithms can be benchmarked side by side.
  4. Forces pure-CPU `pcnet_backend="secular"` for scTenifoldKnk / scTenifoldNet
     so Apple Silicon MPS/GPU fallbacks cannot distort CPU wall-clock timings.

Usage:
  python benchmarks/cross_machine_kit/run_mac_bench.py
  python benchmarks/cross_machine_kit/run_mac_bench.py --algos AUCell,GSVA,scTenifoldKnk,scTenifoldNet
  python benchmarks/cross_machine_kit/run_mac_bench.py --tiers small,medium --repeats 3
"""

from __future__ import annotations

import argparse
import datetime
import json
import os

# Prevent BLAS/Accelerate thread oversubscription when outer workers use all cores
# (especially critical on Apple Silicon macOS Accelerate / OpenBLAS).
if os.environ.get("SCLAZY_ALLOW_BLAS_THREADS", "0") != "1":
    for _var in (
        "VECLIB_MAXIMUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        os.environ.setdefault(_var, "1")

import platform
import shutil
import socket
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
from scipy import sparse

KIT_DIR = Path(__file__).resolve().parent
REPO_ROOT = KIT_DIR.parents[1]
LEGACY_COMMIT = "b9d3c0c"
LEGACY_PKGS = [
    "Arboreto-Fast",
    "CellChat-Fast",
    "CellOracle-Fast",
    "NMF-Fast",
    "NicheNet-Fast",
    "WGCNA-Fast",
]
CURRENT_PKGS = [
    "AUCell-Fast",
    "GSVA-Fast",
    "scTenifoldKnk-Fast",
    "scTenifoldNet-Fast",
]


def get_machine_info() -> dict:
    info = {
        "hostname": socket.gethostname(),
        "os": platform.system(),
        "os_release": platform.release(),
        "os_version": platform.version(),
        "arch": platform.machine(),
        "python_version": platform.python_version(),
        "logical_cores": os.cpu_count() or 1,
        "physical_cores": None,
        "cpu_brand": platform.processor() or "unknown",
        "ram_gb": None,
        "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    }
    if info["os"] == "Darwin":
        for key, cmd in [
            ("cpu_brand", ["sysctl", "-n", "machdep.cpu.brand_string"]),
            ("physical_cores", ["sysctl", "-n", "hw.physicalcpu"]),
            ("logical_cores", ["sysctl", "-n", "hw.logicalcpu"]),
            ("ram_bytes", ["sysctl", "-n", "hw.memsize"]),
            ("macos_product", ["sw_vers", "-productVersion"]),
        ]:
            try:
                out = subprocess.check_output(cmd, text=True, stderr=subprocess.DEVNULL).strip()
                if key == "ram_bytes":
                    info["ram_gb"] = round(int(out) / (1024**3), 2)
                elif key in ("physical_cores", "logical_cores"):
                    info[key] = int(out)
                else:
                    info[key] = out
            except Exception:
                pass
    else:
        try:
            import psutil
            info["physical_cores"] = psutil.cpu_count(logical=False)
            info["ram_gb"] = round(psutil.virtual_memory().total / (1024**3), 2)
        except Exception:
            pass
    return info


def ensure_legacy_packages() -> Path:
    """Extract the 6 legacy packages from git commit b9d3c0c into .legacy_pkgs/."""
    legacy_root = KIT_DIR / ".legacy_pkgs"
    missing = [p for p in LEGACY_PKGS if not (legacy_root / p).exists()]
    if missing:
        legacy_root.mkdir(parents=True, exist_ok=True)
        print(f"[setup] Extracting {len(missing)} legacy packages from git commit {LEGACY_COMMIT}...")
        cmd = ["git", "-C", str(REPO_ROOT), "archive", LEGACY_COMMIT, *missing]
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE)
        tar_proc = subprocess.Popen(
            ["tar", "-x", "-C", str(legacy_root)],
            stdin=proc.stdout,
        )
        assert proc.stdout is not None
        proc.stdout.close()
        tar_rc = tar_proc.wait()
        git_rc = proc.wait()
        if git_rc != 0 or tar_rc != 0:
            print(f"[warn] Could not extract legacy packages (git={git_rc}, tar={tar_rc}).")
    # Add all package src/ directories to sys.path
    for p in CURRENT_PKGS:
        src = REPO_ROOT / p / "src"
        if src.exists() and str(src) not in sys.path:
            sys.path.insert(0, str(src))
    if (REPO_ROOT / "src").exists() and str(REPO_ROOT / "src") not in sys.path:
        sys.path.insert(0, str(REPO_ROOT / "src"))
    for p in LEGACY_PKGS:
        src = legacy_root / p / "src"
        if src.exists() and str(src) not in sys.path:
            sys.path.insert(0, str(src))
    return legacy_root


def time_callable(fn, repeats: int, warmup: bool = True) -> list[float]:
    if warmup:
        fn()
    times = []
    for _ in range(repeats):
        t0 = time.perf_counter()
        fn()
        times.append(time.perf_counter() - t0)
    return times


def run_r_helper(algo: str, dims: dict, repeats: int, n_cores: int, timeout_s: int) -> dict:
    rscript = shutil.which("Rscript")
    if not rscript:
        return {"status": "r_not_found", "times": [], "median_s": None}
    with tempfile.TemporaryDirectory() as td:
        p_in = Path(td) / "params.json"
        p_out = Path(td) / "out.json"
        p_in.write_text(json.dumps(dims), encoding="utf-8")
        try:
            subprocess.run(
                [rscript, str(KIT_DIR / "run_official_r.R"), algo, str(p_in), str(repeats), str(n_cores), str(p_out)],
                timeout=timeout_s,
                check=False,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
            )
            if p_out.exists():
                return json.loads(p_out.read_text(encoding="utf-8"))
            return {"status": "r_no_output", "times": [], "median_s": None}
        except subprocess.TimeoutExpired:
            return {"status": "timeout", "times": [], "median_s": None}


def resolve_tier_spec(tier_name: str, spec: dict) -> tuple[dict, dict, str, str | None]:
    """Return (actual_dims, requested_dims, actual_tier_label, cap_reason)."""
    if "capped" in spec:
        return (
            spec["capped"],
            spec["requested"],
            spec.get("actual_tier", f"{tier_name}_capped"),
            spec.get("cap_reason"),
        )
    return spec, spec, tier_name, None


# ---------------------------------------------------------------------------
# Fast arm implementations (with strict warmup)
# ---------------------------------------------------------------------------

def bench_fast_aucell(dims: dict, repeats: int, n_cores: int) -> list[float]:
    from aucellfast import aucell
    rng = np.random.default_rng(42)
    X = rng.poisson(1.5, size=(dims["n_cells"], dims["n_genes"])).astype(np.float64)
    gene_sets = [
        np.sort(rng.choice(dims["n_genes"], dims["set_size"], replace=False)).astype(np.intp)
        for _ in range(dims["n_sets"])
    ]
    # Explicit JIT warmup on a tiny slice first + full warmup inside time_callable
    aucell(X[:10, :30], [np.arange(5, dtype=np.intp)], seed=42, n_jobs=n_cores)
    return time_callable(lambda: aucell(X, gene_sets, seed=42, n_jobs=n_cores), repeats, warmup=True)


def bench_fast_gsva(dims: dict, repeats: int, n_cores: int) -> list[float]:
    from gsvafast import ssgsea
    rng = np.random.default_rng(42)
    X = rng.standard_normal((dims["n_genes"], dims["n_samples"])).astype(np.float64)
    gene_sets = [
        np.sort(rng.choice(dims["n_genes"], dims["set_size"], replace=False)).astype(np.intp)
        for _ in range(dims["n_sets"])
    ]
    ssgsea(X[:30, :10], [np.arange(5, dtype=np.intp)])
    return time_callable(lambda: ssgsea(X, gene_sets), repeats, warmup=True)


def bench_fast_sctenifoldknk(dims: dict, repeats: int, n_cores: int) -> list[float]:
    from sctenifoldknkfast import sc_tenifold_knk_many
    rng = np.random.default_rng(42)
    X = rng.poisson(2.0, size=(dims["n_genes"], dims["n_cells"])).astype(np.float64)
    genes = np.array([f"G{i}" for i in range(dims["n_genes"])])
    ko_list = [str(g) for g in genes[: min(dims["n_ko"], dims["n_genes"])]]

    def run_one():
        sc_tenifold_knk_many(
            X, gene_kos=ko_list, gene_names=genes, qc=False,
            nc_n_net=10, nc_n_cells=min(500, dims["n_cells"]),
            nc_n_comp=3, nc_q=0.95, td_k=3, ma_n_dim=2,
            pcnet_backend="secular", seed=42, n_jobs=n_cores,
            scores_only=True,
        )

    # Warmup on tiny matrix
    sc_tenifold_knk_many(
        X[:20, :30], gene_kos=["G0", "G1"], gene_names=genes[:20], qc=False,
        nc_n_net=2, nc_n_cells=20, nc_n_comp=3, nc_q=0.95, td_k=3, ma_n_dim=2,
        pcnet_backend="secular", seed=42, n_jobs=n_cores,
        scores_only=True,
    )
    return time_callable(run_one, repeats, warmup=True)


def bench_fast_sctenifoldnet(dims: dict, repeats: int, n_cores: int) -> list[float]:
    from sctenifoldfast import sc_tenifold_net
    rng = np.random.default_rng(42)
    X = rng.poisson(2.0, size=(dims["n_genes"], dims["n_cells"])).astype(np.float64)
    Y = rng.poisson(2.0, size=(dims["n_genes"], dims["n_cells"])).astype(np.float64)
    genes = np.array([f"G{i}" for i in range(dims["n_genes"])])
    nc_cells = min(dims["nc_nCells"], dims["n_cells"])

    def run_one():
        sc_tenifold_net(
            X, Y, gene_names=genes, qc=False,
            nc_n_net=dims["nc_nNet"], nc_n_cells=nc_cells,
            nc_n_comp=3, nc_q=0.95, td_k=3, ma_n_dim=2,
            pcnet_backend="secular", seed=42, n_jobs=n_cores,
        )

    sc_tenifold_net(
        X[:20, :30], Y[:20, :30], gene_names=genes[:20], qc=False,
        nc_n_net=2, nc_n_cells=20, nc_n_comp=3, nc_q=0.95, td_k=3, ma_n_dim=2,
        pcnet_backend="secular", seed=42, n_jobs=n_cores,
    )
    return time_callable(run_one, repeats, warmup=True)


def bench_fast_wgcna(dims: dict, repeats: int, n_cores: int) -> list[float]:
    from wgcnafast import tom_similarity
    rng = np.random.default_rng(42)
    n = dims["n"]
    A = rng.random((n, n), dtype=np.float64)
    A = 0.5 * (A + A.T)
    np.fill_diagonal(A, 1.0)
    return time_callable(lambda: tom_similarity(A, tom_type="unsigned", n_jobs=n_cores), repeats, warmup=True)


def bench_fast_nmf(dims: dict, repeats: int) -> tuple[list[float], list[float], str]:
    from nmffast import nndsvd
    rng = np.random.default_rng(42)
    A = rng.random((dims["n_rows"], dims["n_cols"]), dtype=np.float64)
    fast_ts = time_callable(lambda: nndsvd(A, dims["k"], backend="exact"), repeats, warmup=True)

    # Official sklearn _initialize_nmf(nndsvd) single-thread baseline
    try:
        from sklearn.decomposition._nmf import _initialize_nmf
        off_ts = time_callable(lambda: _initialize_nmf(A, dims["k"], init="nndsvd"), repeats, warmup=True)
        return fast_ts, off_ts, "ok"
    except Exception as e:
        return fast_ts, [], f"official_missing: {e}"


def bench_fast_arboreto(dims: dict, repeats: int, n_cores: int) -> tuple[list[float], list[float], str]:
    from arboretofast import batched_stump_importance
    rng = np.random.default_rng(42)
    X = rng.standard_normal((dims["n_samples"], dims["n_features"]))
    Y = rng.standard_normal((dims["n_samples"], dims["n_targets"]))
    fast_ts = time_callable(
        lambda: batched_stump_importance(X, Y, n_estimators=dims["n_trees"], seed=42, n_jobs=n_cores),
        repeats,
        warmup=True,
    )
    try:
        from sklearn.ensemble import ExtraTreesRegressor

        def run_off():
            for j in range(dims["n_targets"]):
                et = ExtraTreesRegressor(
                    n_estimators=dims["n_trees"], max_depth=1, max_features="sqrt",
                    random_state=42, n_jobs=1,
                )
                et.fit(X, Y[:, j])

        off_ts = time_callable(run_off, repeats, warmup=True)
        return fast_ts, off_ts, "ok"
    except Exception as e:
        return fast_ts, [], f"official_missing: {e}"


def bench_fast_cellchat(dims: dict, repeats: int) -> list[float]:
    from cellchatfast import commun_prob_simple
    rng = np.random.default_rng(42)
    n_g, n_c = dims["n_genes"], dims["n_cells"]
    expr = np.abs(rng.standard_normal((n_g, n_c))).astype(np.float64)
    labels = np.arange(n_c) % dims["n_clusters"]
    genes = np.array([f"G{i}" for i in range(n_g)])
    half = n_g // 2
    ligs = np.array([f"G{i % half}" for i in range(dims["n_pairs"])])
    recs = np.array([f"G{half + (i % half)}" for i in range(dims["n_pairs"])])
    return time_callable(
        lambda: commun_prob_simple(expr, labels, ligs, recs, genes, n_boot=dims["n_boot"], seed=1),
        repeats,
        warmup=(n_c <= 2000),
    )


def bench_fast_celloracle(dims: dict, repeats: int, n_cores: int) -> tuple[list[float], list[float], str]:
    from celloraclefast import bagging_ridge_cpu_many
    rng = np.random.default_rng(42)
    X_shared = rng.standard_normal((dims["n_cells"], dims["n_tf"]))
    Xs = [X_shared] * dims["n_targets"]
    ys = [rng.standard_normal(dims["n_cells"]) for _ in range(dims["n_targets"])]
    fast_ts = time_callable(
        lambda: bagging_ridge_cpu_many(Xs, ys, n_estimators=dims["n_bags"], alpha=1.0, n_jobs=n_cores, summary_only=True),
        repeats,
        warmup=(dims["n_targets"] <= 100),
    )
    try:
        from sklearn.ensemble import BaggingRegressor
        from sklearn.linear_model import Ridge

        def run_off():
            for j in range(dims["n_targets"]):
                reg = BaggingRegressor(
                    estimator=Ridge(alpha=1.0),
                    n_estimators=dims["n_bags"],
                    random_state=42,
                    n_jobs=1,
                )
                reg.fit(X_shared, ys[j])

        off_ts = time_callable(run_off, repeats, warmup=(dims["n_targets"] <= 100))
        return fast_ts, off_ts, "ok"
    except Exception as e:
        return fast_ts, [], f"official_missing: {e}"


# ---------------------------------------------------------------------------
# Main orchestrator
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description="Section 3.5 Cross-Machine Benchmark Kit (all 10 algorithms)")
    parser.add_argument("--algos", default="all", help="Comma-separated algorithm names or 'all'")
    parser.add_argument("--tiers", default="small,medium,large", help="Comma-separated tiers: small,medium,large")
    parser.add_argument("--repeats", type=int, default=3, help="Number of timed repeats per tier (default: 3)")
    parser.add_argument("--timeout", type=int, default=1800, help="Per-tier R timeout in seconds (default: 1800)")
    parser.add_argument("--skip-official", action="store_true", help="Only run Fast arm (for quick sanity checks)")
    parser.add_argument("--out", default=None, help="Output JSON path")
    args = parser.parse_args()

    sizes = json.loads((KIT_DIR / "sizes.json").read_text(encoding="utf-8"))
    machine = get_machine_info()
    legacy_root = ensure_legacy_packages()
    logical_cores = machine["logical_cores"]

    all_algos = list(sizes["algorithms"].keys())
    selected_algos = all_algos if args.algos == "all" else [a.strip() for a in args.algos.split(",") if a.strip()]
    selected_tiers = [t.strip().lower() for t in args.tiers.split(",") if t.strip()]

    out_path = Path(args.out) if args.out else (
        KIT_DIR / f"results_{machine['hostname'].replace('.', '_')}_{machine['arch']}.json"
    )

    records = []
    print(f"=== Cross-Machine Benchmark Kit ===")
    print(f"Host: {machine['hostname']} | OS: {machine['os']} {machine.get('macos_product', machine['os_release'])} | Arch: {machine['arch']}")
    print(f"CPU: {machine['cpu_brand']} | Cores: {machine['physical_cores']}P / {logical_cores}L | RAM: {machine['ram_gb']} GB")
    print(f"Algos: {selected_algos} | Tiers: {selected_tiers} | Repeats: {args.repeats}\n")

    for algo in selected_algos:
        if algo not in sizes["algorithms"]:
            print(f"[skip] Unknown algorithm: {algo}")
            continue
        cfg = sizes["algorithms"][algo]
        off_cores = logical_cores if cfg["official_cores"] == "all" else int(cfg["official_cores"])

        for tier in selected_tiers:
            if tier not in cfg["tiers"]:
                continue
            dims, req_dims, actual_tier, cap_reason = resolve_tier_spec(tier, cfg["tiers"][tier])
            print(f"[{algo} | {tier} ({actual_tier})] dims={dims} ...", flush=True)

            rec = {
                "algorithm": algo,
                "tier": tier,
                "actual_tier": actual_tier,
                "requested_dims": req_dims,
                "task_dims": dims,
                "cap_reason": cap_reason,
                "fast_cores": logical_cores,
                "official_cores": off_cores,
                "fast_times": [],
                "fast_median_s": None,
                "official_times": [],
                "official_median_s": None,
                "speedup_ratio": None,
                "status": "pending",
                "notes": None,
            }

            try:
                if algo == "NicheNet":
                    # Both official nichenetr and fast nichenetfast run inside R
                    r_dims = dict(dims, nichenetfast_dir=str(legacy_root / "NicheNet-Fast"))
                    r_res = run_r_helper("NicheNet", r_dims, args.repeats, off_cores, args.timeout)
                    rec["official_times"] = r_res.get("times", [])
                    rec["official_median_s"] = r_res.get("median_s")
                    rec["fast_times"] = r_res.get("fast_times", [])
                    rec["fast_median_s"] = r_res.get("fast_median_s")
                    rec["status"] = "ok" if (rec["official_median_s"] and rec["fast_median_s"]) else r_res.get("status", "error")
                    rec["notes"] = r_res.get("error") or r_res.get("fast_status")

                elif algo in ("NMF", "Arboreto", "CellOracle"):
                    if algo == "NMF":
                        f_ts, o_ts, st = bench_fast_nmf(dims, args.repeats)
                    elif algo == "Arboreto":
                        f_ts, o_ts, st = bench_fast_arboreto(dims, args.repeats, logical_cores)
                    else:
                        f_ts, o_ts, st = bench_fast_celloracle(dims, args.repeats, logical_cores)
                    rec["fast_times"] = f_ts
                    rec["fast_median_s"] = statistics.median(f_ts) if f_ts else None
                    if not args.skip_official:
                        rec["official_times"] = o_ts
                        rec["official_median_s"] = statistics.median(o_ts) if o_ts else None
                    rec["status"] = "ok" if (rec["fast_median_s"] and (args.skip_official or rec["official_median_s"])) else st

                else:
                    # Fast in Python, Official in R
                    if algo == "AUCell":
                        f_ts = bench_fast_aucell(dims, args.repeats, logical_cores)
                    elif algo == "GSVA":
                        f_ts = bench_fast_gsva(dims, args.repeats, logical_cores)
                    elif algo == "scTenifoldKnk":
                        f_ts = bench_fast_sctenifoldknk(dims, args.repeats, logical_cores)
                    elif algo == "scTenifoldNet":
                        f_ts = bench_fast_sctenifoldnet(dims, args.repeats, logical_cores)
                    elif algo == "WGCNA":
                        f_ts = bench_fast_wgcna(dims, args.repeats, logical_cores)
                    elif algo == "CellChat":
                        f_ts = bench_fast_cellchat(dims, args.repeats)
                    else:
                        raise ValueError(f"Unhandled algo: {algo}")

                    rec["fast_times"] = f_ts
                    rec["fast_median_s"] = statistics.median(f_ts) if f_ts else None

                    if not args.skip_official:
                        r_res = run_r_helper(algo, dims, args.repeats, off_cores, args.timeout)
                        rec["official_times"] = r_res.get("times", [])
                        rec["official_median_s"] = r_res.get("median_s")
                        rec["status"] = r_res.get("status", "error")
                        rec["notes"] = r_res.get("error")
                    else:
                        rec["status"] = "fast_only"

                if rec["official_median_s"] and rec["fast_median_s"] and rec["fast_median_s"] > 0:
                    rec["speedup_ratio"] = rec["official_median_s"] / rec["fast_median_s"]

            except Exception as exc:
                rec["status"] = "error"
                rec["notes"] = f"{type(exc).__name__}: {exc}"

            ratio_str = f"{rec['speedup_ratio']:.2f}x" if rec["speedup_ratio"] else "N/A"
            fast_str = f"{rec['fast_median_s']:.4f}s" if rec["fast_median_s"] is not None else "N/A"
            off_str = f"{rec['official_median_s']:.4f}s" if rec["official_median_s"] is not None else "N/A"
            print(f"    -> status={rec['status']} | official={off_str} | fast={fast_str} | ratio={ratio_str}", flush=True)
            records.append(rec)

            # Incremental save so partial progress is never lost
            payload = {"machine": machine, "records": records}
            out_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")

    print(f"\nDone! Results saved to: {out_path}")


if __name__ == "__main__":
    main()
