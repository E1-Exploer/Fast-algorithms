"""Medium old Fast 0.2.0 vs new Fast 0.2.1 (same seed, live timing)."""

from __future__ import annotations

import importlib.util
import statistics
import sys
import time
from pathlib import Path

import numpy as np

NEW_SRC = Path(__file__).resolve().parents[1] / "src"
FROZEN_SRC = Path("/tmp/celloraclefast_v020/src")


def _load(name: str, src: Path):
    sys.path.insert(0, str(src))
    try:
        return importlib.import_module(name)
    finally:
        if str(src) in sys.path:
            sys.path.remove(str(src))


def _median(times: list[float]) -> float:
    return float(statistics.median(times))


def main() -> None:
    n_t, n_c, n_p, n_b = 200, 2000, 100, 200
    seed = 21
    rng = np.random.RandomState(seed)
    matrices = [
        rng.normal(size=(n_c, n_p)).astype(np.float32) for _ in range(n_t)
    ]
    responses = [rng.normal(size=n_c).astype(np.float32) for _ in range(n_t)]

    old_mod = _load("celloraclefast", FROZEN_SRC)
    # Reload new after removing frozen from path.
    for key in list(sys.modules):
        if key == "celloraclefast" or key.startswith("celloraclefast."):
            del sys.modules[key]
    new_mod = _load("celloraclefast", NEW_SRC)

    import torch

    old_sched = old_mod.generate_bagging_schedule(n_c, n_p, n_b)
    new_sched = new_mod.generate_bagging_schedule(n_c, n_p, n_b)
    np.testing.assert_array_equal(old_sched.features, new_sched.features)
    np.testing.assert_array_equal(old_sched.samples, new_sched.samples)

    def run_old():
        return old_mod.bagging_ridge_gpu_many(
            matrices,
            responses,
            n_estimators=n_b,
            bag_batch_size=32,
            target_batch_size=8,
            schedule=old_sched,
        )

    def run_new():
        return new_mod.bagging_ridge_gpu_many(
            matrices,
            responses,
            n_estimators=n_b,
            schedule=new_sched,
        )

    _ = run_old()
    _ = run_new()
    torch.cuda.synchronize()

    old_times = []
    old_frames = None
    for _i in range(3):
        torch.cuda.synchronize()
        started = time.perf_counter()
        old_frames = run_old()
        torch.cuda.synchronize()
        old_times.append(time.perf_counter() - started)

    new_times = []
    new_frames = None
    for _i in range(3):
        torch.cuda.synchronize()
        started = time.perf_counter()
        new_frames = run_new()
        torch.cuda.synchronize()
        new_times.append(time.perf_counter() - started)

    max_coef = max(
        float(np.nanmax(np.abs(left.to_numpy() - right.to_numpy())))
        for left, right in zip(old_frames, new_frames, strict=True)
    )
    old_stats = [old_mod.stats_from_coefficients(f) for f in old_frames]
    new_stats = [new_mod.stats_from_coefficients(f) for f in new_frames]
    max_p = max(
        float(np.nanmax(np.abs(a["p"].to_numpy() - b["p"].to_numpy())))
        for a, b in zip(old_stats, new_stats, strict=True)
    )
    old_s = _median(old_times)
    new_s = _median(new_times)
    print(
        {
            "size": f"{n_t} tgt x {n_c} cells x {n_p} TF x {n_b} bag",
            "seed": seed,
            "old_version": getattr(old_mod, "__version__", "0.2.0-frozen"),
            "new_version": new_mod.__version__,
            "old_gpu_runs": old_times,
            "new_gpu_runs": new_times,
            "old_gpu_seconds": old_s,
            "new_gpu_seconds": new_s,
            "speedup": old_s / new_s if new_s else None,
            "max_abs_coefficient_difference": max_coef,
            "max_abs_pvalue_difference": max_p,
            "host_threads": new_mod.host_thread_count(),
            "device": new_mod.cuda_device_info(),
        }
    )


if __name__ == "__main__":
    main()
