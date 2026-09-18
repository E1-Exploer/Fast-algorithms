"""One isolated arm; time only the shared-plan stump evaluator."""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import resource
import sys
import time
from pathlib import Path

import numpy as np


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--reference-file", type=Path, required=True)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--arm", required=True, choices=("official",
        "scalar_sum_sumsq_reference", "baseline", "fast_all",
        "fast_off_stump_gemm_pool", "fast_off_shared_mask", "fast_off_precision_fallback"))
    args = parser.parse_args()
    sys.path.insert(0, str(args.source / "src"))
    import arboretofast
    from arboretofast import et

    with np.load(args.input, allow_pickle=False) as saved:
        x, y = saved["x"], saved["y"]
        plan = et.StumpPlan(saved["features"], saved["thresholds"])
        forbid = saved["forbid"]
        target_names, predictor_names = saved["target_names"], saved["predictor_names"]
    settings = dict(ARBORETOFAST_JOBS=os.environ.get("ARBORETOFAST_JOBS"),
        n_jobs=None, plan_seed=666, n_estimators=100, max_features="sqrt",
        mtry=16, shared_mask=True, precision_fallback=bool(getattr(et, "_PRECISION_FALLBACK", False)))
    settings["effective_target_workers"] = (1 if args.arm in
        ("official", "scalar_sum_sumsq_reference", "baseline", "fast_off_stump_gemm_pool")
        else max(1, min(et.stump_threadpool_workers(y.shape[1]), y.shape[1] // 32)))
    if args.arm == "baseline":
        settings["baseline_default_scheduling"] = "0.2.1 n_jobs=None returns before launching the target pool"
    if args.arm in ("official", "scalar_sum_sumsq_reference"):
        spec = importlib.util.spec_from_file_location("stump_scalar_reference", args.reference_file)
        reference = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(reference)
        function = (reference.scalar_variance_reference if args.arm == "official"
            else reference.scalar_plan_reference)
        settings["reference_definition"] = ("original scalar np.var of each child partition; sole accuracy reference"
            if args.arm == "official" else "scalar sum/sumsq MSE with right sums by subtraction; diagnostic only")
        settings["reference_snapshot"] = str(args.reference_file.resolve())
        evaluate = lambda: function(x, y, plan, forbid)
    else:
        if args.arm == "fast_off_stump_gemm_pool":
            settings["n_jobs"] = 1
        if args.arm == "fast_off_precision_fallback":
            if not hasattr(et, "_PRECISION_FALLBACK"):
                raise RuntimeError("The selected source has no precision fallback to disable")
            et._PRECISION_FALLBACK = False
            settings["precision_fallback"] = False
        if args.arm == "fast_off_shared_mask":
            prepare = et._prepare_stump_block
            accumulate = et._stump_accumulate_block

            def defer_prepare(*parameters):
                # Only the target-independent preparation moves into each
                # worker; formulas, schedules, pool, and output writes stay.
                return parameters, None, None, None

            def per_target_block(importance, y, y2, sum_y, sum_y2, parent,
                    features, parameters, _left, _right, _valid, forbid, n_f,
                    *extras, **kwargs):
                stacked, left, right, valid = prepare(*parameters)
                return accumulate(importance, y, y2, sum_y, sum_y2, parent,
                    features, stacked, left, right, valid, forbid, n_f,
                    *extras, **kwargs)

            et._prepare_stump_block = defer_prepare
            et._stump_accumulate_block = per_target_block
            settings["shared_mask"] = False
        evaluate = lambda: et.batched_stump_importance(
            x, y, plan=plan, forbid=forbid, n_jobs=settings["n_jobs"])
    print(f"Loaded fixed input; entering {args.arm} shared-plan stump evaluator", flush=True)
    started = time.perf_counter()
    result = evaluate()
    wall_s = time.perf_counter() - started
    if result.shape != (len(target_names), len(predictor_names)) or not np.isfinite(result).all():
        raise ValueError("Expected a finite, complete targets-by-predictors result")
    np.savez_compressed(str(args.output) + ".npz", importance=result,
        target_names=target_names, predictor_names=predictor_names)
    stats = dict(wall_s=wall_s, source_path=str(args.source.resolve()),
        source_version=arboretofast.__version__, settings=settings,
        peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        python_version=sys.version.split()[0], numpy_version=np.__version__,
        timing_scope="public batched_stump_importance or complete scalar reference evaluation only; imports, input/plan loading, and result writing excluded",
        estimator_scope="shared-plan depth-1 stumps only; official arm is a scalar arithmetic reference, not upstream GENIE3 or GRNBoost2")
    Path(str(args.output) + ".stats.json").write_text(json.dumps(stats, indent=2) + "\n")
    print(json.dumps(stats), flush=True)


if __name__ == "__main__":
    main()
