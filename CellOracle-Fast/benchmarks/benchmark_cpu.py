"""Fresh-process CPU experiments; no benchmark runs during import.

Compare the frozen Fast source, current Fast source, and the explicit sklearn
bagging definition. The latter is a kernel reference, not official CellOracle.
Only positive target worker counts are used for comparable process RSS.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import time
from types import SimpleNamespace


def parser():
    result = argparse.ArgumentParser(description=__doc__)
    package = Path(__file__).resolve().parents[1]
    result.add_argument("--old-src", type=Path, default=(
        package.parents[1] / "work/six-algorithm-optimization/baseline/CellOracle-Fast/src"
    ))
    result.add_argument("--new-src", type=Path, default=package / "src")
    result.add_argument("--mode", choices=["core", "adapter", "assembly", "summary"],
                        default="adapter")
    result.add_argument("--targets", type=int, default=32)
    result.add_argument("--cells", type=int, default=1000)
    result.add_argument("--predictors", type=int, default=50)
    result.add_argument("--bags", type=int, default=200)
    result.add_argument("--jobs", type=int, default=1)
    result.add_argument("--batch-size", type=int, default=32)
    result.add_argument("--dtype", choices=["float32", "float64"], default="float32")
    result.add_argument("--seed", type=int, default=123)
    result.add_argument("--repeats", type=int, default=3)
    result.add_argument("--check-targets", type=int, default=8,
                        help="Save coefficient arrays for this many targets; compare all summaries.")
    result.add_argument("--save-coefs", action="store_true")
    result.add_argument("--heterogeneous", action="store_true",
                        help="Use 50%% to 100%% of the regulators for different adapter targets.")
    result.add_argument("--output", type=Path, default=Path("cpu-results.json"))
    result.add_argument("--worker", choices=["old", "new", "sklearn"], help=argparse.SUPPRESS)
    result.add_argument("--artifact", type=Path, help=argparse.SUPPRESS)
    return result


def worker(args):
    import resource
    import numpy as np
    import pandas as pd
    import scipy
    from scipy.stats import ttest_1samp
    import sklearn
    from sklearn.ensemble import BaggingRegressor
    from sklearn.linear_model import Ridge
    from threadpoolctl import threadpool_limits

    if args.worker != "sklearn":
        source = args.old_src if args.worker == "old" else args.new_src
        sys.path.insert(0, str(source.resolve()))
        import celloraclefast as fast
    else:
        fast = None

    def reference_coefficients(X, y, names):
        kwargs = dict(n_estimators=args.bags, bootstrap=True, max_features=0.8,
                      n_jobs=1, random_state=123, verbose=False)
        ridge = Ridge(alpha=1.0, solver="auto", random_state=123)
        try:
            model = BaggingRegressor(estimator=ridge, **kwargs)
        except TypeError:
            model = BaggingRegressor(base_estimator=ridge, **kwargs)
        model.fit(X, y)
        return reference_assembly(model, names)

    def reference_assembly(model, names):
        names = np.asarray(names, dtype=object)
        return pd.concat(
            [pd.Series(est.coef_, index=names[indices])
             for est, indices in zip(model.estimators_, model.estimators_features_, strict=True)],
            axis=1, sort=False,
        ).transpose()

    def reference_stats(frame):
        mean = frame.mean()
        p = frame.apply(lambda column: ttest_1samp(column.dropna(), 0)[1]).fillna(1)
        return pd.DataFrame({"coef_mean": mean, "coef_abs": mean.abs(),
                             "p": p, "-logp": -np.log10(p)})

    def peak_rss_mib():
        value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return value / (1024 ** 2 if sys.platform == "darwin" else 1024)

    rng = np.random.RandomState(args.seed)
    names = [f"tf{i:05d}" for i in range(args.predictors)]
    outputs = {}

    def record_frame(name, frame):
        ordered = frame.sort_index(axis=0).sort_index(axis=1)
        outputs[name] = ordered.to_numpy()
        outputs[name + "/rows"] = np.asarray(ordered.index, dtype=str)
        outputs[name + "/columns"] = np.asarray(ordered.columns, dtype=str)

    prepared = time.perf_counter()
    if args.mode == "core":
        matrices = [rng.normal(size=(args.cells, args.predictors)).astype(args.dtype)
                    for _ in range(args.targets)]
        responses = [rng.normal(size=args.cells).astype(args.dtype)
                     for _ in range(args.targets)]
    elif args.mode == "adapter":
        targets = [f"target{i:05d}" for i in range(args.targets)]
        gem = pd.DataFrame(
            rng.normal(size=(args.cells, args.predictors + args.targets)).astype(args.dtype),
            columns=names + targets,
        )
        tf_dict = {
            target: names[:max(1, args.predictors - (i % max(1, args.predictors // 2)))
                          if args.heterogeneous else args.predictors]
            for i, target in enumerate(targets)
        }
        net = SimpleNamespace(
            gem=gem, gem_standerdized=gem, TFdict=tf_dict, cellstate=None,
            all_genes=np.asarray(targets), fitted_genes=[], failed_genes=[],
            stats_dict={}, coefs_dict={},
        )
    elif args.mode == "assembly":
        selected = max(1, int(0.8 * args.predictors))
        model = SimpleNamespace(
            estimators_features_=[rng.choice(args.predictors, selected, replace=False)
                                  for _ in range(args.bags)],
            estimators_=[SimpleNamespace(coef_=rng.normal(size=selected).astype(args.dtype))
                         for _ in range(args.bags)],
        )
    else:
        values = rng.normal(size=(args.bags, args.predictors)).astype(args.dtype)
        values[rng.random_sample(values.shape) < 0.2] = np.nan
        coefficients = pd.DataFrame(values, columns=names)
    prepare_seconds = time.perf_counter() - prepared
    input_peak = peak_rss_mib()

    with threadpool_limits(limits=1):
        started = time.perf_counter()
        if args.mode == "core":
            if fast is not None:
                result = fast.bagging_ridge_cpu_many(
                    matrices, responses, feature_names=[names] * args.targets,
                    n_estimators=args.bags, n_jobs=args.jobs,
                )
            else:
                from concurrent.futures import ThreadPoolExecutor
                with ThreadPoolExecutor(max_workers=args.jobs) as pool:
                    result = list(pool.map(
                        lambda pair: reference_coefficients(*pair, names),
                        zip(matrices, responses, strict=True),
                    ))
        elif args.mode == "adapter":
            if fast is not None:
                fast.fit_genes_fast(
                    net, backend="cpu", scaling=False, bagging_number=args.bags,
                    n_jobs=args.jobs, target_batch_size=args.batch_size,
                    save_coefs=args.save_coefs, verbose=False,
                )
            else:
                # Serial reference: no official Net object/dependency is assumed.
                for target in targets:
                    regulators = list(set(net.TFdict[target]).intersection(list(gem.columns)))
                    coefficients = reference_coefficients(
                        gem[regulators].values, gem[target].values, regulators
                    )
                    columns = list(set(regulators).intersection(coefficients.columns.values))
                    coefficients = coefficients[columns]
                    net.stats_dict[target] = reference_stats(coefficients)
                    net.fitted_genes.append(target)
                    if args.save_coefs:
                        net.coefs_dict[target] = coefficients
        elif args.mode == "assembly":
            if fast is not None:
                from celloraclefast import core
                assemble = getattr(core, "_coefficient_frame", reference_assembly)
            else:
                assemble = reference_assembly
            for _ in range(args.targets):
                result = assemble(model, np.asarray(names, dtype=object))
        else:
            summarize = fast.stats_from_coefficients if fast is not None else reference_stats
            for _ in range(args.targets):
                result = summarize(coefficients)
        seconds = time.perf_counter() - started
        peak = peak_rss_mib()

    if args.mode == "core":
        summarize = fast.stats_from_coefficients if fast is not None else reference_stats
        for i, coefficients in enumerate(result):
            record_frame(f"{i}/stats", summarize(coefficients))
            if i < args.check_targets:
                record_frame(f"{i}/coefficients", coefficients)
    elif args.mode == "adapter":
        for target in targets:
            record_frame(f"{target}/stats", net.stats_dict[target])
        for target in targets[:args.check_targets]:
            if args.save_coefs:
                record_frame(f"{target}/coefficients", net.coefs_dict[target])
    else:
        record_frame(args.mode, result)
    np.savez_compressed(args.artifact, **outputs)
    print(json.dumps({
        "implementation": args.worker, "mode": args.mode,
        "seconds": seconds, "prepare_seconds": prepare_seconds,
        "input_peak_rss_mib": input_peak, "peak_rss_mib": peak,
        "python": sys.version.split()[0], "numpy": np.__version__,
        "pandas": pd.__version__, "scipy": scipy.__version__,
        "sklearn": sklearn.__version__,
        "source": str(source.resolve()) if fast is not None else "sklearn + pandas + scipy reference",
    }))


def compare(left_path, right_path, dtype):
    import numpy as np

    maximum = 0.0
    tolerance = 2e-5 if dtype == "float32" else 1e-10
    with np.load(left_path) as left, np.load(right_path) as right:
        if set(left.files) != set(right.files):
            raise AssertionError("Output fields differ")
        for field in left.files:
            a, b = left[field], right[field]
            if a.dtype.kind in "US":
                np.testing.assert_array_equal(a, b)
            else:
                np.testing.assert_array_equal(np.isnan(a), np.isnan(b))
                np.testing.assert_allclose(a, b, atol=tolerance, rtol=tolerance, equal_nan=True)
                valid = np.isfinite(a) & np.isfinite(b)
                if valid.any():
                    maximum = max(maximum, float(np.max(np.abs(a[valid] - b[valid]))))
    return {"max_absolute_difference": maximum, "atol": tolerance, "rtol": tolerance}


def main():
    args = parser().parse_args()
    if args.worker:
        worker(args)
        return
    if args.jobs < 1:
        raise ValueError("Use positive --jobs: child-process RSS is not measured by this experiment.")
    for source in (args.old_src, args.new_src):
        if not (source / "celloraclefast/core.py").is_file():
            raise FileNotFoundError(f"CellOracle-Fast source missing: {source}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.update({"PYTHONHASHSEED": "0", "OMP_NUM_THREADS": "1",
                "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
                "VECLIB_MAXIMUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1"})
    runs, comparisons = [], []
    with tempfile.TemporaryDirectory(prefix="celloracle-cpu-") as directory:
        paths = {}
        for repeat in range(args.repeats):
            # Rotate order to reduce machine-temperature/order bias.
            order = ["old", "new", "sklearn"]
            order = order[repeat % 3:] + order[:repeat % 3]
            for implementation in order:
                artifact = Path(directory) / f"{repeat}-{implementation}.npz"
                command = [sys.executable, str(Path(__file__).resolve()), *sys.argv[1:],
                           "--worker", implementation, "--artifact", str(artifact)]
                completed = subprocess.run(command, env=env, check=True,
                                           capture_output=True, text=True)
                if completed.stderr:
                    sys.stderr.write(completed.stderr)
                result = json.loads(completed.stdout)
                result["repeat"] = repeat
                runs.append(result)
                paths[implementation] = artifact
                print(json.dumps(result), flush=True)
            comparisons.append({
                "repeat": repeat,
                "old_vs_new": compare(paths["old"], paths["new"], args.dtype),
                "sklearn_vs_new": compare(paths["sklearn"], paths["new"], args.dtype),
            })
    report = {"configuration": {key: str(value) if isinstance(value, Path) else value
                                for key, value in vars(args).items()
                                if key not in {"worker", "artifact"}},
              "runs": runs, "comparisons": comparisons,
              "median_seconds": {
                  name: statistics.median(row["seconds"] for row in runs
                                          if row["implementation"] == name)
                  for name in ["old", "new", "sklearn"]
              }}
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"report": str(args.output), "median_seconds": report["median_seconds"]}))


if __name__ == "__main__":
    main()
