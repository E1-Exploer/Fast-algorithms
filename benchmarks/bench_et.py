"""Time batched stump importances vs a sklearn ExtraTrees loop."""

from __future__ import annotations

import time

import numpy as np
from sklearn.ensemble import ExtraTreesRegressor

from arboretofast import extra_trees_stump_importance


def sklearn_loop(x, y, n_estimators, seed):
    out = np.empty((y.shape[1], x.shape[1]), dtype=np.float64)
    for j in range(y.shape[1]):
        et = ExtraTreesRegressor(
            n_estimators=n_estimators,
            max_depth=1,
            max_features="sqrt",
            bootstrap=False,
            random_state=seed,
            n_jobs=1,
        )
        et.fit(x, y[:, j])
        out[j] = et.feature_importances_
    return out


def main() -> None:
    rng = np.random.default_rng(21)
    cases = [(80, 15, 20, 40), (200, 25, 60, 80), (400, 40, 120, 80)]
    print("n p T n_est  batched_s  sklearn_s  speedup")
    for n, p, t, n_est in cases:
        x = rng.normal(size=(n, p))
        y = rng.normal(size=(n, t)) + x[:, :1]
        extra_trees_stump_importance(x, y[:, :2], n_estimators=8, seed=1)
        t0 = time.perf_counter()
        extra_trees_stump_importance(x, y, n_estimators=n_est, seed=1)
        tb = time.perf_counter() - t0
        t0 = time.perf_counter()
        sklearn_loop(x, y, n_est, 1)
        ts = time.perf_counter() - t0
        print(f"{n:3d} {p:2d} {t:3d} {n_est:4d}  {tb:8.4f}  {ts:8.4f}  {ts/tb:6.1f}x")


if __name__ == "__main__":
    main()
