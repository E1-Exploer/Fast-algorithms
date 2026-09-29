"""Time batched compose vs an equivalent pair loop."""

from __future__ import annotations

import os
import time

_n = str(os.cpu_count() or 1)
for _k in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[_k] = _n

import numpy as np

from cellchatfast import compose_prob, expr_lr, hill, spatial_kernel


def loop_compose(lig, rec, ago, ant, pop, spatial, kh=0.5, n=1.0):
    n_lr, n_c = lig.shape
    out = np.empty((n_lr, n_c, n_c), dtype=np.float64)
    pop_outer = np.outer(pop, pop)
    for i in range(n_lr):
        p1 = hill(np.outer(lig[i], rec[i]), kh=kh, n=n)
        p2 = np.outer(ago[i], ago[i])
        p3 = np.outer(ant[i], ant[i])
        out[i] = p1 * p2 * p3 * pop_outer * spatial
    return out


def main() -> None:
    rng = np.random.default_rng(21)
    cases = [(40, 6), (80, 8), (200, 10)]
    print("n_lr n_c  batched_s  loop_s  speedup  max_abs")
    for n_lr, n_c in cases:
        lig = rng.random((n_lr, n_c)) + 0.05
        rec = rng.random((n_lr, n_c)) + 0.05
        ago = rng.random((n_lr, n_c)) + 0.2
        ant = rng.random((n_lr, n_c)) + 0.2
        pop = rng.random(n_c)
        pop = pop / pop.sum()
        d = rng.random((n_c, n_c)) * 400 + 200
        d = 0.5 * (d + d.T)
        np.fill_diagonal(d, 0.0)
        spatial = spatial_kernel(d, scale_distance=0.01)
        compose_prob(lig[:2], rec[:2], spatial=spatial, agonist=ago[:2], antagonist=ant[:2], population=pop)
        t0 = time.perf_counter()
        batched = compose_prob(lig, rec, spatial=spatial, agonist=ago, antagonist=ant, population=pop)
        tb = time.perf_counter() - t0
        t0 = time.perf_counter()
        looped = loop_compose(lig, rec, ago, ant, pop, spatial)
        tl = time.perf_counter() - t0
        err = float(np.max(np.abs(batched - looped)))
        print(f"{n_lr:4d} {n_c:3d}  {tb:8.4f}  {tl:6.4f}  {tl/tb:6.1f}x  {err:.3e}")

    genes = np.array([f"G{i}" for i in range(30)])
    data = rng.random((30, 8)) + 0.05
    subunits = {f"CX{i}": [f"G{2*i}", f"G{2*i+1}"] for i in range(10)}
    names = [f"G{i}" for i in range(10)] + [f"CX{i}" for i in range(10)]
    t0 = time.perf_counter()
    for _ in range(50):
        expr_lr(data, genes, names, subunits)
    print(f"expr_lr 20 names x 50 reps: {time.perf_counter()-t0:.4f}s")


if __name__ == "__main__":
    main()
