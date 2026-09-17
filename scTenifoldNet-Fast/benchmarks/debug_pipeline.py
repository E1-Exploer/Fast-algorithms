import os
import time

os.environ.setdefault("OMP_NUM_THREADS", str(os.cpu_count() or 1))

import numpy as np

from sctenifoldfast import (
    d_regulation,
    make_networks,
    manifold_alignment,
    tensor_decomposition_fast,
)

rng = np.random.default_rng(21)
g, c = 40, 100
x = rng.poisson(2.2, size=(g, c)).astype(np.float64) + 0.25
y = np.clip(x * (1 + 0.1 * rng.normal(size=x.shape)), 0.05, None)
names = np.array([f"g{i}" for i in range(g)])


def step(label, fn):
    print(label, flush=True)
    t0 = time.perf_counter()
    out = fn()
    print(" ", time.perf_counter() - t0, flush=True)
    return out


nx = step("X nets", lambda: make_networks(x, names, n_net=10, n_cells=500, q=0.95))
ny = step("Y nets", lambda: make_networks(y, names, n_net=10, n_cells=500, q=0.95))
tx = step("CP X", lambda: tensor_decomposition_fast(nx, rank=3, max_iter=1000, seed=1))
ty = step("CP Y", lambda: tensor_decomposition_fast(ny, rank=3, max_iter=1000, seed=1))
tx = 0.5 * (tx + tx.T)
ty = 0.5 * (ty + ty.T)
coords, info = step(
    "manifold",
    lambda: manifold_alignment(tx, ty, d=30, x_genes=names, y_genes=names),
)
print(" backend", info["backend"], coords.shape, flush=True)
step("dreg", lambda: d_regulation(coords, row_names=info["row_names"]))
print("ok", flush=True)
