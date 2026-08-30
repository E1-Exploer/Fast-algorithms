"""Benchmarks for prior restore and structured manifold alignment."""

from __future__ import annotations

import csv
import time
from pathlib import Path

import numpy as np

from sctenifoldfast import (
    apply_prior_soft_constraint,
    joint_laplacian_dense,
    manifold_alignment,
    pcnet,
)

OUT = Path(__file__).resolve().parent / "results"
OUT.mkdir(parents=True, exist_ok=True)


def _network_pair(n: int, seed: int, symmetric: bool) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    names = np.array([f"g{i}" for i in range(n)], dtype=object)
    x = rng.normal(scale=0.1, size=(n, n))
    y = x + rng.normal(scale=0.03, size=(n, n))
    if symmetric:
        x = 0.5 * (x + x.T)
        y = 0.5 * (y + y.T)
    np.fill_diagonal(x, 0.0)
    np.fill_diagonal(y, 0.0)
    return x, y, names


def main() -> None:
    rows = []
    counts = np.random.default_rng(0).poisson(2.0, size=(40, 25)).astype(np.float64) + 0.2
    names = np.array([f"g{i}" for i in range(40)])
    edges = np.array([[f"g{i}", f"g{(i + 3) % 40}"] for i in range(12)])
    t0 = time.perf_counter()
    net_q, _ = pcnet(counts, n_comp=3, q=0.8, backend="secular", gene_names=names)
    t_q = time.perf_counter() - t0
    t0 = time.perf_counter()
    net_p, _ = pcnet(
        counts,
        n_comp=3,
        q=0.8,
        backend="secular",
        gene_names=names,
        prior_network=edges,
    )
    t_p = time.perf_counter() - t0
    rows.append(
        {
            "task": "pcnet_prior",
            "n": 40,
            "backend": "secular",
            "seconds": t_p,
            "ref_seconds": t_q,
            "speedup": t_q / t_p if t_p else float("nan"),
            "max_abs": float(np.max(np.abs(net_p - net_q))),
            "note": "prior vs no-prior wall; difference is intended",
        }
    )

    for n, d, symmetric in (
        (40, 8, True),
        (80, 10, True),
        (120, 12, True),
        (80, 8, False),
    ):
        x, y, names = _network_pair(n, seed=n, symmetric=symmetric)
        t0 = time.perf_counter()
        laplacian, _ = joint_laplacian_dense(x, y)
        _ = np.linalg.eig(laplacian) if not symmetric else np.linalg.eigh(laplacian)
        t_dense_raw = time.perf_counter() - t0
        t0 = time.perf_counter()
        dense, info_d = manifold_alignment(
            x, y, d=d, x_genes=names, y_genes=names, backend="dense"
        )
        t_dense = time.perf_counter() - t0
        t0 = time.perf_counter()
        structured, info_s = manifold_alignment(
            x, y, d=d, x_genes=names, y_genes=names, backend="structured"
        )
        t_struct = time.perf_counter() - t0
        eval_err = float(
            np.max(np.abs(np.sort(info_d["eigenvalues"]) - np.sort(info_s["eigenvalues"])))
        )
        rows.append(
            {
                "task": "manifold",
                "n": n,
                "backend": f"structured_sym={symmetric}",
                "seconds": t_struct,
                "ref_seconds": t_dense,
                "speedup": t_dense / t_struct if t_struct else float("nan"),
                "max_abs": eval_err,
                "note": f"dense_raw={t_dense_raw:.4f}; d={d}; bytes_W={laplacian.nbytes}",
            }
        )
        del laplacian

    path = OUT / "downstream_bench.csv"
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(path)
    for row in rows:
        print(row)


if __name__ == "__main__":
    main()
