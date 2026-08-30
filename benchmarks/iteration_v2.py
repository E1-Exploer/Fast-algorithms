"""Frozen-v1 versus shared-order single-cell NicheNet benchmark."""

from __future__ import annotations

import argparse
import statistics
import time

import numpy as np

from nichenetfast.activity import (
    _aupr_cols,
    _aupr_cols_fast_noties,
    _rankdata_average,
    score_cells,
)


def score_cells_v1(x: np.ndarray, y_cells: np.ndarray) -> dict:
    """Frozen 0.1.0 CPU path, including one ligand sort per cell."""
    ranks = _rankdata_average(x)
    n = x.shape[0]
    n_pos = y_cells.sum(axis=1, keepdims=True)
    n_neg = n - n_pos
    sum_pos = y_cells @ ranks
    with np.errstate(divide="ignore", invalid="ignore"):
        auroc = (sum_pos - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
    yc = y_cells - y_cells.mean(axis=1, keepdims=True)
    xc = x - x.mean(axis=0, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        pearson = (yc @ xc) / (
            np.sqrt((yc * yc).sum(axis=1, keepdims=True))
            * np.sqrt((xc * xc).sum(axis=0, keepdims=True))
        )
    aupr = np.empty((y_cells.shape[0], x.shape[1]))
    for i in range(y_cells.shape[0]):
        aupr[i] = _aupr_cols_fast_noties(x, y_cells[i])
    return {"auroc": auroc, "aupr": aupr, "pearson": pearson}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--genes", type=int, default=4000)
    parser.add_argument("--ligands", type=int, default=200)
    parser.add_argument("--cells", type=int, default=200)
    parser.add_argument("--runs", type=int, default=3)
    args = parser.parse_args()
    rng = np.random.default_rng(21)
    x = rng.random((args.genes, args.ligands))
    y = (rng.random((args.cells, args.genes)) < 0.025).astype(np.float64)

    outputs = {}
    for name, function in (("v1", score_cells_v1), ("v2", score_cells)):
        timings = []
        function(x, y)
        for _ in range(args.runs):
            start = time.perf_counter()
            outputs[name] = function(x, y)
            timings.append(time.perf_counter() - start)
        print(f"{name}: runs={timings}; median={statistics.median(timings):.9f}s")
    for metric in outputs["v1"]:
        error = np.nanmax(np.abs(outputs["v1"][metric] - outputs["v2"][metric]))
        print(f"no_tie_{metric}_max_abs={error:.17g}")

    tied_x = np.round(x[:300, :12], 1)
    tied_y = y[:8, :300]
    tied = score_cells(tied_x, tied_y)["aupr"]
    reference = np.vstack([_aupr_cols(tied_x, row) for row in tied_y])
    print(f"tie_collapsed_aupr_max_abs={np.max(np.abs(tied - reference)):.17g}")


if __name__ == "__main__":
    main()
