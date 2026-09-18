"""Derive one fixed shared-plan stump input from the existing GSE131907 slice."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np


def prepare(source: Path, slice_path: Path, output_dir: Path) -> Path:
    """Keep all cells/targets and the first 256 ranked genes as predictors."""
    meta = json.loads(slice_path.with_suffix(".json").read_text())
    with np.load(slice_path, allow_pickle=False) as saved:
        expression = saved["expression"]
        names = saved["gene_names"]
        gene_indices = saved["gene_indices"]
        cell_indices = saved["cell_indices"]
        barcodes = saved["cell_barcodes"]
    if expression.shape != (len(names), 800) or len(names) not in (2000, 10000):
        raise ValueError("Expected an existing 2000/10000 genes by 800 cells slice")
    if meta["seed"] != 21 or meta["bytes"] != 642624916:
        raise ValueError("The input must be the established seed-21 GSE131907 slice")
    output_dir.mkdir(parents=True, exist_ok=True)
    destination = output_dir / f"gse131907_seed21_g{len(names)}_c800_stumps.npz"
    x = np.ascontiguousarray(expression[:256].T)
    y = np.ascontiguousarray(expression.T)
    forbid = np.full(len(names), -1, dtype=np.int64)
    forbid[:256] = np.arange(256)
    if destination.exists():
        # Reuse the saved plan; do not draw another plan per arm or rerun.
        with np.load(destination, allow_pickle=False) as saved:
            for key, value in dict(x=x, y=y, target_names=names,
                    predictor_names=names[:256], cell_indices=cell_indices,
                    gene_indices=gene_indices, forbid=forbid).items():
                np.testing.assert_array_equal(saved[key], value)
        settings = json.loads(destination.with_suffix(".json").read_text())
        if (settings["plan_seed"], settings["n_estimators"], settings["n_predictors"]) != (666, 100, 256):
            raise ValueError("Existing plan settings differ from this fixed protocol")
        return destination
    sys.path.insert(0, str(source / "src"))
    from arboretofast import make_stump_plan

    plan = make_stump_plan(x, n_estimators=100, max_features="sqrt", seed=666)
    np.savez_compressed(destination, x=x, y=y, features=plan.features,
        thresholds=plan.thresholds, forbid=forbid, target_names=names,
        predictor_names=names[:256], gene_indices=gene_indices,
        predictor_gene_indices=gene_indices[:256], cell_indices=cell_indices,
        cell_barcodes=barcodes)
    settings = dict(
        data_path=meta["data_path"], bytes=meta["bytes"], seed=21,
        slice_path=str(slice_path.resolve()),
        slice_rds_path=str(slice_path.with_suffix(".rds").resolve()),
        derived_input_path=str(destination.resolve()),
        orientation="genes_by_cells", kernel_orientation="cells_by_genes",
        n_genes=len(names), n_cells=800, n_targets=len(names), n_predictors=256,
        n_estimators=100, max_features="sqrt", mtry=16, plan_seed=666,
        plan_source=str(source.resolve()),
        normalization=meta["normalization"], gene_selection=meta["gene_selection"],
        predictor_selection="first 256 genes in the saved descending raw-UMI-mean ranking",
        predictor_scope="candidate variables only; no transcription-factor biological prior",
        forbid="target rows 0..255 forbid their own predictor column; remaining targets use -1",
        estimator_scope="depth-1 ExtraTrees-style stumps conditional on the saved shared StumpPlan; not GENIE3/GRNBoost2",
        sampling="reuse every saved cell and target; no new cell or gene sampling",
    )
    destination.with_suffix(".json").write_text(json.dumps(settings, indent=2) + "\n")
    return destination


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--slice", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    arguments = parser.parse_args()
    print(prepare(arguments.source, arguments.slice, arguments.output_dir))
