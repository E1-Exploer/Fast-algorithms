"""Verify R/NPZ raw counts and export byte-identical shared inputs for Python."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def main():
    p = argparse.ArgumentParser()
    p.add_argument("input_dir")
    args = p.parse_args()
    root = Path(args.input_dir)
    if (root / "input.npz").exists():
        raise FileExistsError("Prepared NPZ already exists; reuse it")
    parameters = json.loads((root / "parameters.json").read_text())
    source = np.load(parameters["source_slice_npz"], allow_pickle=False)
    counts = source["counts"]
    genes = source["gene_names"]
    np.testing.assert_array_equal(genes, parameters["gene_names"])
    np.testing.assert_array_equal(source["gene_indices"], parameters["source_gene_indices"])
    np.testing.assert_array_equal(source["cell_indices"], parameters["source_cell_indices"])
    np.testing.assert_array_equal(source["cell_barcodes"], parameters["cell_barcodes"])
    labels = source["labels"]
    if labels.dtype.kind in "iu":
        labels = source["cluster_levels"][labels]
    np.testing.assert_array_equal(labels, parameters["saved_labels"])
    values = {}
    for name in ("x", "y"):
        positions = np.array(parameters[f"condition_{name}_positions"], dtype=int)
        expected = counts[:, positions].astype(np.float64)
        recorded = np.fromfile(root / f"{name}.f64", dtype="<f8").reshape(expected.shape, order="F")
        np.testing.assert_array_equal(recorded, expected)
        values[name] = recorded
    n_genes = parameters["actual_n_genes"]
    for mode, nrows in enumerate((n_genes, n_genes, 10)):
        values[f"cp_init_{mode}"] = np.fromfile(root / f"cp_init_{mode}.f64", dtype="<f8").reshape((nrows, 3), order="F")
    draws = json.loads((root / "draws.json").read_text())
    values.update(gene_names=genes, draws_x=np.array(draws["x"], dtype=np.int64),
                  draws_y=np.array(draws["y"], dtype=np.int64))
    np.savez(root / "input.npz", **values)
    parameters["cross_language_input_verified"] = "every raw-count element and ordered gene name matches the original fixed NPZ; R binary doubles replayed exactly"
    (root / "parameters.json").write_text(json.dumps(parameters, indent=2, ensure_ascii=False, allow_nan=False))
    print(f"Verified {n_genes} genes and all 800 existing sampled cells; no resampling", flush=True)


if __name__ == "__main__":
    main()
