"""Reuse an existing fixed expression slice: AddModuleScore -> Geary inputs.

Does not sample cells/genes. PCA/exact KNN is a declared common graph for a
kernel comparison, not a reproduction of VISION's default neighbor search.
"""

import argparse
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
import sklearn
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors

PACKAGE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PACKAGE / "src"))
sys.path.insert(0, str(PACKAGE.parent / "AddModuleScore-Fast" / "src"))
from addmodulescorefast import add_module_score
from visionfast import weights_from_distances


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--slice", required=True, type=Path)
    parser.add_argument("--gmt", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    started = perf_counter()
    with np.load(args.slice, allow_pickle=False) as data:
        expression = np.asarray(data["expression"], dtype=np.float64).T
        genes = data["gene_names"].astype(str)
        barcodes = data["cell_barcodes"].astype(str)
        source_indices = {key: data[key] for key in ("gene_indices", "cell_indices") if key in data}
    if expression.shape != (len(barcodes), len(genes)):
        raise ValueError("expression must be genes × cells with matching names")
    lookup = {name: i for i, name in enumerate(genes)}
    names, features = [], []
    for line in args.gmt.read_text().splitlines():
        fields = line.split("\t")
        members = np.array(sorted({lookup[g] for g in fields[2:] if g in lookup}), dtype=np.int64)
        if len(members) >= 2:
            names.append(fields[0])
            features.append(members)
    # 2000 genes / 24 bins has about 83 genes/bin, so ctrl=100 cannot be drawn
    # without replacement. Use an explicit shared ctrl=50 protocol for this demo.
    scores = add_module_score(expression, features, nbin=24, ctrl=50, seed=1)
    coordinates = PCA(n_components=20, svd_solver="randomized", random_state=21).fit_transform(expression)
    neighbors = NearestNeighbors(n_neighbors=28, algorithm="brute", metric="euclidean", n_jobs=1)
    neighbors.fit(coordinates)
    # No query X: sklearn excludes the point itself from its own neighbors.
    distances, indices = neighbors.kneighbors()
    weights = weights_from_distances(distances)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        args.output, scores=scores, indices=indices, weights=weights,
        cell_barcodes=barcodes, gene_names=genes, gene_set_names=np.array(names),
        gene_set_sizes=np.array([len(x) for x in features]),
        gene_set_member_indices=np.concatenate(features),
        gene_set_member_offsets=np.r_[0, np.cumsum([len(x) for x in features])],
        pca_coordinates=coordinates, neighbor_distances=distances, **source_indices,
    )
    source_json = args.slice.with_suffix(".json")
    meta = {
        "dataset": "GSE131907 fixed existing seed-21 slice; no resampling",
        "source_npz": str(args.slice.resolve()),
        "source_metadata": json.loads(source_json.read_text()) if source_json.exists() else None,
        "gmt": str(args.gmt.resolve()),
        "cells": expression.shape[0], "genes": expression.shape[1], "signatures": len(names),
        "scores": {"method": "existing AddModuleScore-Fast", "nbin": 24, "ctrl": 50, "seed": 1,
                   "note": "NumPy control sampling is not Seurat R RNG; both Geary arms reuse the exact scores"},
        "graph": {"pca_components": 20, "pca_solver": "randomized", "pca_seed": 21,
                  "input": "existing normalized expression, no additional per-gene scaling; PCA centers genes",
                  "neighbors": 28, "search": "sklearn exact brute Euclidean, excluding self",
                  "weights": "VISION distance transform exp(-d^2/max(row_distances)^2), row normalized",
                  "note": "common state-space graph; not VISION default neighbor search and not physical tissue neighbors"},
        "versions": {"numpy": np.__version__, "sklearn": sklearn.__version__},
        "prepare_seconds_including_io": perf_counter() - started,
        "output": str(args.output.resolve()),
    }
    args.output.with_suffix(".json").write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps({key: meta[key] for key in ("cells", "genes", "signatures", "prepare_seconds_including_io", "output")}, indent=2))


if __name__ == "__main__":
    main()
