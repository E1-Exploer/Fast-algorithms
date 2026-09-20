"""One fixed cell/gene object -> program/TF scores -> one shared state graph.

This is an executable composition of selected kernels, not full VAM, VIPER, or
VISION. It never resamples cells, writes expression copies, or downloads data.
"""

import argparse
import csv
import json
import os
from pathlib import Path
import platform
import sys
from time import perf_counter

THREAD_ENV = ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
              "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")
for key in THREAD_ENV:
    os.environ.setdefault(key, "1")

import numpy as np
import scipy
import sklearn
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors


def read_hallmark(path, gene_lookup):
    names, members = [], []
    for line in path.read_text().splitlines():
        fields = line.split("\t")
        matched = np.array(sorted({gene_lookup[g] for g in fields[2:] if g in gene_lookup}),
                           dtype=np.int64)
        if matched.size >= 2:
            names.append(fields[0])
            members.append(matched)
    if not members:
        raise ValueError("no Hallmark sets with at least two matched genes")
    return np.array(names), members


def read_network(path, regulon_type):
    groups = {}
    confidence_counts = {level: 0 for level in "ABC"}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            level = row["confidence"]
            if level not in confidence_counts:
                continue
            confidence_counts[level] += 1
            groups.setdefault(row["tf"], []).append((row["target"], float(row["mor"])))
    # Confidence selects the network; it is not converted into made-up weights.
    regulons = {
        name: regulon_type([r[0] for r in rows], [r[1] for r in rows], np.ones(len(rows)))
        for name, rows in sorted(groups.items())
    }
    return regulons, confidence_counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("slice", "gmt", "network", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--fast-root", type=Path, default=Path(__file__).resolve().parents[3])
    args = parser.parse_args()
    for package in ("AddModuleScore-Fast", "VAM-Fast", "VIPER-Fast", "VISION-Fast"):
        sys.path.insert(0, str(args.fast_root / package / "src"))
    from addmodulescorefast import add_module_score
    from vamfast import vam_distance
    from viperfast import AreaPlan, Regulon
    from visionfast import GearyGraph, weights_from_distances

    timers = {}
    started = stage = perf_counter()
    with np.load(args.slice, allow_pickle=False) as saved:
        expression = np.asarray(saved["expression"], dtype=np.float64)  # genes × cells
        genes = saved["gene_names"].astype(str)
        barcodes = saved["cell_barcodes"].astype(str)
        identities = {key: saved[key] for key in ("cell_indices", "gene_indices") if key in saved}
    if expression.shape != (genes.size, barcodes.size):
        raise ValueError("expression must be genes × cells matching gene_names and cell_barcodes")
    cells_by_genes = expression.T  # Shared view, no second expression matrix.
    gene_lookup = {gene: i for i, gene in enumerate(genes)}
    hallmark_names, gene_sets = read_hallmark(args.gmt, gene_lookup)
    regulons, confidence_counts = read_network(args.network, Regulon)
    timers["read_inputs_and_map_sets_seconds"] = perf_counter() - stage

    stage = perf_counter()
    ams = add_module_score(cells_by_genes, gene_sets, nbin=24, ctrl=50, seed=1)
    timers["addmodulescore_seconds"] = perf_counter() - stage
    stage = perf_counter()
    vam = vam_distance(cells_by_genes, gene_sets, center=False, block_size=256)
    timers["vam_distance_seconds"] = perf_counter() - stage
    stage = perf_counter()
    plan = AreaPlan(genes, regulons, minsize=20)
    timers["viper_network_prepare_seconds"] = perf_counter() - stage
    stage = perf_counter()
    viper = plan.score(expression, method="auto", block_size=64)
    timers["viper_area_seconds"] = perf_counter() - stage

    stage = perf_counter()
    coordinates = PCA(n_components=20, svd_solver="randomized", random_state=21).fit_transform(cells_by_genes)
    neighbors = NearestNeighbors(n_neighbors=28, algorithm="brute", metric="euclidean", n_jobs=1)
    distances, indices = neighbors.fit(coordinates).kneighbors()  # exclude self
    weights = weights_from_distances(distances)
    graph = GearyGraph.from_neighbors(indices, weights)
    timers["pca_knn_and_graph_prepare_seconds"] = perf_counter() - stage

    stage = perf_counter()
    # Different score meanings share a cell axis and graph, not a numerical unit.
    # Geary uses ranks separately for each column. VIPER ES and NES have identical
    # ranks within a regulator; use NES once, while saving both for inspection.
    blocks = (ams, vam, viper.nes.T)
    methods = ("AddModuleScore", "VAM-distance", "VIPER-NES")
    base_names = (hallmark_names, hallmark_names, np.array(viper.names))
    combined = np.concatenate(blocks, axis=1)
    score_names = np.array([f"{method}:{name}" for method, names in zip(methods, base_names)
                            for name in names])
    score_methods = np.array([method for method, block in zip(methods, blocks)
                              for _ in range(block.shape[1])])
    method_offsets = np.r_[0, np.cumsum([block.shape[1] for block in blocks])]
    consistency = graph.consistency(combined, rank_scores=True, block_size=64)
    timers["combine_rank_and_consistency_seconds"] = perf_counter() - stage
    del combined

    stage = perf_counter()
    args.output.mkdir(parents=True, exist_ok=True)
    result_path = args.output / "results.npz"
    np.savez_compressed(
        result_path,
        gene_names=genes, cell_barcodes=barcodes, **identities,
        hallmark_names=hallmark_names,
        hallmark_member_indices=np.concatenate(gene_sets),
        hallmark_member_offsets=np.r_[0, np.cumsum([len(x) for x in gene_sets])],
        viper_names=np.array(viper.names),
        addmodulescore_scores=ams, vam_distances=vam,
        viper_es=viper.es.T, viper_nes=viper.nes.T,
        score_names=score_names, score_methods=score_methods,
        method_names=np.array(methods), method_offsets=method_offsets,
        consistency=consistency,
        pca_coordinates=coordinates, neighbor_indices=indices,
        neighbor_weights=weights, neighbor_distances=distances,
    )
    with (args.output / "consistency.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["score_name", "method", "consistency_1_minus_C"])
        writer.writerows(zip(score_names, score_methods, consistency))
    timers["write_results_seconds"] = perf_counter() - stage
    timers["workflow_seconds_excluding_imports"] = perf_counter() - started

    source_json = args.slice.with_suffix(".json")
    source_meta = json.loads(source_json.read_text()) if source_json.exists() else {}
    manifest = {
        "scope": "Shared-object demonstration of selected kernels, not complete VAM/VIPER/VISION packages",
        "input": {
            "slice": str(args.slice.resolve()), "gmt": str(args.gmt.resolve()),
            "network": str(args.network.resolve()),
            "source_metadata_file": str(source_json.resolve()) if source_json.exists() else None,
            "normalization": source_meta.get("normalization"),
            "source_rds": source_meta.get("data_path"),
            "cells": int(barcodes.size), "genes": int(genes.size),
            "selection": "all rows and columns of existing slice; no resampling, filtering by lineage, or spatial interpretation",
            "gene_matching": "exact source gene names; Hallmark intersection computed once and reused",
        },
        "stages": {
            "AddModuleScore": {"nbin": 24, "ctrl": 50, "seed": 1,
                               "note": "NumPy control sampling; not Seurat R RNG identity"},
            "VAM": {"output": "squared diagonal distances", "center": False,
                    "variance": "sample variance, n-1", "tech_var_prop": None,
                    "note": "constant/zero-mean genes omitted internally; no gamma/null calibration or p-values"},
            "VIPER": {"kernel": "aREA", "requested_method": "auto", "actual_method": viper.method,
                      "minsize": 20, "confidence": ["A", "B", "C"], "likelihood": 1.0,
                      "network_edges_by_confidence": confidence_counts,
                      "retained_regulators": len(viper.names), "matched_target_union": len(plan.targets),
                      "note": "direct aREA on saved expression; no full VIPER signature/null/pleiotropy workflow"},
            "graph": {"pca_components": 20, "pca_solver": "randomized", "pca_seed": 21,
                      "preprocessing": "saved normalized expression; PCA centers genes, no additional gene scaling",
                      "neighbors": 28, "search": "exact Euclidean, excludes self",
                      "weights": "VISION exp(-d^2/row_max(d)^2), row normalized",
                      "note": "one shared state graph; not VISION's default search or physical tissue neighbors"},
            "VISION": {"statistic": "1 - Geary C of per-column average ranks", "block_size": 64,
                       "columns": int(score_names.size), "ranking_axis": "cells within each score",
                       "note": "different biological meanings; no combined activity score, null signatures, or p-values"},
        },
        "shared_identity": {
            "cell_axis": "every score matrix row, PCA row and graph node follows cell_barcodes/cell_indices",
            "gene_axis": "all methods start from gene_names/gene_indices; per-method eligibility is documented",
            "expression_saved_again": False,
        },
        "output": {"results": str(result_path.resolve()),
                   "score_orientation": "cells × method scores", "consistency_orientation": "score_names order",
                   "method_offsets": method_offsets.tolist(),
                   "hallmark_sets": int(hallmark_names.size)},
        "timers": timers,
        "timing_limit": "one demonstration run, stage wall times including stated work; no baseline, no system speedup claim",
        "environment": {"python": platform.python_version(), "numpy": np.__version__,
                        "scipy": scipy.__version__, "sklearn": sklearn.__version__,
                        "threads": {key: os.environ[key] for key in THREAD_ENV}},
    }
    (args.output / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps({"output": str(args.output.resolve()), "cells": int(barcodes.size),
                      "genes": int(genes.size), "hallmark_sets": int(hallmark_names.size),
                      "regulators": len(viper.names), "consistency_columns": int(score_names.size),
                      "timers": timers}, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
