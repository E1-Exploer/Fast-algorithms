"""Prepare both fixed CellChat slices and one shared Louvain partition."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import numpy as np
import networkx as nx
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--slice-dir", required=True)
    p.add_argument("--db-json", required=True)
    args = p.parse_args()
    directory = Path(args.slice_dir)
    source = np.load(directory / "gse131907_seed21_allgenes_c800.npz")
    counts = source["counts"]
    genes = source["gene_names"]
    library = counts.sum(axis=0, dtype=np.float64)
    if np.any(library == 0):
        raise ValueError("Empty cell in the prescribed random sample")
    # One deterministic ranking; the 2,000-gene case is nested in 10,000 genes.
    ranking = np.argsort(-counts.mean(axis=1), kind="stable")
    normalized = np.log1p(counts.astype(np.float64) * (1e4 / library)[None, :])
    # Build clustering once from the real 800-cell / 2,000-gene expression.
    x = normalized[ranking[:2000]].T.copy()
    x -= x.mean(axis=0)
    stdev = x.std(axis=0, ddof=1)
    x /= np.where(stdev == 0, 1, stdev)
    np.clip(x, -10, 10, out=x)
    pc = PCA(n_components=30, svd_solver="full").fit_transform(x)
    indices = NearestNeighbors(n_neighbors=16, algorithm="brute").fit(pc).kneighbors(return_distance=False)
    graph = nx.Graph()
    graph.add_nodes_from(range(counts.shape[1]))
    for cell, adjacent in enumerate(indices):
        # Query without X excludes self; explicitly keep 15 nearest neighbors.
        graph.add_edges_from((cell, int(other)) for other in adjacent[:15] if cell != other)
    communities = nx.community.louvain_communities(graph, seed=21, resolution=1.0)
    communities = sorted(communities, key=min)
    labels = np.empty(counts.shape[1], dtype="U8")
    for i, members in enumerate(communities):
        labels[list(members)] = f"C{i:02d}"
    cluster_levels = np.unique(labels)
    db = json.loads(Path(args.db_json).read_text())
    def resolvable(name, present):
        if name in present:
            return True
        components = db["complex_subunits"].get(name, [])
        return bool(components) and all(g in present for g in components)
    meta = json.loads((directory / "gse131907_meta.json").read_text())
    meta["clustering"] = dict(method="networkx.louvain_communities", seed=21,
        networkx_version=nx.__version__, genes=2000, gene_selection="highest raw UMI mean in selected 800 cells; stable original-order ties",
        preprocessing="log1p(counts / all-gene library size * 10000); per-gene sample-SD scaling; clip [-10,10]",
        pca_components=30, pca_solver="full", knn=15, graph="unweighted undirected union of 15NN edges",
        resolution=1.0, cluster_levels=cluster_levels.tolist(),
        cluster_sizes={str(k): int((labels == k).sum()) for k in cluster_levels})
    meta["normalization"] = "log1p(counts / all-gene library size * 10000), then divide each full slice by its maximum before any necessary-gene filtering"
    meta["algorithm_seed"] = 1
    meta["n_boot"] = 100
    meta["slices"] = []
    for n_genes in (2000, 10000):
        selected = ranking[:n_genes]
        names = genes[selected]
        present = set(names)
        pairs = [r for r in db["interactions"] if resolvable(r["ligand"], present) and resolvable(r["receptor"], present)]
        expression = normalized[selected].copy()
        scale = float(expression.max())
        expression /= scale
        stem = directory / f"gse131907_seed21_g{n_genes}_c800"
        if stem.with_suffix(".npz").exists():
            raise FileExistsError(f"Reuse existing slice instead of regenerating: {stem}")
        params = dict(meta, n_genes=n_genes, n_cells=800, n_lr=len(pairs),
            gene_selection="highest raw UMI mean on selected cells (stable original-order ties)",
            data_max_before_scaling=scale, lr_selection="CellChatDB.human ligand/receptor membership including all complex subunits; DB order retained; cofactors intersect available genes",
            interactions=pairs, complex_subunits=db["complex_subunits"], cofactor_genes=db["cofactor_genes"])
        np.savez_compressed(stem.with_suffix(".npz"), expression=expression, counts=counts[selected],
            gene_names=names, cell_barcodes=source["cell_barcodes"], labels=labels,
            cluster_levels=cluster_levels, gene_indices=selected, cell_indices=source["cell_indices"],
            library_sizes=library)
        # Shared exact doubles for the corresponding RDS, no decimal conversion.
        expression.T.tofile(str(stem) + ".expression.f64")
        counts[selected].T.astype("<i4").tofile(str(stem) + ".counts.i32")
        params.update(gene_names=names.tolist(), cell_barcodes=source["cell_barcodes"].tolist(),
            labels=labels.tolist(), cluster_levels=cluster_levels.tolist(),
            cell_indices=source["cell_indices"].tolist(), gene_indices=selected.tolist(),
            library_sizes=library.tolist())
        stem.with_suffix(".json").write_text(json.dumps(params, ensure_ascii=False, indent=2))
        meta["slices"].append(dict(n_genes=n_genes, n_cells=800, n_lr=len(pairs), path=str(stem)))
        print(f"prepared {stem}: {n_genes} genes, {len(pairs)} LR, {len(cluster_levels)} clusters", flush=True)
    (directory / "gse131907_meta.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
