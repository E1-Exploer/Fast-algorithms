"""Match author-provided NicheNet priors to the unchanged 800-cell slice.

Download the two RDS resources listed in prepare_priors.R into --resources.
No random ligand prior or synthetic expression is substituted.
"""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--slice", type=Path, required=True)
    p.add_argument("--resources", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--rscript", required=True)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with np.load(args.slice) as saved:
        expression = saved["expression"]
        genes = saved["gene_names"].astype(str)
        cells = saved["cell_barcodes"].astype(str)
        assert expression.shape == (len(genes), 800) and len(cells) == 800
        cpm = saved["counts"].astype(float) / saved["library_sizes"][None, :] * 1e6
        for name, values in (("genes", genes), ("cells", cells)):
            (args.output / f"{name}.txt").write_text("\n".join(values) + "\n")
        cpm.T.astype("<f8").tofile(args.output / "cpm.bin")
        subprocess.run([args.rscript, str(Path(__file__).with_suffix(".R")),
                        str(args.resources.resolve()), str(args.output.resolve())], check=True)
        metadata = json.loads((args.output / "priors.json").read_text())
        target_names = np.atleast_1d(np.array(metadata["target_names"]))
        ligand_names = np.atleast_1d(np.array(metadata["ligand_names"]))
        lookup = {g: i for i, g in enumerate(genes)}
        rows = np.array([lookup[g] for g in target_names])
        prior = np.fromfile(args.output / "prior.bin", dtype="<f8").reshape(
            (len(target_names), len(ligand_names)), order="F")
        # The existing single-cell activity path uses R type-7 per-cell quantiles.
        selected = expression[rows].T
        labels = (selected > np.quantile(selected, .975, axis=1, method="linear")[:, None]).astype(float)
        np.savez(args.output / "nichenet.npz", prior=prior, y_cells=labels,
                 target_names=target_names, ligand_names=ligand_names,
                 gene_names=genes, cell_barcodes=cells,
                 cell_indices=saved["cell_indices"], gene_indices=saved["gene_indices"])
    metadata.update(slice=str(args.slice.resolve()), seed=21, cells=800,
                    response="expression > type-7 97.5% quantile within the matched target background, separately per cell",
                    cso_expression="counts / all-gene library size * 1e6; CPM, not gene-length-adjusted TPM",
                    scope="fixed-input numerical comparison; no tissue coordinates, cell-type filtering, or biological migration claim")
    (args.output / "priors.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps({k: metadata[k] for k in ("full_prior_shape", "matched_prior_shape", "matched_lr_pairs", "cells")}, indent=2))


if __name__ == "__main__":
    main()
