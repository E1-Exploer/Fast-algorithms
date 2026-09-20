"""Numerical comparison with the unmodified CRAN VAM source, outside timing."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy import sparse

from vamfast import vam_distance


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--rscript", required=True)
    parser.add_argument("--r-source", required=True)
    parser.add_argument("--output")
    args = parser.parse_args()
    rng = np.random.default_rng(21)
    x = np.log1p(rng.poisson(0.8, (47, 23))).astype(float)
    x[:, 0] = 0
    x[:, 1] = 2
    sets = [[0, 1, 2, 3, 4], [4, 8, 10, 15], [3], [5, 5, 8]]
    summary = []
    for center in (False, True):
        for mode in ("default", "shared", "per_set"):
            kwargs = {"center": center}
            if mode != "default":
                kwargs["tech_var_prop"] = rng.uniform(0.2, 1.0, x.shape[1])
            if mode == "shared":
                kwargs["gene_weights"] = rng.uniform(0.5, 2.0, x.shape[1])
            elif mode == "per_set":
                kwargs["set_weights"] = [rng.uniform(0.5, 2.0, len(s)) for s in sets]
            payload = {"sets": sets, **kwargs}
            with tempfile.TemporaryDirectory(prefix="vam-official-") as tmp:
                root = Path(tmp)
                np.savetxt(root / "expression.csv", x, delimiter=",", fmt="%.17g")
                (root / "inputs.json").write_text(json.dumps(payload, default=lambda v: v.tolist()))
                proc = subprocess.run([
                    args.rscript, "--vanilla", str(Path(__file__).with_suffix(".R")),
                    str(Path(args.r_source).resolve()), str(root / "expression.csv"),
                    str(root / "inputs.json"), str(root / "official.csv")],
                    text=True, capture_output=True, check=True)
                official = np.loadtxt(root / "official.csv", delimiter=",")
            for representation, supplied in (("dense", x), ("csr", sparse.csr_matrix(x))):
                result = vam_distance(supplied, sets, **kwargs)
                diff = result - official
                np.testing.assert_allclose(result, official, rtol=2e-12, atol=2e-12)
                summary.append({"center": center, "weights": mode, "input": representation,
                                "max_abs": float(np.max(np.abs(diff))),
                                "rmse": float(np.sqrt(np.mean(diff * diff)))})
    report = {"scope": "VAM 1.1.0 distance.sq; unmodified author source, gamma=False for validation only",
              "cells": 47, "genes": 23, "gene_sets": 4, "seed": 21,
              "r_source": str(Path(args.r_source).resolve()), "cases": summary}
    encoded = json.dumps(report, indent=2)
    print(encoded)
    if args.output:
        Path(args.output).write_text(encoded + "\n")


if __name__ == "__main__":
    main()
