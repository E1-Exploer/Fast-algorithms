"""Compare Fast pcNet to a scTenifoldNet 1.4 golden CSV pair."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from sctenifoldfast import (
    pcr_coefficients_direct,
    pcr_coefficients_secular,
    standardize_like_r,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", type=Path, required=True)
    parser.add_argument("--rspectra", type=Path, required=True)
    parser.add_argument("--rcpp", type=Path, required=True)
    args = parser.parse_args()

    counts = np.loadtxt(args.counts, delimiter=",")
    gold_r = pd.read_csv(args.rspectra, index_col=0).to_numpy()
    gold_c = pd.read_csv(args.rcpp, index_col=0).to_numpy()
    X = standardize_like_r(counts)
    direct = pcr_coefficients_direct(X, 3)
    secular = pcr_coefficients_secular(X, 3)
    print(
        {
            "direct_vs_rspectra": float(np.max(np.abs(direct - gold_r))),
            "direct_vs_rcpp": float(np.max(np.abs(direct - gold_c))),
            "secular_vs_rspectra": float(np.max(np.abs(secular - gold_r))),
            "rspectra_vs_rcpp": float(np.max(np.abs(gold_r - gold_c))),
        }
    )


if __name__ == "__main__":
    main()
