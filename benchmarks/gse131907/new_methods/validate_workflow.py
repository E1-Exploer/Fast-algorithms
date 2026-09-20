"""Integration check against saved individual runs; no performance measurement."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "VISION-Fast" / "src"))
from visionfast import GearyGraph


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("workflow", "slice", "vision", "vam", "viper"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    checks = {}

    def compare(label, actual, expected, *, exact=False):
        if exact:
            np.testing.assert_array_equal(actual, expected)
            checks[label] = {"exact_match": True}
        else:
            np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-11, equal_nan=True)
            checks[label] = {"allclose": True, "max_abs": float(np.nanmax(np.abs(actual - expected)))}

    with np.load(args.workflow / "results.npz", allow_pickle=False) as result:
        with np.load(args.slice, allow_pickle=False) as source:
            for key in ("cell_barcodes", "cell_indices", "gene_names", "gene_indices"):
                compare(key, result[key], source[key], exact=True)
        with np.load(args.vision, allow_pickle=False) as separate:
            compare("Hallmark_order_vs_separate_AMS", result["hallmark_names"], separate["gene_set_names"], exact=True)
            compare("AMS_vs_separate", result["addmodulescore_scores"], separate["scores"], exact=True)
            compare("graph_neighbor_order_vs_separate", result["neighbor_indices"], separate["indices"], exact=True)
            compare("graph_weights_vs_separate", result["neighbor_weights"], separate["weights"])
        vam_metadata = json.loads(args.vam.with_name(args.vam.name.replace(".scores.npz", ".json")).read_text())
        compare("Hallmark_order_vs_separate_VAM", result["hallmark_names"], np.array(vam_metadata["gene_sets"]), exact=True)
        with np.load(args.vam, allow_pickle=False) as separate:
            compare("VAM_vs_separate_fast", result["vam_distances"], separate["fast_dense"])
            compare("VAM_vs_author_R", result["vam_distances"], separate["author_R_distance_stage"])
        with np.load(args.viper, allow_pickle=False) as separate:
            compare("VIPER_name_order", result["viper_names"], separate["names"], exact=True)
            compare("VIPER_ES_vs_separate", result["viper_es"], separate["es"].T)
            compare("VIPER_NES_vs_separate", result["viper_nes"], separate["nes"].T)
        graph = GearyGraph.from_neighbors(result["neighbor_indices"], result["neighbor_weights"])
        for i, key in enumerate(("addmodulescore_scores", "vam_distances", "viper_nes")):
            left, right = result["method_offsets"][i:i + 2]
            compare("combined_consistency_vs_separate_" + key,
                    result["consistency"][left:right], graph.consistency(result[key]))
        report = {"scope": "one 800-cell/2000-gene integration smoke, not a performance result",
                  "cells": result["cell_barcodes"].size, "genes": result["gene_names"].size,
                  "consistency_columns": result["consistency"].size,
                  "references": {name: str(getattr(args, name).resolve())
                                 for name in ("slice", "vision", "vam", "viper")},
                  "checks": checks}
    encoded = json.dumps(report, indent=2)
    (args.workflow / "validation.json").write_text(encoded + "\n")
    print(encoded)


if __name__ == "__main__":
    main()
