"""Execute unchanged pyVIPER aREA function/class definitions on DataFrames.

This is a dependency-isolation runner, not a pyVIPER reimplementation and not
the complete pyVIPER package. Source files stay byte-for-byte as downloaded.
The aREA module is imported directly, with real Torch and AnnData dependencies.
For Interactome only the original class definition is selected with AST; no
arithmetic, ranking, normalization, or method bodies are changed. Optional loom
and gene-translation imports are omitted; the in-memory edge table does not use
those paths.
"""
from __future__ import annotations

import argparse
import ast
import importlib.util
import json
import os
import pickle
import re
import resource
import sys
import time
import warnings
from pathlib import Path


def load_author_core(source_dir=None):
    import numpy as np
    import pandas as pd
    root = Path(source_dir) if source_dir else Path(__file__).resolve().parent
    common = dict(np=np, pd=pd, os=os, pickle=pickle, re=re,
                  warn=warnings.warn)
    path = root / "interactome.py"
    tree = ast.parse(path.read_text(), filename=str(path))
    definitions = [node for node in tree.body if isinstance(node, ast.ClassDef)]
    selected = ast.Module(body=definitions, type_ignores=[])
    exec(compile(selected, str(path), "exec"), common)
    spec = importlib.util.spec_from_file_location("pyviper_author_area", root / "aREA_classic.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.aREA_classic, common["Interactome"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True, help="NPZ: expression genes x cells, gene_names")
    p.add_argument("--network", required=True, help="TSV: regulator, target, mor, likelihood")
    p.add_argument("--output", required=True, help="Output NPZ stem")
    p.add_argument("--source-dir", type=Path, required=True,
                   help="Directory containing unchanged author aREA_classic.py and interactome.py")
    p.add_argument("--cells", type=int, default=None, help="Optional first N saved cells")
    p.add_argument("--min-targets", type=int, default=20)
    p.add_argument("--rank-ordinal", action="store_true")
    args = p.parse_args()

    thread_keys = ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                   "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")
    for key in thread_keys:
        os.environ[key] = "1"

    import numpy as np
    import pandas as pd
    import scipy
    import torch
    import psutil

    torch.set_num_threads(1)
    core, Interactome = load_author_core(args.source_dir)
    with np.load(args.input, allow_pickle=False) as z:
        expression = z["expression"][:, :args.cells].T.copy()
        genes = z["gene_names"].astype(str)
        cells = (z["cell_barcodes"][:args.cells].astype(str)
                 if "cell_barcodes" in z else np.arange(expression.shape[0]).astype(str))
    frame = pd.DataFrame(expression, index=cells, columns=genes)
    network = pd.read_csv(args.network, sep="\t")[["regulator", "target", "mor", "likelihood"]]
    filtered = network.loc[network["target"].isin(genes)]
    target_counts = filtered["regulator"].value_counts()
    eligible = target_counts.index[target_counts >= args.min_targets]
    eligible_network = filtered.loc[filtered["regulator"].isin(eligible)]
    n_targets = int(eligible_network["target"].nunique())
    n_regulators = len(eligible)
    del eligible_network, filtered
    process = psutil.Process()
    rss_before_core = process.memory_info().rss
    peak_before_core = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    start = time.perf_counter()
    interactome = Interactome("fixed-input-network", network)
    interactome.filter_targets(genes, verbose=False)
    core_start = time.perf_counter()
    result = core(frame, interactome, min_targets=args.min_targets, device="cpu",
                  rank_ordinal=args.rank_ordinal, verbose=False)
    elapsed = time.perf_counter() - start
    rss_after_core = process.memory_info().rss
    peak_after_core = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    np.savez(output.with_suffix(".npz"), scores=result.to_numpy(),
             cell_names=result.index.to_numpy(dtype=str),
             regulator_names=result.columns.to_numpy(dtype=str))
    record = dict(
        implementation="pyVIPER current main original aREA_classic + original Interactome class",
        scope="DataFrame-only isolated author core; not full viper preprocessing or pleiotropy",
        source_url="https://raw.githubusercontent.com/alevax/pyviper/main/pyviper/_aREA/aREA_classic.py",
        interactome_source_url="https://raw.githubusercontent.com/alevax/pyviper/main/pyviper/interactome.py",
        source_dir=str(args.source_dir.resolve()),
        isolation="aREA module imported unchanged; AST retains original Interactome class unchanged, omitting only unused optional imports",
        input=str(Path(args.input).resolve()), network=str(Path(args.network).resolve()),
        cells=len(cells), genes=len(genes), regulators=result.shape[1],
        min_targets=args.min_targets, device="cpu", rank_ordinal=args.rank_ordinal,
        threads={key: os.environ[key] for key in thread_keys},
        wall_s=elapsed, prepare_seconds=core_start-start, core_seconds=elapsed-(core_start-start),
        timing_scope="original Interactome construction + target filtering + original aREA_classic; excludes imports, input/output I/O",
        peak_rss_bytes=peak_after_core,
        rss_before_core_bytes=rss_before_core, rss_after_core_bytes=rss_after_core,
        peak_rss_before_core_bytes=peak_before_core,
        process_peak_growth_bytes=max(0, peak_after_core-peak_before_core),
        rss_note="macOS whole-process RSS includes Python/Torch/source/input; peak growth is a high-water-mark difference, not exact algorithm allocation",
        logical_arrays=dict(
            dense_network_matrix_shape=[n_targets, n_regulators],
            dense_network_matrix_dtype="float64",
            bytes_per_confidence_or_mode_matrix=n_targets*n_regulators*8,
            confidence_plus_mode_bytes=2*n_targets*n_regulators*8,
            directed_plus_undirected_weight_bytes=2*n_targets*n_regulators*8,
            rank_matrix_shape=list(expression.shape), rank_matrix_bytes=expression.size*8,
            full_tail_matrix_shape=list(expression.shape), bytes_per_full_tail_matrix=expression.size*8,
            selected_normal_score_matrix_shape=[len(cells),n_targets],
            bytes_per_selected_normal_score_matrix=len(cells)*n_targets*8,
            note="Array element counts only; views may alias and lifetimes differ. These are not measured peak allocation totals."),
        versions=dict(python=sys.version, numpy=np.__version__, pandas=pd.__version__,
                      scipy=scipy.__version__, torch=torch.__version__))
    output.with_suffix(".json").write_text(json.dumps(record, indent=2))
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
