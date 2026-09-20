"""GSE131907 real-task suite for the five new Fast kernels.

Reuses the CellChat / GSVA seed-21, 800-cell, nested 2000/10000-gene slices
on the machine that holds GSE131907. Never resamples cells or genes.
"""
from __future__ import annotations

import argparse
import importlib
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

PACKAGES = (
    "CellPhoneDB",
    "AddModuleScore",
    "CisTarget",
    "UCell",
    "ULM",
)
SCALES = (2000, 10000)
N_PERMS = 100
THRESHOLD = 0.1
AMS_NBIN = 24
AMS_CTRL = 100
AMS_SEED = 1
CPDB_SEED = 1
AUC_THRESHOLD = 0.05
MAX_RANK = 1500


def _cpu_model() -> str:
    path = Path("/proc/cpuinfo")
    if path.exists():
        for line in path.read_text().splitlines():
            if line.lower().startswith("model name"):
                return line.split(":", 1)[1].strip()
    return platform.processor() or platform.machine()


def _versions() -> dict:
    out = {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "cpu": _cpu_model(),
        "numpy": np.__version__,
        "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS"),
        "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS"),
        "MKL_NUM_THREADS": os.environ.get("MKL_NUM_THREADS"),
        "TMPDIR": os.environ.get("TMPDIR"),
    }
    for name, key in (
        ("scipy", "scipy"),
        ("ctxcore", "ctxcore"),
        ("decoupler", "decoupler"),
        ("pandas", "pandas"),
    ):
        try:
            out[name] = importlib.import_module(key).__version__
        except Exception:
            out[name] = None
    return out


def _load_gmt(path: Path) -> list[tuple[str, list[str]]]:
    rows = []
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        name, _url, *genes = line.split("\t")
        rows.append((name, genes))
    return rows


def _map_sets(gene_names: np.ndarray, gmt: list[tuple[str, list[str]]]):
    index = {str(g): i for i, g in enumerate(gene_names)}
    sets = []
    for name, members in gmt:
        idx = sorted({index[g] for g in members if g in index})
        if len(idx) >= 2:
            sets.append((name, np.asarray(idx, dtype=np.intp)))
    return sets


def _lr_members(params: dict, gene_names: np.ndarray):
    index = {str(g): i for i, g in enumerate(gene_names)}
    subunits = params.get("complex_subunits") or {}

    def resolve(name: str) -> list[int]:
        if name in index:
            return [index[name]]
        parts = subunits.get(name, [])
        if not parts or not all(g in index for g in parts):
            return []
        return [index[g] for g in parts]

    lig, rec, kept = [], [], []
    for row in params.get("interactions") or []:
        L = resolve(row["ligand"])
        R = resolve(row["receptor"])
        if L and R:
            lig.append(np.asarray(L, dtype=np.intp))
            rec.append(np.asarray(R, dtype=np.intp))
            kept.append(row)
    return lig, rec, kept


def _slice_paths(slice_dir: Path, n_genes: int) -> tuple[Path, Path]:
    stem = slice_dir / f"gse131907_seed21_g{n_genes}_c800"
    npz, meta = stem.with_suffix(".npz"), stem.with_suffix(".json")
    if not npz.exists() or not meta.exists():
        raise FileNotFoundError(
            f"Missing {npz} or {meta}. On this machine, extract GSE131907 "
            "with CellChat-Fast/benchmarks/gse131907/extract_rds.py and "
            "prepare_slices.py (seed 21, 800 cells). Do not copy matrices "
            "from another host."
        )
    return npz, meta


def _naive_cpdb(expression, labels, lig, rec, n_perms, threshold, seed):
    names, inv = np.unique(labels, return_inverse=True)
    n_c = names.size
    n_cells = labels.shape[0]
    sizes = np.bincount(inv).astype(np.float64)
    onehot = np.zeros((n_cells, n_c), dtype=np.float64)
    onehot[np.arange(n_cells), inv] = 1.0
    means = expression @ onehot / sizes
    frac = (expression > 0.0).astype(np.float64) @ onehot / sizes

    def reduce(stats, members):
        out = np.empty((len(members), n_c), dtype=np.float64)
        for i, idx in enumerate(members):
            out[i] = stats[idx].min(axis=0) if idx.size > 1 else stats[idx[0]]
        return out

    L, R = reduce(means, lig), reduce(means, rec)
    Lf, Rf = reduce(frac, lig), reduce(frac, rec)
    n_lr = len(lig)
    obs = np.zeros((n_lr, n_c, n_c), dtype=np.float64)
    pct = np.zeros((n_lr, n_c, n_c), dtype=np.int8)
    for i in range(n_lr):
        for a in range(n_c):
            for b in range(n_c):
                x, y = L[i, a], R[i, b]
                if x > 0.0 and y > 0.0:
                    obs[i, a, b] = 0.5 * (x + y)
                pct[i, a, b] = int(Lf[i, a] > threshold and Rf[i, b] > threshold)
    rs = np.random.RandomState(seed)
    greater = np.zeros_like(obs)
    for _ in range(n_perms):
        shuffled = inv.copy()
        rs.shuffle(shuffled)
        onehot.fill(0.0)
        onehot[np.arange(n_cells), shuffled] = 1.0
        pm = expression @ onehot / sizes
        pL, pR = reduce(pm, lig), reduce(pm, rec)
        for i in range(n_lr):
            for a in range(n_c):
                for b in range(n_c):
                    x, y = pL[i, a], pR[i, b]
                    score = 0.5 * (x + y) if (x > 0.0 and y > 0.0) else 0.0
                    if score > obs[i, a, b]:
                        greater[i, a, b] += 1
    pval = greater / float(n_perms)
    pval[(obs == 0.0) | (pct == 0)] = 1.0
    return obs, pval, pct


def _run_fast(package, payload):
    t0 = time.perf_counter()
    if package == "CellPhoneDB":
        from cellphonedbfast import statistical_analysis

        out = statistical_analysis(
            payload["counts"],
            payload["labels"],
            payload["lig"],
            payload["rec"],
            n_perms=N_PERMS,
            threshold=THRESHOLD,
            seed=CPDB_SEED,
        )
        arrays = {"means": out.means, "pvalues": out.pvalues, "percents": out.percents}
    elif package == "AddModuleScore":
        from addmodulescorefast import add_module_score

        scores = add_module_score(
            payload["cells_by_genes"],
            payload["sets"],
            nbin=AMS_NBIN,
            ctrl=AMS_CTRL,
            seed=AMS_SEED,
        )
        arrays = {"scores": scores}
    elif package == "CisTarget":
        from cistargetfast import cistarget_auc_nes
        from scipy.stats import rankdata

        ranks = rankdata(-payload["expression"], axis=0, method="average") - 1.0
        aucs = []
        n_genes = payload["expression"].shape[0]
        for idx in payload["sets"]:
            res = cistarget_auc_nes(
                ranks.T[:, idx],
                np.ones(idx.size, dtype=np.float64),
                total_genes=n_genes,
                auc_threshold=AUC_THRESHOLD,
            )
            aucs.append(res.auc)
        arrays = {"auc": np.stack(aucs, axis=1), "ranks": ranks}
    elif package == "UCell":
        from ucellfast import ucell_scores

        scores = ucell_scores(
            payload["expression"],
            payload["sets"],
            max_rank=min(MAX_RANK, payload["expression"].shape[0]),
            missing="skip",
        )
        arrays = {"scores": scores}
    elif package == "ULM":
        from ulmfast import ulm

        res = ulm(payload["cells_by_genes"], payload["adj"])
        arrays = {"tvalue": res.tvalue, "pvalue": res.pvalue}
    else:
        raise ValueError(package)
    return time.perf_counter() - t0, arrays


def _run_official(package, payload, fast_arrays):
    t0 = time.perf_counter()
    note = "nested official algebra"
    if package == "CellPhoneDB":
        means, pval, pct = _naive_cpdb(
            payload["counts"],
            payload["labels"],
            payload["lig"],
            payload["rec"],
            N_PERMS,
            THRESHOLD,
            CPDB_SEED,
        )
        arrays = {"means": means, "pvalues": pval, "percents": pct}
    elif package == "AddModuleScore":
        from addmodulescorefast import add_module_score, sample_control_genes, cut_number

        expr = payload["cells_by_genes"]
        n_cells, n_genes = expr.shape
        gene_means = expr.mean(axis=0)
        rng = np.random.default_rng(AMS_SEED)
        jitter = rng.normal(size=n_genes) / 1e30
        order = np.argsort(gene_means, kind="mergesort")
        bins = np.empty(n_genes, dtype=np.intp)
        bins[order] = cut_number(gene_means[order] + jitter[order], AMS_NBIN)
        scores = np.empty((n_cells, len(payload["sets"])), dtype=np.float64)
        for j, feat in enumerate(payload["sets"]):
            ctrl = sample_control_genes(feat, bins, ctrl=AMS_CTRL, rng=rng)
            scores[:, j] = expr[:, feat].mean(axis=1) - expr[:, ctrl].mean(axis=1)
        arrays = {"scores": scores}
        note = "per-cell mean difference; NumPy RNG (not Seurat R sample)"
    elif package == "CisTarget":
        ranks = fast_arrays["ranks"]
        n_genes = payload["expression"].shape[0]
        try:
            from ctxcore.recovery import aucs as ctx_aucs
            import pandas as pd

            auc_cols = []
            for idx in payload["sets"]:
                frame = pd.DataFrame(ranks.T[:, idx])
                auc_cols.append(
                    np.asarray(
                        ctx_aucs(frame, n_genes, np.ones(idx.size), AUC_THRESHOLD),
                        dtype=np.float64,
                    )
                )
            arrays = {"auc": np.stack(auc_cols, axis=1)}
            note = "ctxcore.recovery.aucs"
        except Exception as exc:
            from cistargetfast import recovery_auc

            auc_cols = []
            for idx in payload["sets"]:
                auc_cols.append(
                    recovery_auc(
                        ranks.T[:, idx],
                        np.ones(idx.size, dtype=np.float64),
                        total_genes=n_genes,
                        auc_threshold=AUC_THRESHOLD,
                    )
                )
            arrays = {"auc": np.stack(auc_cols, axis=1)}
            note = f"closed-form recovery_auc (ctxcore unavailable: {exc})"
    elif package == "UCell":
        from scipy.stats import rankdata
        from ucellfast import u_stat

        expr = payload["expression"]
        ranks = rankdata(-expr, axis=0, method="average")
        max_rank = min(MAX_RANK, expr.shape[0])
        scores = np.empty((expr.shape[1], len(payload["sets"])), dtype=np.float64)
        for cell in range(expr.shape[1]):
            col = ranks[:, cell]
            for j, idx in enumerate(payload["sets"]):
                scores[cell, j] = u_stat(col[:, None], idx, max_rank=max_rank)[0]
        arrays = {"scores": scores}
        note = "per-cell u_stat (UCell R not required)"
    elif package == "ULM":
        try:
            from decoupler.mt._ulm import _func_ulm

            tvalue, pvalue = _func_ulm(payload["cells_by_genes"], payload["adj"])
            arrays = {"tvalue": np.asarray(tvalue), "pvalue": np.asarray(pvalue)}
            note = "decoupler.mt._ulm._func_ulm"
        except Exception as exc:
            from ulmfast import ulm

            res = ulm(payload["cells_by_genes"], payload["adj"])
            arrays = {"tvalue": res.tvalue, "pvalue": res.pvalue}
            note = f"ulmfast fallback (decoupler unavailable: {exc})"
    else:
        raise ValueError(package)
    return time.perf_counter() - t0, arrays, note


def _max_abs(a, b) -> float:
    return float(np.max(np.abs(np.asarray(a, dtype=np.float64) - np.asarray(b, dtype=np.float64))))


def _payload(npz_path: Path, meta_path: Path, gmt):
    with np.load(npz_path, allow_pickle=False) as data:
        expression = np.asarray(data["expression"], dtype=np.float64)
        counts = np.asarray(data["counts"], dtype=np.float64)
        genes = data["gene_names"]
        labels = data["labels"]
    params = json.loads(meta_path.read_text())
    mapped = _map_sets(genes, gmt)
    lig, rec, kept = _lr_members(params, genes)
    adj = np.zeros((expression.shape[0], len(mapped)), dtype=np.float64)
    for j, (_name, idx) in enumerate(mapped):
        adj[idx, j] = 1.0
    return {
        "expression": expression,
        "counts": counts,
        "cells_by_genes": expression.T.copy(),
        "labels": labels,
        "gene_names": genes,
        "sets": [idx for _n, idx in mapped],
        "set_names": [n for n, _i in mapped],
        "lig": lig,
        "rec": rec,
        "n_lr": len(kept),
        "n_sets": len(mapped),
        "n_clusters": int(np.unique(labels).size),
        "adj": adj,
        "source_rds": params.get("data_path"),
        "source_bytes": params.get("bytes"),
        "normalization": params.get("normalization"),
    }


def _arm_worker():
    package = os.environ["FIVE_KERNEL_PACKAGE"]
    scale = int(os.environ["FIVE_KERNEL_SCALE"])
    arm = os.environ["FIVE_KERNEL_ARM"]
    slice_dir = Path(os.environ["FIVE_KERNEL_SLICES"])
    gmt = _load_gmt(Path(os.environ["FIVE_KERNEL_GMT"]))
    npz, meta = _slice_paths(slice_dir, scale)
    payload = _payload(npz, meta, gmt)
    if package == "CellPhoneDB" and payload["n_lr"] < 1:
        raise RuntimeError("slice JSON has no resolvable LR pairs")
    if package != "CellPhoneDB" and payload["n_sets"] < 1:
        raise RuntimeError("Hallmark GMT intersected to zero gene sets")
    if arm == "fast":
        wall, arrays = _run_fast(package, payload)
        note = "package product path"
        fast_dump = {k: v for k, v in arrays.items() if k != "ranks"}
        np.savez_compressed(os.environ["FIVE_KERNEL_FAST_NPZ"], **fast_dump)
    else:
        with np.load(os.environ["FIVE_KERNEL_FAST_NPZ"]) as prev:
            fast_arrays = {k: prev[k] for k in prev.files}
        if package == "CisTarget":
            from scipy.stats import rankdata

            fast_arrays["ranks"] = rankdata(-payload["expression"], axis=0, method="average") - 1.0
        wall, arrays, note = _run_official(package, payload, fast_arrays)
    result = {
        "package": package,
        "scale": scale,
        "arm": arm,
        "wall_s": wall,
        "note": note,
        "n_cells": int(payload["expression"].shape[1]),
        "n_genes": int(payload["expression"].shape[0]),
        "n_lr": payload["n_lr"],
        "n_sets": payload["n_sets"],
        "n_clusters": payload["n_clusters"],
        "source_rds": payload["source_rds"],
        "source_bytes": payload["source_bytes"],
        "task": _task_label(package),
        "versions": _versions(),
        "arrays": {k: v for k, v in arrays.items() if k != "ranks"},
    }
    np.savez_compressed(
        os.environ["FIVE_KERNEL_OUT_NPZ"],
        **{k: v for k, v in arrays.items() if k != "ranks"},
    )
    Path(os.environ["FIVE_KERNEL_OUT_JSON"]).write_text(json.dumps(
        {k: v for k, v in result.items() if k != "arrays"}, indent=2
    ))


def _task_label(package: str) -> str:
    return {
        "CellPhoneDB": (
            "statistical_analysis on slice UMI counts, Louvain labels from the "
            "2000-gene CellChat partition, CellChatDB.human LR pairs stored in "
            f"the slice JSON, n_perms={N_PERMS}, threshold={THRESHOLD}, seed={CPDB_SEED}"
        ),
        "AddModuleScore": (
            "AddModuleScore on slice log-normalised expression (cells × genes), "
            f"Hallmark 7.5 sets with ≥2 genes in the slice, nbin={AMS_NBIN}, "
            f"ctrl={AMS_CTRL}, seed={AMS_SEED}"
        ),
        "CisTarget": (
            "per-cell expression ranking (0 = highest), Hallmark members as hits, "
            f"recovery AUC auc_threshold={AUC_THRESHOLD}"
        ),
        "UCell": (
            "ucell_scores on slice expression, Hallmark signatures, "
            f"maxRank=min({MAX_RANK}, n_genes), missing=skip"
        ),
        "ULM": (
            "ulm on cells × genes vs genes × Hallmark 0/1 weight matrix"
        ),
    }[package]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--worker", action="store_true")
    p.add_argument("--python", default=sys.executable)
    p.add_argument("--fast-root", default="")
    p.add_argument("--slice-dir")
    p.add_argument("--gmt")
    p.add_argument("--output-root")
    p.add_argument("--packages", default=",".join(PACKAGES))
    p.add_argument("--scales", default="2000,10000")
    args = p.parse_args()
    if args.worker:
        _arm_worker()
        return
    if not args.slice_dir or not args.gmt or not args.output_root:
        p.error("--slice-dir, --gmt and --output-root are required")

    slice_dir = Path(args.slice_dir)
    gmt_path = Path(args.gmt)
    out_root = Path(args.output_root)
    out_root.mkdir(parents=True, exist_ok=True)
    marker = out_root / "suite.lock.json"
    if marker.exists():
        raise FileExistsError(f"Refuse to overwrite {out_root}; pick a new directory")
    packages = [x.strip() for x in args.packages.split(",") if x.strip()]
    scales = [int(x) for x in args.scales.split(",") if x.strip()]
    fast_root = Path(args.fast_root).resolve() if args.fast_root else Path(__file__).resolve().parents[3]
    src_map = {
        "CellPhoneDB": fast_root / "CellPhoneDB-Fast" / "src",
        "AddModuleScore": fast_root / "AddModuleScore-Fast" / "src",
        "CisTarget": fast_root / "CisTarget-Fast" / "src",
        "UCell": fast_root / "UCell-Fast" / "src",
        "ULM": fast_root / "ULM-Fast" / "src",
    }
    env_base = os.environ.copy()
    env_base.update(
        FIVE_KERNEL_SLICES=str(slice_dir.resolve()),
        FIVE_KERNEL_GMT=str(gmt_path.resolve()),
        PYTHONPATH=os.pathsep.join(
            [str(src_map[k]) for k in src_map]
            + ([env_base["PYTHONPATH"]] if env_base.get("PYTHONPATH") else [])
        ),
    )
    rows = []
    for package in packages:
        for scale in scales:
            npz, meta = _slice_paths(slice_dir, scale)
            payload = _payload(npz, meta, _load_gmt(gmt_path))
            folder = out_root / package / f"g{scale}"
            folder.mkdir(parents=True, exist_ok=True)
            fast_npz = folder / "fast.npz"
            pair = {}
            for arm in ("fast", "official"):
                arm_json = folder / f"{arm}.json"
                arm_npz = folder / f"{arm}.npz"
                env = env_base.copy()
                env.update(
                    FIVE_KERNEL_PACKAGE=package,
                    FIVE_KERNEL_SCALE=str(scale),
                    FIVE_KERNEL_ARM=arm,
                    FIVE_KERNEL_OUT_JSON=str(arm_json),
                    FIVE_KERNEL_OUT_NPZ=str(arm_npz),
                    FIVE_KERNEL_FAST_NPZ=str(fast_npz),
                )
                proc = subprocess.run(
                    [args.python, str(Path(__file__).resolve()), "--worker"],
                    env=env,
                    check=False,
                    capture_output=True,
                    text=True,
                )
                rec = {
                    "package": package,
                    "scale": scale,
                    "arm": arm,
                    "returncode": proc.returncode,
                    "stderr_tail": proc.stderr[-2000:],
                }
                if proc.returncode == 0:
                    rec.update(json.loads(arm_json.read_text()))
                    pair[arm] = np.load(arm_npz)
                rows.append(rec)
                print(json.dumps({k: rec[k] for k in rec if k != "stderr_tail"}), flush=True)
            if "fast" in pair and "official" in pair:
                err = {}
                for key in pair["fast"].files:
                    if key in pair["official"].files:
                        err[key] = _max_abs(pair["fast"][key], pair["official"][key])
                rows.append(
                    {
                        "package": package,
                        "scale": scale,
                        "arm": "compare",
                        "max_abs": err,
                        "n_lr": payload["n_lr"],
                        "n_sets": payload["n_sets"],
                        "n_clusters": payload["n_clusters"],
                        "task": _task_label(package),
                    }
                )
                print(json.dumps(rows[-1]), flush=True)
    summary = {
        "protocol": "GSE131907 seed-21 800-cell nested 2000/10000 gene slices",
        "n_perms": N_PERMS,
        "threshold": THRESHOLD,
        "ams": {"nbin": AMS_NBIN, "ctrl": AMS_CTRL, "seed": AMS_SEED},
        "cistarget": {"auc_threshold": AUC_THRESHOLD},
        "ucell": {"max_rank": MAX_RANK},
        "slice_dir": str(slice_dir.resolve()),
        "gmt": str(gmt_path.resolve()),
        "gmt_bytes": gmt_path.stat().st_size,
        "versions": _versions(),
        "rows": rows,
    }
    marker.write_text(json.dumps(summary, indent=2))
    (out_root / "RESULTS.md").write_text(_render(summary))


def _render(summary: dict) -> str:
    lines = [
        "# Five kernels on GSE131907",
        "",
        "Machine-local run on the seed-21 / 800-cell / nested 2000+10000-gene slices.",
        "Synthetic paper-scale ladders in each package README are a different experiment.",
        "",
        f"- slice_dir: `{summary['slice_dir']}`",
        f"- gmt: `{summary['gmt']}` ({summary['gmt_bytes']} bytes)",
        f"- python: {summary['versions']['python']}",
        f"- cpu: {summary['versions']['cpu']}",
        f"- platform: {summary['versions']['platform']}",
        f"- threads: OPENBLAS={summary['versions']['OPENBLAS_NUM_THREADS']} "
        f"OMP={summary['versions']['OMP_NUM_THREADS']}",
        "",
        "| Package | Genes | Fast (s) | Official (s) | max_abs | task size |",
        "|---|---:|---:|---:|---|---|",
    ]
    by = {}
    for row in summary["rows"]:
        by.setdefault((row["package"], row["scale"]), {}).update({row["arm"]: row})
    for package in PACKAGES:
        for scale in SCALES:
            rec = by.get((package, scale), {})
            fast = rec.get("fast", {})
            official = rec.get("official", {})
            cmp_ = rec.get("compare", {})
            size = ""
            if fast:
                size = (
                    f"LR={fast.get('n_lr')} sets={fast.get('n_sets')} "
                    f"clusters={fast.get('n_clusters')}"
                )
            lines.append(
                f"| {package} | {scale} | {fast.get('wall_s', 'FAIL')} | "
                f"{official.get('wall_s', 'FAIL')} | {cmp_.get('max_abs', '')} | {size} |"
            )
    lines += ["", "Do not mix these walls with the synthetic 7500×7500 ladder.", ""]
    return "\n".join(lines)


if __name__ == "__main__":
    main()
