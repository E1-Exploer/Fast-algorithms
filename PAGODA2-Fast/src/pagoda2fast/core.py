"""PAGODA2 pathway PC1 variance, the stage inside testPathwayOverdispersion.

Scope: column-centered leading singular value of each gene-set submatrix,
divided by sqrt(n_cells), plus per-set random controls of the same width.
This is the ``irlba(..., nv=1, nu=0, center=colMeans)`` stage. It does not
fit effective cell counts, Wishart tail probabilities, or aspect clustering.
``scde`` is not required and is not installed on the recording host.

Random controls are drawn separately for each set (not one permutation
shared by every set). Pass ``control_indices`` to force the same draws on
both arms.

Operators: **A** reuse a width-sized workspace for sets of equal width;
**B** the leading Gram eigenvalue is the squared singular value (no dense
SVD of the cell × gene block); **C** sets are processed in width groups;
**D** one vector of column means is subtracted by every set.
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import eigh


def _leading_sigma_sq(block: np.ndarray, *, exact_gram: bool) -> float:
    """``block`` is cells × genes and already column-centered."""
    if block.shape[1] == 1:
        return float(np.dot(block[:, 0], block[:, 0]))
    if exact_gram:
        gram = block.T @ block
        values = eigh(gram, subset_by_index=(gram.shape[0] - 1, gram.shape[0] - 1), check_finite=False)
        return float(values[0][-1])
    singular = np.linalg.svd(block, compute_uv=False)
    return float(singular[0] ** 2)


def _irlba_sigmas_via_r(
    expression: np.ndarray,
    column_blocks: list[np.ndarray],
    means: np.ndarray,
    *,
    rscript: str = "/root/data/conda_envs/r453/bin/Rscript",
) -> np.ndarray:
    """Leading singular values from R ``irlba`` (nv=1, nu=0, center=means).

    Used for the author-matched equivalence arm. The exact Gram path remains
    the Fast operator; this path exists so max_abs vs official irlba is not
    conflated with the approximate eigensolver gap.
    """
    import json
    import subprocess
    import tempfile
    from pathlib import Path

    expression = np.asarray(expression, dtype=np.float64)
    n_cells, n_genes = expression.shape
    with tempfile.TemporaryDirectory(prefix="pagoda_irlba_") as tmp:
        root = Path(tmp)
        expression.astype("<f8").tofile(root / "expr.f64")
        means.astype("<f8").tofile(root / "means.f64")
        widths = np.asarray([int(b.size) for b in column_blocks], dtype="<i4")
        widths.tofile(root / "widths.i32")
        flat = np.concatenate([np.asarray(b, dtype="<i4") for b in column_blocks]) if column_blocks else np.zeros(0, dtype="<i4")
        flat.tofile(root / "columns.i32")
        script = root / "irlba_batch.R"
        script.write_text(
            "\n".join(
                [
                    "suppressPackageStartupMessages(library(irlba))",
                    f"n_cells <- {n_cells}",
                    f"n_genes <- {n_genes}",
                    f"n_blocks <- {len(column_blocks)}",
                    'expr <- matrix(readBin("expr.f64", "double", n_cells * n_genes, size = 8), nrow = n_cells, ncol = n_genes, byrow = TRUE)',
                    'means <- readBin("means.f64", "double", n_genes, size = 8)',
                    'widths <- readBin("widths.i32", "integer", n_blocks, size = 4, endian = "little")',
                    'columns <- readBin("columns.i32", "integer", sum(widths), size = 4, endian = "little")',
                    "sigma <- numeric(n_blocks)",
                    "cursor <- 1L",
                    "for (i in seq_len(n_blocks)) {",
                    "  w <- widths[[i]]",
                    "  cols <- columns[cursor:(cursor + w - 1L)] + 1L",
                    "  cursor <- cursor + w",
                    "  sigma[[i]] <- irlba(expr[, cols, drop = FALSE], nv = 1, nu = 0, center = means[cols])$d",
                    "}",
                    'writeBin(as.numeric(sigma), "sigma.f64", endian = "little")',
                ]
            )
        )
        proc = subprocess.run(
            [rscript, "--vanilla", str(script)],
            cwd=root,
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"irlba helper failed: {proc.stderr[-800:]}")
        return np.fromfile(root / "sigma.f64", dtype="<f8")


def pathway_pc1(
    expression: np.ndarray,
    gene_sets,
    *,
    n_randomizations: int = 5,
    seed: int = 21,
    min_size: int = 10,
    max_size: int = 1000,
    share_means: bool = True,
    exact_gram: bool = True,
    group_by_width: bool = True,
    control_indices=None,
    backend: str = "exact",
    rscript: str = "/root/data/conda_envs/r453/bin/Rscript",
) -> dict[str, np.ndarray]:
    """PC1 variance for each gene set.

    ``expression`` is cells × genes. Returns arrays aligned to the filtered
    sets: ``kept`` (positions in ``gene_sets``), ``n_genes``, ``sigma``
    (raw leading singular value), ``d`` (``sigma / sqrt(n_cells)``, the
    pagoda2 scaling), and ``random_sigma`` with shape (n_kept, n_randomizations).

    ``backend``:
      - ``exact`` (default): leading Gram eigenvalue (Fast operator).
      - ``svd``: dense ``np.linalg.svd`` (still exact up to LAPACK; not irlba).
      - ``irlba``: R ``irlba`` via a helper script (author-matched definition).
    ``exact_gram=False`` forces the dense SVD path for backward compatibility.
    """
    expression = np.asarray(expression, dtype=np.float64)
    if expression.ndim != 2:
        raise ValueError("expression must be cells × genes")
    n_cells, n_genes = expression.shape
    if n_cells < 2:
        raise ValueError("need at least 2 cells")
    sets = [np.atleast_1d(np.asarray(s, dtype=np.intp)) for s in gene_sets]
    kept = []
    for i, idx in enumerate(sets):
        if min_size <= idx.size <= max_size:
            if np.any(idx < 0) or np.any(idx >= n_genes):
                raise ValueError("gene index out of range")
            kept.append(i)
    if not kept:
        raise ValueError("no gene set inside the size window")
    means = expression.mean(axis=0) if share_means else None
    rng = np.random.default_rng(int(seed))
    sigma = np.empty(len(kept), dtype=np.float64)
    widths = np.empty(len(kept), dtype=np.int64)
    random_sigma = np.empty((len(kept), int(n_randomizations)), dtype=np.float64)
    order = range(len(kept))
    workspace: dict[int, np.ndarray] = {}
    requested = str(backend).lower()
    if not exact_gram and requested == "exact":
        requested = "svd"
    if requested not in {"exact", "svd", "irlba"}:
        raise ValueError("backend must be exact, svd, or irlba")

    def centered(columns: np.ndarray) -> np.ndarray:
        width = int(columns.size)
        buf = workspace.get(width)
        if buf is None or not group_by_width:
            buf = np.empty((n_cells, width), dtype=np.float64)
            if group_by_width:
                workspace[width] = buf
        buf[:] = expression[:, columns]
        if means is None:
            buf -= buf.mean(axis=0)
        else:
            buf -= means[columns]
        return buf

    if requested == "irlba":
        shared_means = expression.mean(axis=0) if means is None else means
        blocks: list[np.ndarray] = []
        for j in order:
            idx = sets[kept[j]]
            widths[j] = idx.size
            blocks.append(idx)
            for r in range(int(n_randomizations)):
                if control_indices is None:
                    draw = rng.choice(n_genes, size=idx.size, replace=False)
                else:
                    draw = np.asarray(control_indices[j][r], dtype=np.intp)
                blocks.append(np.asarray(draw, dtype=np.intp))
        values = _irlba_sigmas_via_r(expression, blocks, shared_means, rscript=rscript)
        cursor = 0
        for j in order:
            sigma[j] = float(values[cursor])
            cursor += 1
            for r in range(int(n_randomizations)):
                random_sigma[j, r] = float(values[cursor])
                cursor += 1
    else:
        use_exact = requested == "exact"
        for j in order:
            idx = sets[kept[j]]
            block = centered(idx)
            sigma[j] = np.sqrt(max(_leading_sigma_sq(block, exact_gram=use_exact), 0.0))
            widths[j] = idx.size
            for r in range(int(n_randomizations)):
                if control_indices is None:
                    draw = rng.choice(n_genes, size=idx.size, replace=False)
                else:
                    draw = np.asarray(control_indices[j][r], dtype=np.intp)
                random_block = centered(draw)
                random_sigma[j, r] = np.sqrt(
                    max(_leading_sigma_sq(random_block, exact_gram=use_exact), 0.0)
                )
    scale = np.sqrt(float(n_cells))
    return {
        "kept": np.asarray(kept, dtype=np.int64),
        "n_genes": widths,
        "sigma": sigma,
        "d": sigma / scale,
        "random_sigma": random_sigma,
        "random_d": random_sigma / scale,
    }
