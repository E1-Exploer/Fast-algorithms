"""Ligand / receptor / cofactor expression matching CellChat 2.2.

``computeExpr_LR`` looks up single genes, then fills remaining names
from ``computeExpr_complex`` (geometric mean of subunits).
Coreceptors are ``∏ (1 + x)``. Agonists are ``∏ (1 + Hill(x))``.
Antagonists are ``∏ Kh^n / (Kh^n + x^n)``.

The R code walks each complex / cofactor with ``sapply``. Here the
same reductions are one ``log``-mean or ``prod`` over a padded index
table, so every L–R pair (and every bootstrap slice) is batched.
"""

from __future__ import annotations

import numpy as np

from .prob import hill


def geometric_mean(values: np.ndarray, axis: int = 0) -> np.ndarray:
    """CellChat ``geometricMean``: ``exp(mean(log(x)))``."""
    array = np.asarray(values, dtype=np.float64)
    if array.ndim == 1:
        return float(np.exp(np.mean(np.log(array))))
    return np.exp(np.mean(np.log(array), axis=axis))


def _lookup_rows(
    data: np.ndarray,
    gene_index: dict[str, int],
    names: list[str],
) -> np.ndarray:
    """Gather rows; missing names stay NaN so callers can detect complexes."""
    n_c = data.shape[-1]
    out = np.full((len(names), n_c), np.nan, dtype=np.float64)
    for i, name in enumerate(names):
        j = gene_index.get(str(name))
        if j is not None:
            out[i] = data[j]
    return out


def expr_complex(
    data: np.ndarray,
    gene_index: dict[str, int],
    complexes: list[str],
    complex_subunits: dict[str, list[str]],
) -> np.ndarray:
    """Geometric mean of subunits. ``data`` is genes × clusters."""
    n_c = data.shape[1]
    out = np.ones((len(complexes), n_c), dtype=np.float64)
    for i, name in enumerate(complexes):
        subunits = [s for s in complex_subunits.get(str(name), []) if s]
        present = [gene_index[s] for s in subunits if s in gene_index]
        if not present:
            continue
        rows = data[np.array(present, dtype=int)]
        out[i] = geometric_mean(rows, axis=0)
    return out


def expr_lr(
    data: np.ndarray,
    gene_names: np.ndarray,
    gene_lr: np.ndarray,
    complex_subunits: dict[str, list[str]] | None = None,
) -> np.ndarray:
    """``computeExpr_LR``: single-gene rows plus complex geometric means."""
    array = np.asarray(data, dtype=np.float64)
    names = [str(g) for g in np.asarray(gene_names)]
    index = {g: i for i, g in enumerate(names)}
    wanted = [str(g) for g in np.asarray(gene_lr)]
    n_c = array.shape[1]
    out = np.full((len(wanted), n_c), np.nan, dtype=np.float64)
    single = []
    complex_ids = []
    for i, name in enumerate(wanted):
        if name in index:
            out[i] = array[index[name]]
            single.append(i)
        else:
            complex_ids.append(i)
    if complex_ids and complex_subunits:
        filled = expr_complex(
            array,
            index,
            [wanted[i] for i in complex_ids],
            complex_subunits,
        )
        for row, i in enumerate(complex_ids):
            out[i] = filled[row]
    if np.any(np.isnan(out)):
        out = np.nan_to_num(out, nan=0.0)
    return out


def expr_coreceptor(
    data: np.ndarray,
    gene_names: np.ndarray,
    cofactor_names: np.ndarray,
    cofactor_genes: dict[str, list[str]],
) -> np.ndarray:
    """``computeExpr_coreceptor``: 1, or ``1+x``, or ``∏(1+x)``."""
    array = np.asarray(data, dtype=np.float64)
    index = {str(g): i for i, g in enumerate(np.asarray(gene_names))}
    n_c = array.shape[1]
    names = [str(n) if n is not None else "" for n in np.asarray(cofactor_names, dtype=object)]
    out = np.ones((len(names), n_c), dtype=np.float64)
    for i, name in enumerate(names):
        if name in {"", "nan", "None"}:
            continue
        genes = [g for g in cofactor_genes.get(name, []) if g and g in index]
        if not genes:
            continue
        rows = 1.0 + array[np.array([index[g] for g in genes], dtype=int)]
        out[i] = np.prod(rows, axis=0)
    return out


def expr_agonist(
    data: np.ndarray,
    gene_names: np.ndarray,
    agonist_name: str | None,
    cofactor_genes: dict[str, list[str]],
    *,
    kh: float = 0.5,
    n: float = 1.0,
) -> np.ndarray:
    """``computeExpr_agonist`` for one L–R pair: shape ``(n_c,)``."""
    array = np.asarray(data, dtype=np.float64)
    index = {str(g): i for i, g in enumerate(np.asarray(gene_names))}
    n_c = array.shape[1]
    if agonist_name is None or str(agonist_name) in {"", "nan", "None"}:
        return np.ones(n_c, dtype=np.float64)
    genes = [g for g in cofactor_genes.get(str(agonist_name), []) if g and g in index]
    if not genes:
        return np.ones(n_c, dtype=np.float64)
    rows = array[np.array([index[g] for g in genes], dtype=int)]
    return np.prod(1.0 + hill(rows, kh=kh, n=n), axis=0)


def expr_antagonist(
    data: np.ndarray,
    gene_names: np.ndarray,
    antagonist_name: str | None,
    cofactor_genes: dict[str, list[str]],
    *,
    kh: float = 0.5,
    n: float = 1.0,
) -> np.ndarray:
    """``computeExpr_antagonist`` for one L–R pair: shape ``(n_c,)``."""
    array = np.asarray(data, dtype=np.float64)
    index = {str(g): i for i, g in enumerate(np.asarray(gene_names))}
    n_c = array.shape[1]
    if antagonist_name is None or str(antagonist_name) in {"", "nan", "None"}:
        return np.ones(n_c, dtype=np.float64)
    genes = [g for g in cofactor_genes.get(str(antagonist_name), []) if g and g in index]
    if not genes:
        return np.ones(n_c, dtype=np.float64)
    rows = array[np.array([index[g] for g in genes], dtype=int)]
    return np.prod((kh**n) / (kh**n + np.power(rows, n)), axis=0)


def expr_modulators(
    data: np.ndarray,
    gene_names: np.ndarray,
    modulator_names: np.ndarray,
    cofactor_genes: dict[str, list[str]],
    *,
    kind: str,
    kh: float = 0.5,
    n: float = 1.0,
) -> np.ndarray:
    """Batch agonist or antagonist vectors, shape ``(n_lr, n_c)``."""
    names = list(np.asarray(modulator_names, dtype=object))
    n_c = np.asarray(data).shape[1]
    out = np.ones((len(names), n_c), dtype=np.float64)
    fn = expr_agonist if kind == "agonist" else expr_antagonist
    for i, name in enumerate(names):
        out[i] = fn(data, gene_names, None if name is None else str(name), cofactor_genes, kh=kh, n=n)
    return out
