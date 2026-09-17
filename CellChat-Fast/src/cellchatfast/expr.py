"""Ligand / receptor / cofactor expression matching CellChat 2.2.

Expression plans resolve gene names once and reuse repeated complexes and
cofactors within each evaluation. Subunit reductions retain the database
order, including repeated subunits, to preserve floating-point results.
"""

from __future__ import annotations

from dataclasses import dataclass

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


@dataclass(frozen=True)
class _VectorPlan:
    size: int
    groups: tuple[tuple[int, np.ndarray], ...]
    replace_nan: bool = False

    def evaluate(self, data, terms, cache, *, kh, n):
        out = np.empty((self.size, data.shape[1]), dtype=np.float64)
        for term_id, destinations in self.groups:
            if term_id not in cache:
                kind, rows = terms[term_id]
                if kind == "single":
                    value = data[rows[0]]
                elif kind == "one":
                    value = np.ones(data.shape[1], dtype=np.float64)
                elif kind == "missing":
                    value = np.full(data.shape[1], np.nan, dtype=np.float64)
                elif kind == "complex":
                    value = geometric_mean(data[rows], axis=0)
                elif kind == "coreceptor":
                    value = np.prod(1.0 + data[rows], axis=0)
                elif kind == "agonist":
                    value = np.prod(1.0 + hill(data[rows], kh=kh, n=n), axis=0)
                else:
                    value = np.prod((kh**n) / (kh**n + np.power(data[rows], n)), axis=0)
                cache[term_id] = value
            out[destinations] = cache[term_id]
        # Historical expr_lr converts infinities only when a NaN is present
        # anywhere in this ligand/receptor output. Keep that distinction.
        if self.replace_nan and np.any(np.isnan(out)):
            np.nan_to_num(out, copy=False, nan=0.0)
        return out


class _ExpressionResolver:
    """Parse row references, sharing identical ordered reductions."""

    def __init__(self, gene_index: dict[str, int]):
        self.index = gene_index
        self.terms: list[tuple[str, np.ndarray]] = []
        self._term_ids: dict[tuple[str, tuple[int, ...]], int] = {}

    @classmethod
    def from_names(cls, gene_names):
        # Dict construction intentionally selects the last duplicate gene.
        return cls({str(g): i for i, g in enumerate(np.asarray(gene_names))})

    def _term(self, kind, rows=()):
        key = kind, tuple(rows)
        if key not in self._term_ids:
            self._term_ids[key] = len(self.terms)
            self.terms.append((kind, np.asarray(rows, dtype=np.intp)))
        return self._term_ids[key]

    def _rows(self, genes):
        return tuple(self.index[g] for g in genes if g and g in self.index)

    @staticmethod
    def _vector(term_ids, *, replace_nan=False):
        positions: dict[int, list[int]] = {}
        for i, term_id in enumerate(term_ids):
            positions.setdefault(term_id, []).append(i)
        return _VectorPlan(
            len(term_ids),
            tuple((term_id, np.asarray(pos, dtype=np.intp)) for term_id, pos in positions.items()),
            replace_nan=replace_nan,
        )

    def complexes(self, names, subunits):
        terms = []
        for name in names:
            rows = self._rows(subunits.get(str(name), []))
            terms.append(self._term("complex", rows) if rows else self._term("one"))
        return self._vector(terms)

    def lr(self, names, subunits):
        terms = []
        for gene in np.asarray(names):
            name = str(gene)
            if name in self.index:
                term_id = self._term("single", (self.index[name],))
            elif subunits:
                rows = self._rows(subunits.get(name, []))
                term_id = self._term("complex", rows) if rows else self._term("one")
            else:
                term_id = self._term("missing")
            terms.append(term_id)
        return self._vector(terms, replace_nan=True)

    def cofactors(self, names, cofactor_genes, *, kind):
        terms = []
        for name in np.asarray(names, dtype=object):
            name = str(name) if name is not None else ""
            rows = () if name in {"", "nan", "None"} else self._rows(cofactor_genes.get(name, []))
            terms.append(self._term(kind, rows) if rows else self._term("one"))
        return self._vector(terms)


def _evaluate_vector(data, resolver, vector, *, kh=0.5, n=1.0):
    return vector.evaluate(
        np.asarray(data, dtype=np.float64), resolver.terms, {}, kh=kh, n=n
    )


class _ExpressionPlan:
    """Reusable expression lookup for ``commun_prob``.

    ``gene_rows`` selects the required rows of the original expression matrix.
    ``evaluate`` accepts group means in exactly that selected row order and
    returns ligand, adjusted receptor, agonist, and antagonist matrices.
    Numeric values are cached only within a call, never across permutations.
    """

    def __init__(
        self,
        gene_names,
        ligand_genes,
        receptor_genes,
        *,
        complex_subunits=None,
        co_a=None,
        co_i=None,
        agonists=None,
        antagonists=None,
        cofactor_genes=None,
        kh=0.5,
        n=1.0,
    ):
        resolver = _ExpressionResolver.from_names(gene_names)
        subunits = complex_subunits or {}
        cofactors = cofactor_genes or {}
        self._ligand = resolver.lr(ligand_genes, subunits)
        self._receptor = resolver.lr(receptor_genes, subunits)

        def optional(names, kind):
            if names is None:
                return None
            return resolver.cofactors(names, cofactors, kind=kind)

        self._co_a = optional(co_a, "coreceptor")
        self._co_i = optional(co_i, "coreceptor")
        self._agonist = optional(agonists, "agonist")
        self._antagonist = optional(antagonists, "antagonist")
        all_rows = [rows for _, rows in resolver.terms if rows.size]
        self.gene_rows = (
            np.unique(np.concatenate(all_rows)) if all_rows else np.empty(0, dtype=np.intp)
        )
        self._terms = tuple(
            (kind, np.searchsorted(self.gene_rows, rows)) for kind, rows in resolver.terms
        )
        self._kh = kh
        self._n = n

    def evaluate(self, data):
        array = np.asarray(data, dtype=np.float64)
        cache = {}

        def evaluate_vector(vector):
            if vector is None:
                return None
            return vector.evaluate(array, self._terms, cache, kh=self._kh, n=self._n)

        ligand = evaluate_vector(self._ligand)
        receptor = evaluate_vector(self._receptor)
        if self._co_a is not None:
            receptor = receptor * evaluate_vector(self._co_a)
        if self._co_i is not None:
            receptor = receptor / evaluate_vector(self._co_i)
        return ligand, receptor, evaluate_vector(self._agonist), evaluate_vector(self._antagonist)


def expr_complex(
    data: np.ndarray,
    gene_index: dict[str, int],
    complexes: list[str],
    complex_subunits: dict[str, list[str]],
) -> np.ndarray:
    """Geometric mean of subunits. ``data`` is genes × clusters."""
    resolver = _ExpressionResolver(gene_index)
    return _evaluate_vector(data, resolver, resolver.complexes(complexes, complex_subunits))


def expr_lr(
    data: np.ndarray,
    gene_names: np.ndarray,
    gene_lr: np.ndarray,
    complex_subunits: dict[str, list[str]] | None = None,
) -> np.ndarray:
    """``computeExpr_LR``: single-gene rows plus complex geometric means."""
    resolver = _ExpressionResolver.from_names(gene_names)
    return _evaluate_vector(data, resolver, resolver.lr(gene_lr, complex_subunits))


def expr_coreceptor(
    data: np.ndarray,
    gene_names: np.ndarray,
    cofactor_names: np.ndarray,
    cofactor_genes: dict[str, list[str]],
) -> np.ndarray:
    """``computeExpr_coreceptor``: 1, or ``1+x``, or ``∏(1+x)``."""
    resolver = _ExpressionResolver.from_names(gene_names)
    vector = resolver.cofactors(cofactor_names, cofactor_genes, kind="coreceptor")
    return _evaluate_vector(data, resolver, vector)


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
    return expr_modulators(
        data, gene_names, [agonist_name], cofactor_genes, kind="agonist", kh=kh, n=n
    )[0]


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
    return expr_modulators(
        data, gene_names, [antagonist_name], cofactor_genes, kind="antagonist", kh=kh, n=n
    )[0]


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
    resolver = _ExpressionResolver.from_names(gene_names)
    vector = resolver.cofactors(
        modulator_names, cofactor_genes, kind="agonist" if kind == "agonist" else "antagonist"
    )
    return _evaluate_vector(data, resolver, vector, kh=kh, n=n)
