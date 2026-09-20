"""Independent implementation of the finite, unweighted R aREA formulas.

Expression orientation is genes x cells. Average ties and the R matrix/loop
tail-shift distinction are preserved. R's optional observation weights and NA
handling are deliberately not implemented.
"""
from dataclasses import dataclass
from typing import Mapping, Sequence

import numpy as np
from scipy import sparse
from scipy.special import ndtri
from scipy.stats import rankdata


@dataclass(frozen=True)
class Regulon:
    targets: Sequence[str]
    mode: Sequence[float]
    likelihood: Sequence[float]


@dataclass(frozen=True)
class AreaResult:
    es: np.ndarray
    nes: np.ndarray
    names: tuple[str, ...]
    method: str


class AreaPlan:
    """Compile named regulons once, then score matrices in fixed gene order.

    Network preparation costs O(number of edges), not genes x regulons.
    Ranking storage is O(genes x block_size), not genes x all cells.
    """

    def __init__(self, genes: Sequence[str], regulons: Mapping[str, Regulon],
                 minsize: int = 20):
        self.genes = tuple(map(str, genes))
        if not self.genes or len(set(self.genes)) != len(self.genes):
            raise ValueError("genes must be nonempty and unique")
        if minsize < 1:
            raise ValueError("minsize must be positive")
        lookup = {g: i for i, g in enumerate(self.genes)}
        rows, cols, signed, unsigned, scales, names = [], [], [], [], [], []
        for name, reg in regulons.items():
            targets = tuple(map(str, reg.targets))
            mode = np.asarray(reg.mode, dtype=np.float64)
            weight = np.asarray(reg.likelihood, dtype=np.float64)
            if (mode.shape != (len(targets),) or weight.shape != mode.shape
                    or len(set(targets)) != len(targets)):
                raise ValueError(f"{name}: targets must be unique and arrays aligned")
            if (not np.isfinite(mode).all() or (np.abs(mode) > 1).any()
                    or not np.isfinite(weight).all() or (weight < 0).any()):
                raise ValueError(f"{name}: invalid mode or likelihood")
            keep = np.array([g in lookup for g in targets])
            if keep.sum() < minsize:
                continue
            indices = [lookup[g] for g in targets if g in lookup]
            mode, weight = mode[keep], weight[keep]
            if weight.max() == 0:
                raise ValueError(f"{name}: matched likelihoods cannot all be zero")
            # Match R's max-normalization before computing the NES factor.
            weight = weight / weight.max()
            scales.append(np.linalg.norm(weight))
            weight = weight / weight.sum()
            rows.extend([len(names)] * len(indices))
            cols.extend(indices)
            signed.extend(mode * weight)
            unsigned.extend((1 - np.abs(mode)) * weight)
            names.append(str(name))
        if not names:
            raise ValueError("no regulons remain after matching and minsize filtering")
        self.names = tuple(names)
        self.scales = np.asarray(scales)
        self.targets = np.unique(cols)
        # Restrict normal transforms to the union of targets. The rank universe
        # remains ALL genes, including genes absent from the network.
        target_columns = np.searchsorted(self.targets, cols)
        shape = (len(names), len(self.targets))
        self.signed = sparse.csr_matrix((signed, (rows, target_columns)), shape=shape)
        self.unsigned = sparse.csr_matrix((unsigned, (rows, target_columns)), shape=shape)
        self.signed.eliminate_zeros()
        self.unsigned.eliminate_zeros()

    @property
    def network_bytes(self):
        return int(sum(a.nbytes for m in (self.signed, self.unsigned)
                       for a in (m.data, m.indices, m.indptr))
                   + self.targets.nbytes + self.scales.nbytes)

    @staticmethod
    def _block(expression, start, end):
        part = expression[:, start:end]
        if sparse.issparse(part):
            part = part.toarray()
        part = np.asarray(part, dtype=np.float64)
        if not np.isfinite(part).all():
            raise ValueError("expression must be finite; missing-value aREA is unsupported")
        return part

    def score(self, expression, *, block_size: int = 64, method: str = "auto"):
        """Return regulons x cells ES/NES, using R's auto/matrix/loop semantics.

        'auto' follows R: loop when the target union exceeds 1000 genes.
        'loop' uses a separate tail shift for every cell; 'matrix' uses one
        global shift. They can differ with tied expression extrema.
        """
        if (not hasattr(expression, "shape") or len(expression.shape) != 2
                or expression.shape[0] != len(self.genes) or expression.shape[1] < 1):
            raise ValueError("expression must be genes x cells in the plan's gene order")
        if not isinstance(block_size, (int, np.integer)) or block_size < 1:
            raise ValueError("block_size must be a positive integer")
        if method not in ("auto", "matrix", "loop"):
            raise ValueError("method must be auto, matrix or loop")
        if method == "auto":
            method = "loop" if len(self.targets) > 1000 else "matrix"
        if sparse.issparse(expression):
            expression = expression.tocsc(copy=False)
        ngenes, ncells = expression.shape
        es = np.empty((len(self.names), ncells), dtype=np.float64)
        global_shift = None
        needs_unsigned = self.unsigned.nnz > 0
        if method == "matrix" and needs_unsigned:
            # Global maximum absolute fractional rank is determined by the
            # smallest tied group at either expression extreme. No full-rank
            # matrix or second sorting pass is needed to find it.
            extreme_ties = ngenes
            for start in range(0, ncells, block_size):
                part = self._block(expression, start, start + block_size)
                low = (part == part.min(axis=0)).sum(axis=0).min()
                high = (part == part.max(axis=0)).sum(axis=0).min()
                extreme_ties = min(extreme_ties, int(low), int(high))
            max_tail = 2 * abs((extreme_ties + 1) / (2 * (ngenes + 1)) - .5)
            global_shift = (1 - max_tail) / 2
        for start in range(0, ncells, block_size):
            end = min(start + block_size, ncells)
            part = self._block(expression, start, end)
            ranks = rankdata(part, axis=0, method="average") / (ngenes + 1)
            if global_shift is None and needs_unsigned:
                tail_max = np.maximum(abs(ranks.min(axis=0) - .5),
                                      abs(ranks.max(axis=0) - .5)) * 2
                shift = (1 - tail_max) / 2
            else:
                shift = global_shift
            selected = ranks[self.targets]
            del ranks
            two_tail = ndtri(selected)
            directed = self.signed @ two_tail
            if needs_unsigned:
                one_tail = ndtri(abs(selected - .5) * 2 + shift)
                undirected = self.unsigned @ one_tail
            else:
                undirected = 0
            sign = np.where(directed == 0, 1, np.sign(directed))
            es[:, start:end] = (abs(directed) + np.maximum(undirected, 0)) * sign
        return AreaResult(es, es * self.scales[:, None], self.names, method)

    def score_from_ranks(self, average_ranks, *, block_size: int = 64,
                         method: str = "auto", matrix_tail_shift=None):
        """Score precomputed 1-based ascending average ranks, genes x cells.

        The ranks must cover every gene in this plan, in the same order;
        ranking just the target union changes aREA. This entry point does
        not sort. ``matrix_tail_shift`` lets a streaming caller supply the
        tail shift from its complete matrix, preserving R's matrix method
        across blocks. Without it the shift is computed over these ranks.
        """
        ranks = np.asarray(average_ranks, dtype=np.float64)
        if (ranks.ndim != 2 or ranks.shape[0] != len(self.genes)
                or ranks.shape[1] < 1):
            raise ValueError("ranks must be genes x cells in the plan's gene order")
        if (not np.isfinite(ranks).all() or (ranks < 1).any()
                or (ranks > len(self.genes)).any()):
            raise ValueError("average ranks must be finite and between 1 and n_genes")
        if not isinstance(block_size, (int, np.integer)) or block_size < 1:
            raise ValueError("block_size must be a positive integer")
        if method not in ("auto", "matrix", "loop"):
            raise ValueError("method must be auto, matrix or loop")
        if method == "auto":
            method = "loop" if len(self.targets) > 1000 else "matrix"
        if matrix_tail_shift is not None:
            if (method != "matrix" or not np.isfinite(matrix_tail_shift)
                    or not 0 < matrix_tail_shift <= .5):
                raise ValueError("matrix_tail_shift requires matrix method and (0, .5]")
        ngenes, ncells = ranks.shape
        needs_unsigned = self.unsigned.nnz > 0
        shift = matrix_tail_shift
        if method == "matrix" and needs_unsigned and shift is None:
            tail_max = 2 * max(abs(ranks.min() / (ngenes + 1) - .5),
                               abs(ranks.max() / (ngenes + 1) - .5))
            shift = (1 - tail_max) / 2
        es = np.empty((len(self.names), ncells), dtype=np.float64)
        for start in range(0, ncells, block_size):
            end = min(start + block_size, ncells)
            part = ranks[:, start:end]
            if method == "loop" and needs_unsigned:
                tail_max = np.maximum(abs(part.min(axis=0) / (ngenes + 1) - .5),
                                      abs(part.max(axis=0) / (ngenes + 1) - .5)) * 2
                shift = (1 - tail_max) / 2
            selected = part[self.targets] / (ngenes + 1)
            directed = self.signed @ ndtri(selected)
            if needs_unsigned:
                undirected = self.unsigned @ ndtri(abs(selected - .5) * 2 + shift)
            else:
                undirected = 0
            sign = np.where(directed == 0, 1, np.sign(directed))
            es[:, start:end] = (abs(directed) + np.maximum(undirected, 0)) * sign
        return AreaResult(es, es * self.scales[:, None], self.names, method)
