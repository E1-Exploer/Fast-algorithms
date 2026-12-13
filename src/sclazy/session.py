"""Unified scLazy Session: explicit, exact-equivalent intermediate sharing for AnnData and arrays.

A Session binds to one fixed cell x gene expression matrix (or AnnData + layer)
and lazily computes and reuses three compatible intermediate families:
1. Gene moments (mean, sample variance, z-standardized expression):
   shared across AddModuleScore, GSVA z-score/PLAGE, VAM (full), Hotspot, and Moran's I.
2. Expression rankings (single sort -> exact per-method tie conventions):
   shared across AUCell, GSVA ssGSEA, singscore, VIPER/aREA, and JASMINE.
3. Cell-neighborhood graph (CSR weights, degrees, Cliff-Ord S0/S1/S2):
   shared across VISION consistency, Hotspot autocorrelation, and Moran's I.
"""

from __future__ import annotations

from collections.abc import Sequence
from contextlib import ExitStack
from pathlib import Path
from tempfile import NamedTemporaryFile
from typing import Any

import numpy as np
from scipy import sparse

from .graph_stats import SharedCellGraph, weights_from_distances
from .jasmine import _build_membership_csr, _jasmine_block, jasmine_from_ranks
from .vam_full import vam_full


def _ensure_subpackages_on_path() -> None:
    """Allow monorepo editable use even if subpackages were not individually installed."""
    import sys

    root = Path(__file__).resolve().parents[2]
    for sub in (
        "AUCell-Fast/src",
        "AddModuleScore-Fast/src",
        "GSVA-Fast/src",
        "singscore-Fast/src",
        "VAM-Fast/src",
        "VIPER-Fast/src",
        "VISION-Fast/src",
        "CisTarget-Fast/src",
        "scTenifoldNet-Fast/src",
        "scTenifoldKnk-Fast/src",
        "CellWorkflow/src",
    ):
        cand = root / sub
        if cand.is_dir() and str(cand) not in sys.path:
            sys.path.insert(0, str(cand))


_ensure_subpackages_on_path()


def _is_backed(mat: Any) -> bool:
    return (hasattr(mat, "shape") and hasattr(mat, "__getitem__")
            and not isinstance(mat, np.ndarray) and not sparse.issparse(mat))


def _slice_dense_chunk(mat, start, stop) -> np.ndarray:
    from gsvafast.gsva import _row_block

    part = _row_block(mat, start, stop)
    if sparse.issparse(part):
        part = part.toarray()
    return np.asarray(part, dtype=np.float64)


def _score_buffer(directory, name, shape, dtype, cleanup):
    if directory is None:
        return np.empty(shape, dtype=dtype)
    # Unique paths keep repeated calls in one directory independent.
    with NamedTemporaryFile(dir=directory, prefix=f"{name}-", suffix=".dat", delete=False) as file:
        path = Path(file.name)
    cleanup.callback(path.unlink)
    array = np.memmap(path, mode="w+", shape=shape, dtype=dtype)
    cleanup.callback(array._mmap.close)
    return array


def _extract_matrix(data: Any, layer: str | None = None) -> tuple[Any, list[str] | None, list[str] | None]:
    """Extract cells x genes matrix and optional cell/gene names from AnnData or array."""
    if hasattr(data, "X") and hasattr(data, "var_names") and hasattr(data, "obs_names"):
        mat = data.layers[layer] if layer is not None else data.X
        return mat, list(map(str, data.obs_names)), list(map(str, data.var_names))
    if sparse.issparse(data) or _is_backed(data):
        return data, None, None
    return np.asarray(data, dtype=np.float64), None, None


class Session:
    """Lazy, exact-equivalent shared-intermediate session for single-cell analysis.

    Parameters
    ----------
    data : AnnData or 2D array/sparse matrix (cells x genes).
    layer : optional AnnData layer name.
    graph : optional pre-built SharedCellGraph (or pass indices/weights via ``set_graph``).
    """

    def __init__(
        self,
        data: Any,
        *,
        layer: str | None = None,
        graph: SharedCellGraph | None = None,
    ) -> None:
        mat, cell_names, gene_names = _extract_matrix(data, layer=layer)
        if len(mat.shape) != 2:
            raise ValueError("data must be a 2D cells x genes matrix or an AnnData object")
        if sparse.issparse(mat):
            mat = mat.tocsr(copy=False)
        self._cells_x_genes = mat
        self._genes_x_cells: np.ndarray | None = None
        self.cell_names = cell_names
        self.gene_names = gene_names
        self.gene_to_idx = (
            {g: i for i, g in enumerate(gene_names)} if gene_names is not None else None
        )
        self.n_cells, self.n_genes = int(mat.shape[0]), int(mat.shape[1])

        # Cached intermediates
        self._means: np.ndarray | None = None
        self._variances: np.ndarray | None = None
        self._scaled_gxc: np.ndarray | None = None
        self._ranks_cache: dict[int | None, Any] = {}
        self._min_ranks_gxc: np.ndarray | None = None
        self._graph: SharedCellGraph | None = graph

        # Transparent counters for verification & benchmarking
        self.stats: dict[str, int] = {
            "moment_computes": 0,
            "moment_reuses": 0,
            "rank_computes": 0,
            "rank_reuses": 0,
            "expression_vectors_sorted": 0,
            "graph_builds": 0,
            "graph_reuses": 0,
        }

    def _get_dense_gxc(self) -> np.ndarray:
        if self._genes_x_cells is None:
            if sparse.issparse(self._cells_x_genes):
                self._genes_x_cells = np.asarray(
                    self._cells_x_genes.T.toarray(), dtype=np.float64
                )
            elif _is_backed(self._cells_x_genes):
                gxc = np.empty((self.n_genes, self.n_cells))
                for start in range(0, self.n_cells, 1024):
                    stop = min(start + 1024, self.n_cells)
                    gxc[:, start:stop] = _slice_dense_chunk(self._cells_x_genes, start, stop).T
                self._genes_x_cells = gxc
            else:
                self._genes_x_cells = np.ascontiguousarray(
                    np.asarray(self._cells_x_genes, dtype=np.float64).T
                )
        return self._genes_x_cells

    def _resolve_gene_sets(self, gene_sets: Sequence[Sequence[int | str]]) -> list[list[int]]:
        resolved: list[list[int]] = []
        for gset in gene_sets:
            items = list(gset)
            if not items:
                raise ValueError("gene sets must be non-empty")
            if isinstance(items[0], str):
                if self.gene_to_idx is None:
                    raise ValueError("string gene names require AnnData input with var_names")
                idx = [self.gene_to_idx[g] for g in items if g in self.gene_to_idx]
                if not idx:
                    raise ValueError("gene set has no overlap with session gene_names")
                resolved.append(idx)
            else:
                resolved.append([int(i) for i in items])
        return resolved

    # ------------------------------------------------------------------
    # Intermediate 1: Shared gene moments (means, sample variances, z-scaled)
    # ------------------------------------------------------------------
    def _get_moments(self, *, need_scaled: bool = False) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
        if self._means is not None and self._variances is not None:
            if not need_scaled or self._scaled_gxc is not None:
                self.stats["moment_reuses"] += 1
                return self._means, self._variances, self._scaled_gxc
            # Only materialize scaled matrix when a consumer actually reads it
            gxc = self._get_dense_gxc()
            sd = np.sqrt(self._variances)
            scaled = np.zeros_like(gxc, dtype=np.float64)
            nz = sd > 0.0
            scaled[nz] = (gxc[nz] - self._means[nz, None]) / sd[nz, None]
            self._scaled_gxc = scaled
            self.stats["moment_reuses"] += 1
            return self._means, self._variances, self._scaled_gxc

        if need_scaled:
            from gsvafast import prepare_gene_scaling

            gxc = self._get_dense_gxc()
            means, variances, scaled = prepare_gene_scaling(gxc)
            self._means = means
            self._variances = variances
            self._scaled_gxc = scaled
            self.stats["moment_computes"] += 1
            return self._means, self._variances, self._scaled_gxc

        # Lazy path: compute ONLY means and sample variances directly on cells x genes
        mat = self._cells_x_genes
        if sparse.issparse(mat) or _is_backed(mat):
            from gsvafast.gsva import _gene_moments

            means, variances = _gene_moments(mat, 1024)
        else:
            arr = np.asarray(mat, dtype=np.float64)
            means = arr.mean(axis=0)
            variances = arr.var(axis=0, ddof=1)
        self._means = means
        self._variances = variances
        self.stats["moment_computes"] += 1
        return self._means, self._variances, None

    # ------------------------------------------------------------------
    # Intermediate 2: Shared expression ranks (single sort -> per-method tie rules)
    # ------------------------------------------------------------------
    def _get_ranks(self, *, seed: int | None = 21):
        if seed in self._ranks_cache:
            self.stats["rank_reuses"] += 1
            return self._ranks_cache[seed]

        from cellworkflow.ranking import shared_expression_ranks

        gxc = self._get_dense_gxc()
        shared = shared_expression_ranks(gxc, seed=seed)
        self.stats["expression_vectors_sorted"] = self.stats.get("expression_vectors_sorted", 0) + self.n_cells
        self._ranks_cache[seed] = shared
        self.stats["rank_computes"] += 1
        return shared

    # ------------------------------------------------------------------
    # Intermediate 3: Shared cell-neighborhood graph
    # ------------------------------------------------------------------
    def set_graph(
        self,
        *,
        indices: np.ndarray | None = None,
        weights: np.ndarray | None = None,
        distances: np.ndarray | None = None,
        sparse_matrix: sparse.spmatrix | None = None,
    ) -> SharedCellGraph:
        if sparse_matrix is not None:
            self._graph = SharedCellGraph.from_sparse(sparse_matrix)
        elif indices is not None:
            if weights is None:
                if distances is None:
                    raise ValueError("provide weights or distances with indices")
                weights = weights_from_distances(distances)
            self._graph = SharedCellGraph.from_neighbors(indices, weights)
        else:
            raise ValueError("provide either sparse_matrix or (indices, weights/distances)")
        self.stats["graph_builds"] += 1
        return self._graph

    def _require_graph(self) -> SharedCellGraph:
        if self._graph is None:
            raise RuntimeError("No cell graph attached. Call session.set_graph(...) first.")
        self.stats["graph_reuses"] += 1
        return self._graph

    # ------------------------------------------------------------------
    # Family A: Gene-moment consumers
    # ------------------------------------------------------------------
    def gsva_zscore(self, gene_sets: Sequence[Sequence[int | str]]) -> np.ndarray:
        """GSVA z-score (cells x sets), reusing shared standardized expression."""
        from gsvafast import zscore_from_scaled, zscore_sparse

        sets = self._resolve_gene_sets(gene_sets)
        mat = self._cells_x_genes
        if self._scaled_gxc is None and (sparse.issparse(mat) or _is_backed(mat)):
            means, variances, _ = self._get_moments(need_scaled=False)
            return zscore_sparse(mat, sets, gene_means=means, gene_variances=variances,
                                 block_size=1024)
        _, _, scaled = self._get_moments(need_scaled=True)
        return zscore_from_scaled(scaled, sets).T

    def gsva_plage(self, gene_sets: Sequence[Sequence[int | str]]) -> np.ndarray:
        """GSVA PLAGE (cells x sets), reusing shared standardized expression."""
        from gsvafast import plage_from_scaled

        sets = self._resolve_gene_sets(gene_sets)
        _, _, scaled = self._get_moments(need_scaled=True)
        return plage_from_scaled(scaled, sets).T

    def add_module_score(
        self,
        gene_sets: Sequence[Sequence[int | str]],
        *,
        nbin: int = 24,
        ctrl: int = 50,
        seed: int = 1,
        control_indices: Sequence[Sequence[int]] | None = None,
    ) -> np.ndarray:
        """Seurat AddModuleScore (cells x sets), reusing shared gene means."""
        from addmodulescorefast import prepare_module_score
        from gsvafast.gsva import _row_block

        sets = self._resolve_gene_sets(gene_sets)
        means, _, _ = self._get_moments(need_scaled=False)
        mat = self._cells_x_genes
        plan = prepare_module_score(mat, sets, nbin=nbin, ctrl=ctrl, seed=seed,
                                    gene_means=means, control_indices=control_indices)
        if sparse.issparse(mat) or _is_backed(mat):
            scores = np.empty((self.n_cells, len(sets)))
            for start in range(0, self.n_cells, 1024):
                stop = min(start + 1024, self.n_cells)
                scores[start:stop] = plan.score(_row_block(mat, start, stop))
            return scores
        return plan.score(mat)

    def vam(
        self,
        gene_sets: Sequence[Sequence[int | str]],
        *,
        center: bool = False,
        gamma: bool = True,
        n_null_perms: int = 1,
        seed: int = 21,
        block_size: int = 256,
    ) -> dict[str, np.ndarray]:
        """Complete VAM (distances + Gamma CDF & p-values), reusing shared moments."""
        sets = self._resolve_gene_sets(gene_sets)
        means, variances, _ = self._get_moments(need_scaled=False)
        gxc = self._get_dense_gxc()
        v = variances.copy()
        v[np.ptp(gxc, axis=1) == 0] = 0.0
        return vam_full(
            gxc.T,
            sets,
            center=center,
            gamma=gamma,
            n_null_perms=n_null_perms,
            seed=seed,
            block_size=block_size,
            gene_means=means,
            gene_variances=v,
        )

    # ------------------------------------------------------------------
    # Family B: Shared-ranking consumers
    # ------------------------------------------------------------------
    def aucell(
        self,
        gene_sets: Sequence[Sequence[int | str]],
        *,
        seed: int | None = 21,
        auc_threshold: float = 0.05,
        n_jobs: int = 1,
    ) -> np.ndarray:
        """AUCell recovery AUC (cells x sets), reusing shared expression sort."""
        from aucellfast import AUCellPlan

        sets = self._resolve_gene_sets(gene_sets)
        shared = self._get_ranks(seed=seed)
        plan = AUCellPlan(sets, self.n_genes, auc_threshold=auc_threshold)
        return plan.score(shared.aucell.T, n_jobs=n_jobs)

    def ssgsea(
        self,
        gene_sets: Sequence[Sequence[int | str]],
        *,
        alpha: float = 0.25,
        normalize: bool = True,
        seed: int | None = 21,
    ) -> np.ndarray:
        """GSVA ssGSEA (cells x sets), reusing shared expression sort."""
        from gsvafast import SSGSEAPlan

        sets = self._resolve_gene_sets(gene_sets)
        shared = self._get_ranks(seed=seed)
        plan = SSGSEAPlan(sets, self.n_genes)
        return plan.score(
            shared.average, shared.descending_positions, alpha=alpha, normalize=normalize
        ).T

    def jasmine(
        self,
        gene_sets: Sequence[Sequence[int | str]],
        *,
        method: str = "oddsratio",
        seed: int | None = 21,
        block_size: int = 256,
    ) -> dict[str, np.ndarray]:
        """JASMINE (cells x sets), reusing shared ranks on nonnegative blocks."""
        sets = self._resolve_gene_sets(gene_sets)
        shared = self._get_ranks(seed=seed)
        res = jasmine_from_ranks(
            self._get_dense_gxc(),
            shared.average,
            sets,
            method=method,
            block_size=block_size,
        )
        return {k: v.T for k, v in res.items()}

    def viper_area(
        self,
        area_plan: Any,
        *,
        seed: int | None = 21,
        block_size: int = 256,
        method: str = "auto",
    ) -> dict[str, np.ndarray]:
        """VIPER aREA (ES & NES, cells x regulons), reusing shared average ranks."""
        shared = self._get_ranks(seed=seed)
        area = area_plan.score_from_ranks(shared.average, block_size=block_size, method=method)
        return {"es": area.es.T, "nes": area.nes.T}

    def singscore(
        self,
        up_sets: Sequence[Sequence[int | str]],
        down_sets: Sequence[Sequence[int | str]] | None = None,
        *,
        center: bool = True,
    ) -> dict[str, np.ndarray]:
        """singscore (cells x sets), caching min-tie ranks across calls."""
        from singscorefast.score import _score_matrix, rank_genes

        ups = [np.asarray(s, dtype=np.intp) for s in self._resolve_gene_sets(up_sets)]
        downs = (
            None
            if down_sets is None
            else [np.asarray(s, dtype=np.intp) for s in self._resolve_gene_sets(down_sets)]
        )
        if self._min_ranks_gxc is None:
            self._min_ranks_gxc = rank_genes(self._get_dense_gxc())
            self.stats["rank_computes"] += 1
        else:
            self.stats["rank_reuses"] += 1
        res = _score_matrix(self._min_ranks_gxc, ups, downs, center=center, batch=True)
        return {k: v.T for k, v in res.items()}

    # ------------------------------------------------------------------
    # Family C: Shared cell-graph consumers
    # ------------------------------------------------------------------
    def vision_consistency(
        self, scores: np.ndarray, *, rank_scores: bool = True, block_size: int = 64
    ) -> np.ndarray:
        """VISION 1 - Geary's C consistency on the shared cell graph."""
        graph = self._require_graph()
        return graph.vision_consistency(scores, rank_scores=rank_scores, block_size=block_size)

    def hotspot(self, *, block_size: int = 256) -> dict[str, np.ndarray]:
        """Hotspot local autocorrelation across all genes, reusing graph & moments."""
        graph = self._require_graph()
        means, variances, _ = self._get_moments(need_scaled=False)
        return graph.hotspot_autocorrelation(
            self._cells_x_genes,
            feature_means=means,
            feature_variances=variances,
            block_size=block_size,
        )

    def morans_i(self, *, block_size: int = 256) -> dict[str, np.ndarray]:
        """Cliff-Ord Moran's I across all genes, reusing graph & gene means."""
        graph = self._require_graph()
        means, _, _ = self._get_moments(need_scaled=False)
        return graph.morans_i(
            self._cells_x_genes, feature_means=means, block_size=block_size
        )

    # ------------------------------------------------------------------
    # Streaming batch execution (Operator C + D: fast AND low peak memory)
    # ------------------------------------------------------------------
    def run_rank_family(
        self,
        gene_sets: Sequence[Sequence[int | str]],
        *,
        seed: int | None = 21,
        auc_threshold: float = 0.05,
        alpha: float = 0.25,
        normalize_ssgsea: bool = True,
        jasmine_method: str = "oddsratio",
        sample_chunk: int = 256,
        n_jobs: int = 1,
        area_plan: Any = None,
        area_method: str = "auto",
        memmap_dir: str | Path | None = None,
        out_dtype=np.float64,
    ) -> dict[str, np.ndarray]:
        """Stream AUCell, ssGSEA, JASMINE and optional aREA over shared cell ranks.

        Results are cells x sets (or regulons). With memmap_dir, each result
        owns a separate file accessible via its filename attribute. All
        reductions use float64 before casting to the requested floating dtype.
        expression_vectors_sorted counts full gene vectors in the shared sort.
        """
        from aucellfast import AUCellPlan
        from cellworkflow.ranking import _matrix_tail_shift_from_blocks, shared_expression_ranks
        from gsvafast import SSGSEAPlan

        if not isinstance(sample_chunk, (int, np.integer)) or sample_chunk < 1:
            raise ValueError("sample_chunk must be a positive integer")
        if jasmine_method not in ("oddsratio", "likelihood"):
            raise ValueError("jasmine_method must be 'oddsratio' or 'likelihood'")
        dtype = np.dtype(out_dtype)
        if dtype.kind != "f":
            raise ValueError("out_dtype must be a floating-point dtype")
        sets = self._resolve_gene_sets(gene_sets)
        n_cells, n_genes = self.n_cells, self.n_genes
        if not n_cells:
            raise ValueError("expression must contain at least one cell")
        auc_plan = AUCellPlan(sets, n_genes, auc_threshold=auc_threshold)
        ssgsea_plan = SSGSEAPlan(sets, n_genes)
        membership, set_sizes = _build_membership_csr(sets, n_genes)
        membership_t = membership.T.tocsr()
        mat = self._cells_x_genes
        chunks = [(s, min(s + sample_chunk, n_cells)) for s in range(0, n_cells, sample_chunk)]
        method = area_method
        shift = None
        widths = dict.fromkeys(("aucell", "ssgsea", "jasmine"), len(sets))
        if area_plan is not None:
            if (len(area_plan.genes) != n_genes or
                    (self.gene_names is not None and list(area_plan.genes) != self.gene_names)):
                raise ValueError("area_plan.genes must match the session gene axis and order")
            if method == "auto":
                method = "loop" if len(area_plan.targets) > 1000 else "matrix"
            if method not in ("loop", "matrix"):
                raise ValueError("area_method must be auto, matrix or loop")
            if method == "matrix" and area_plan.unsigned.nnz:
                blocks = (_slice_dense_chunk(mat, start, stop).T for start, stop in chunks)
                shift = _matrix_tail_shift_from_blocks(n_genes, blocks)
            widths.update(viper_es=len(area_plan.names), viper_nes=len(area_plan.names))

        directory = Path(memmap_dir) if memmap_dir is not None else None
        if directory is not None:
            directory.mkdir(parents=True, exist_ok=True)
        with ExitStack() as rollback, ExitStack() as scratch:
            result = {key: _score_buffer(directory, key, (n_cells, width), dtype, rollback)
                      for key, width in widths.items()}
            shape = (n_cells, len(sets))
            mr = result["jasmine"]
            ss = result["ssgsea"]
            if dtype != np.float64:
                mr = _score_buffer(directory, "mean-rank", shape, np.float64, scratch)
                if normalize_ssgsea:
                    ss = _score_buffer(directory, "ssgsea-raw", shape, np.float64, scratch)
            en = _score_buffer(directory, "enrichment", shape, np.float64, scratch)

            def _process_chunk(bounds: tuple[int, int]) -> None:
                start, stop = bounds
                block = np.ascontiguousarray(_slice_dense_chunk(mat, start, stop).T)
                shared = shared_expression_ranks(block, seed=seed)
                result["aucell"][start:stop] = auc_plan.score(shared.aucell.T, n_jobs=1)
                ss[start:stop] = ssgsea_plan.score(
                    shared.average, shared.descending_positions, alpha=alpha, normalize=False
                ).T
                mean_rank, enrichment = _jasmine_block(
                    block, shared.average, membership_t, set_sizes, jasmine_method
                )
                mr[start:stop] = mean_rank.T
                en[start:stop] = enrichment.T
                if area_plan is not None:
                    area = area_plan.score_from_ranks(shared.average, block_size=stop - start,
                                                      method=method, matrix_tail_shift=shift)
                    result["viper_es"][start:stop] = area.es.T
                    result["viper_nes"][start:stop] = area.nes.T

            workers = min(int(n_jobs), len(chunks))
            if workers <= 1:
                for bounds in chunks:
                    _process_chunk(bounds)
            else:
                from concurrent.futures import ThreadPoolExecutor

                with ThreadPoolExecutor(max_workers=workers) as pool:
                    list(pool.map(_process_chunk, chunks))

            if normalize_ssgsea:
                span = float(np.ptp(ss))
                if span <= 0 or not np.isfinite(span):
                    span = 1.0
                for start, stop in chunks:
                    np.divide(ss[start:stop], span, out=result["ssgsea"][start:stop])

            mr_min, en_min = mr.min(axis=0), en.min(axis=0)
            mr_span, en_span = mr.max(axis=0) - mr_min, en.max(axis=0) - en_min
            mr_span[mr_span == 0] = 1
            en_span[en_span == 0] = 1
            for start, stop in chunks:
                norm_mr = (mr[start:stop] - mr_min) / mr_span
                norm_en = (en[start:stop] - en_min) / en_span
                result["jasmine"][start:stop] = 0.5 * (norm_mr + norm_en)

            if directory is not None:
                for array in result.values():
                    array.flush()
            rollback.pop_all()

        self.stats["rank_computes"] += 1
        self.stats["rank_reuses"] += 2 + int(area_plan is not None)
        self.stats["expression_vectors_sorted"] = self.stats.get("expression_vectors_sorted", 0) + n_cells
        return result

    def run_moment_family(
        self,
        gene_sets: Sequence[Sequence[int | str]],
        *,
        nbin: int = 24,
        ctrl: int = 50,
        seed: int = 1,
        vam_gamma: bool = True,
        vam_seed: int = 21,
    ) -> dict[str, Any]:
        """Run GSVA z-score + PLAGE + AddModuleScore + VAM (full), releasing scaled matrix immediately."""
        z = self.gsva_zscore(gene_sets)
        p = self.gsva_plage(gene_sets)
        # Release the full standardized matrix once its two consumers finish
        self._scaled_gxc = None
        ams = self.add_module_score(gene_sets, nbin=nbin, ctrl=ctrl, seed=seed)
        vam_res = self.vam(gene_sets, gamma=vam_gamma, seed=vam_seed)
        return {
            "gsva_zscore": z,
            "gsva_plage": p,
            "add_module_score": ams,
            "vam": vam_res,
        }
