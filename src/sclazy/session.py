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
from typing import Any

import numpy as np
from scipy import sparse

from .graph_stats import SharedCellGraph, weights_from_distances
from .jasmine import jasmine_from_ranks
from .vam_full import vam_full


def _ensure_subpackages_on_path() -> None:
    """Allow monorepo editable use even if subpackages were not individually installed."""
    import sys
    from pathlib import Path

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


def _extract_matrix(data: Any, layer: str | None = None) -> tuple[np.ndarray | sparse.spmatrix, list[str] | None, list[str] | None]:
    """Extract cells x genes matrix and optional cell/gene names from AnnData or array."""
    if hasattr(data, "X") and hasattr(data, "var_names") and hasattr(data, "obs_names"):
        mat = data.layers[layer] if layer is not None else data.X
        return mat, list(map(str, data.obs_names)), list(map(str, data.var_names))
    if sparse.issparse(data):
        return data, None, None
    arr = np.asarray(data, dtype=np.float64)
    if arr.ndim != 2:
        raise ValueError("data must be a 2D cells x genes matrix or an AnnData object")
    return arr, None, None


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
            "graph_builds": 0,
            "graph_reuses": 0,
        }

    def _get_dense_gxc(self) -> np.ndarray:
        if self._genes_x_cells is None:
            if sparse.issparse(self._cells_x_genes):
                self._genes_x_cells = np.asarray(
                    self._cells_x_genes.T.toarray(), dtype=np.float64
                )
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
        n = self.n_cells
        if sparse.issparse(mat):
            means = np.asarray(mat.mean(axis=0)).ravel().astype(np.float64)
            m2 = np.asarray(mat.power(2).sum(axis=0)).ravel().astype(np.float64)
            variances = np.maximum((m2 - n * means * means) / (n - 1.0), 0.0)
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
        from gsvafast import zscore_from_scaled

        sets = self._resolve_gene_sets(gene_sets)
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
    ) -> np.ndarray:
        """Seurat AddModuleScore (cells x sets), reusing shared gene means."""
        from addmodulescorefast import add_module_score

        sets = self._resolve_gene_sets(gene_sets)
        means, _, _ = self._get_moments(need_scaled=False)
        return add_module_score(
            self._get_dense_gxc().T, sets, nbin=nbin, ctrl=ctrl, seed=seed, gene_means=means
        )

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
        """JASMINE (cells x sets), reusing shared expression sort with O(1) rank shift."""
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
    ) -> dict[str, np.ndarray]:
        """Stream AUCell + ssGSEA + JASMINE in cell blocks, discarding each rank block immediately.

        Combines Operator C (blocking/streaming) and Operator D (intermediate reuse)
        so peak memory stays O(n_genes * sample_chunk) instead of O(n_genes * n_cells).
        """
        from aucellfast import AUCellPlan
        from cellworkflow.ranking import shared_expression_ranks
        from gsvafast import SSGSEAPlan

        sets = self._resolve_gene_sets(gene_sets)
        n_sets = len(sets)
        n_cells = self.n_cells
        n_genes = self.n_genes

        auc_plan = AUCellPlan(sets, n_genes, auc_threshold=auc_threshold)
        ssgsea_plan = SSGSEAPlan(sets, n_genes)

        auc_out = np.empty((n_cells, n_sets), dtype=np.float64)
        ssgsea_out = np.empty((n_sets, n_cells), dtype=np.float64)
        jas_mr = np.zeros((n_sets, n_cells), dtype=np.float64)
        jas_en = np.zeros((n_sets, n_cells), dtype=np.float64)

        mat = self._cells_x_genes
        is_sp = sparse.issparse(mat)
        mat_csr = mat.tocsr(copy=False) if is_sp else np.asarray(mat, dtype=np.float64)

        chunks = [(s, min(s + sample_chunk, n_cells)) for s in range(0, n_cells, sample_chunk)]
        workers = max(1, int(n_jobs))

        def _process_chunk(bounds: tuple[int, int]) -> None:
            start, stop = bounds
            block_cxg = mat_csr[start:stop].toarray() if is_sp else mat_csr[start:stop]
            block_gxc = np.ascontiguousarray(block_cxg.T, dtype=np.float64)
            shared = shared_expression_ranks(block_gxc, seed=seed)
            auc_out[start:stop] = auc_plan.score(shared.aucell.T, n_jobs=1)
            ssgsea_out[:, start:stop] = ssgsea_plan.score(
                shared.average, shared.descending_positions, alpha=alpha, normalize=False
            )
            jas_sub = jasmine_from_ranks(
                block_gxc, shared.average, sets, method=jasmine_method, block_size=stop - start
            )
            jas_mr[:, start:stop] = jas_sub["mean_rank"]
            jas_en[:, start:stop] = jas_sub["enrichment"]

        if workers <= 1 or len(chunks) <= 1:
            for b in chunks:
                _process_chunk(b)
        else:
            from concurrent.futures import ThreadPoolExecutor

            with ThreadPoolExecutor(max_workers=min(workers, len(chunks))) as pool:
                list(pool.map(_process_chunk, chunks))

        self.stats["rank_computes"] += 1
        self.stats["rank_reuses"] += 2

        if normalize_ssgsea:
            span = float(np.ptp(ssgsea_out))
            if span > 0 and np.isfinite(span):
                ssgsea_out /= span

        from .jasmine import _minmax_normalize_rows

        jas_scores = 0.5 * (_minmax_normalize_rows(jas_mr) + _minmax_normalize_rows(jas_en))
        return {
            "aucell": auc_out,
            "ssgsea": ssgsea_out.T,
            "jasmine": jas_scores.T,
        }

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
