#' Batched personalized PageRank
#'
#' Matches \code{igraph::page_rank(algo = "prpack", directed = TRUE,
#' personalized = E, damping = delta)} in the large-iteration limit.
#' Dangling nodes teleport according to the personalization vector.
#'
#' @param adj Square sparse or dense adjacency; \code{adj[i, j]} is the
#'   weight of the directed edge \code{i -> j}.
#' @param seeds Matrix \code{n x n_seeds} (columns are personalization vectors).
#' @param damping igraph \code{damping} (nichenetr default 0.5).
#' @param tol Convergence tolerance.
#' @param max_iter Maximum power iterations.
#' @param backend \code{"auto"}, \code{"cpu"}, or \code{"gpu"}.
#'
#' @return Numeric matrix \code{n_seeds x n} (rows sum to 1).
#' @export
ppr_batch <- function(adj, seeds, damping = 0.5, tol = 1e-12,
                      max_iter = 200L, backend = c("auto", "cpu", "gpu")) {
  n <- nrow(adj)
  n_seeds <- if (is.null(dim(seeds))) 1L else ncol(seeds)
  n_elem <- as.numeric(n) * as.numeric(n) * as.numeric(n_seeds)
  backend <- .resolve_backend(backend, n_elem)
  .py()$ppr$ppr_batch(
    adj,
    seeds,
    damping = damping,
    tol = tol,
    max_iter = as.integer(max_iter),
    backend = backend
  )
}
