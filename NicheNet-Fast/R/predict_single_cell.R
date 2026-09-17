#' Drop-in replacement for \code{nichenetr::predict_single_cell_ligand_activities}
#'
#' Per cell, genes with scaled expression \eqn{\ge} the 97.5\% quantile are
#' the positive class (nichenetr default). Ligand AUROC / AUPR / Pearson are
#' then scored as a (cells x ligands) batch.
#'
#' @param cell_ids Row names of \code{expression_scaled}.
#' @param expression_scaled Cells x genes numeric matrix.
#' @param ligand_target_matrix Targets x ligands.
#' @param potential_ligands Ligand columns to score.
#' @param single Must be \code{TRUE}.
#' @param backend \code{"auto"}, \code{"cpu"}, or \code{"gpu"}.
#' @param aupr_ties Collapse tied ligand scores exactly as ROCR. The default
#'   is \code{TRUE}; \code{FALSE} is an explicitly approximate faster GPU path.
#' @param ... Ignored.
#'
#' @return A data frame with columns \code{setting}, \code{test_ligand},
#'   \code{auroc}, \code{aupr}, \code{pearson}.
#' @export
predict_single_cell_ligand_activities <- function(
    cell_ids,
    expression_scaled,
    ligand_target_matrix,
    potential_ligands,
    single = TRUE,
    backend = c("auto", "cpu", "gpu"),
    aupr_ties = TRUE,
    ...) {
  if (!isTRUE(single)) {
    stop("nichenetfast only accelerates single=TRUE.")
  }
  cell_ids <- as.character(cell_ids)
  if (is.null(rownames(expression_scaled))) {
    stop("expression_scaled must have rownames (cell ids)")
  }
  if (is.null(colnames(expression_scaled))) {
    stop("expression_scaled must have colnames (genes)")
  }
  missing <- setdiff(cell_ids, rownames(expression_scaled))
  if (length(missing)) {
    stop("cell_ids not in rownames(expression_scaled)")
  }

  genes <- intersect(colnames(expression_scaled), rownames(ligand_target_matrix))
  ligs <- intersect(as.character(potential_ligands), colnames(ligand_target_matrix))
  if (length(genes) < 20L) {
    stop("too few shared genes between expression and ligand-target matrix")
  }
  if (length(ligs) == 0L) {
    stop("no potential_ligands overlap ligand_target_matrix columns")
  }

  expr <- expression_scaled[cell_ids, genes, drop = FALSE]
  X <- ligand_target_matrix[genes, ligs, drop = FALSE]
  Y <- .py()$activity$binarize_cells_quantile(expr, q = 0.975)
  backend <- .resolve_backend(backend, as.numeric(nrow(Y)) * length(X))
  scored <- .py()$activity$score_cells(
    X, Y, backend = backend, aupr_ties = isTRUE(aupr_ties)
  )

  n_cells <- length(cell_ids)
  n_ligs <- length(ligs)
  data.frame(
    setting = rep(cell_ids, each = n_ligs),
    test_ligand = rep(ligs, times = n_cells),
    auroc = as.numeric(t(scored$auroc)),
    aupr = as.numeric(t(scored$aupr)),
    pearson = as.numeric(t(scored$pearson)),
    stringsAsFactors = FALSE
  )
}
