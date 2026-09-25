#' Drop-in replacement for \code{nichenetr::predict_ligand_activities}
#'
#' Computes Wilcoxon AUROC, trapezoidal AUPR, AUPR-corrected and Pearson
#' for every ligand column. Only the default \code{single = TRUE} path is
#' accelerated. \code{single = FALSE} fits one classification forest on the
#' ligand columns and returns MeanDecreaseGini and MeanDecreaseAccuracy.
#'
#' @param geneset Character vector of receiver genes of interest.
#' @param background_expressed_genes Background gene universe.
#' @param ligand_target_matrix Dense matrix, targets x ligands
#'   (nichenetr layout: rownames are targets, colnames are ligands).
#' @param potential_ligands Ligand column names to score.
#' @param single \code{TRUE} scores each ligand separately. \code{FALSE} fits
#'   the multi-ligand random forest (\code{ntrees}, \code{mtry} exponent, \code{seed}).
#' @param backend \code{"auto"}, \code{"cpu"}, or \code{"gpu"}.
#' @param ... Ignored (nichenetr compatibility).
#'
#' @return A data frame with columns \code{test_ligand}, \code{auroc},
#'   \code{aupr}, \code{aupr_corrected}, \code{pearson}.
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' genes <- paste0("g", 1:200)
#' ligs <- paste0("L", 1:4)
#' ltm <- matrix(rexp(200 * 4), 200, 4, dimnames = list(genes, ligs))
#' predict_ligand_activities(
#'   geneset = genes[1:30],
#'   background_expressed_genes = genes,
#'   ligand_target_matrix = ltm,
#'   potential_ligands = ligs,
#'   backend = "cpu"
#' )
#' }
#' @export
predict_ligand_activities <- function(
    geneset,
    background_expressed_genes,
    ligand_target_matrix,
    potential_ligands,
    single = TRUE,
    backend = c("auto", "cpu", "gpu"),
    ntrees = 1000,
    mtry = 2,
    seed = 1,
    ...) {
  if (!isTRUE(single)) {
    prepared <- .prepare_ltm(geneset, background_expressed_genes,
                             ligand_target_matrix, potential_ligands)
    scored <- .py()$rf$multi_ligand_importances(
      prepared$X, prepared$y,
      n_trees = as.integer(ntrees),
      mtry = as.integer(mtry),
      seed = as.integer(seed)
    )
    return(data.frame(
      test_ligand = prepared$ligands,
      MeanDecreaseGini = as.numeric(scored[[1]]),
      MeanDecreaseAccuracy = as.numeric(scored[[2]]),
      stringsAsFactors = FALSE
    ))
  }
  prepared <- .prepare_ltm(geneset, background_expressed_genes,
                           ligand_target_matrix, potential_ligands)
  backend <- .resolve_backend(backend, length(prepared$X))
  scored <- score_ligand_matrix(prepared$X, prepared$y, backend = backend)
  data.frame(
    test_ligand = prepared$ligands,
    auroc = as.numeric(scored$auroc),
    aupr = as.numeric(scored$aupr),
    aupr_corrected = as.numeric(scored$aupr_corrected),
    pearson = as.numeric(scored$pearson),
    stringsAsFactors = FALSE
  )
}

#' Score a genes-by-ligands matrix against a binary geneset
#'
#' @param X Numeric matrix, genes x ligands.
#' @param y Logical or 0/1 vector of length \code{nrow(X)}.
#' @param backend \code{"auto"}, \code{"cpu"}, or \code{"gpu"}.
#'
#' @return Named list of numeric vectors: \code{auroc}, \code{aupr},
#'   \code{aupr_corrected}, \code{pearson}.
#' @export
score_ligand_matrix <- function(X, y, backend = c("auto", "cpu", "gpu")) {
  backend <- .resolve_backend(backend, length(X))
  .py()$activity$score_ligand_matrix(
    X,
    as.logical(y),
    backend = backend,
    aupr_ties = TRUE
  )
}

.prepare_ltm <- function(geneset, background_expressed_genes,
                         ligand_target_matrix, potential_ligands) {
  if (is.null(rownames(ligand_target_matrix)) || is.null(colnames(ligand_target_matrix))) {
    stop("ligand_target_matrix must have rownames (targets) and colnames (ligands)")
  }
  genes_ltm <- rownames(ligand_target_matrix)
  ligs <- intersect(as.character(potential_ligands), colnames(ligand_target_matrix))
  if (length(ligs) == 0) {
    stop("no potential_ligands overlap ligand_target_matrix columns")
  }
  geneset_use <- intersect(as.character(geneset), genes_ltm)
  background_use <- setdiff(
    intersect(as.character(background_expressed_genes), genes_ltm),
    geneset_use
  )
  genes <- c(geneset_use, background_use)
  if (length(geneset_use) == 0L || length(background_use) == 0L) {
    stop("all genes have same response (empty geneset or empty background after intersecting the ligand-target matrix)")
  }
  X <- ligand_target_matrix[genes, ligs, drop = FALSE]
  y <- c(rep(TRUE, length(geneset_use)), rep(FALSE, length(background_use)))
  list(X = X, y = y, ligands = ligs, genes = genes)
}
