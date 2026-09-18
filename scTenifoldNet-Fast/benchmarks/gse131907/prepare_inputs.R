# Prepare shared random inputs and two fixed conditions once; no algorithm runs.
args <- commandArgs(trailingOnly = TRUE)
slice_path <- normalizePath(args[[1]], mustWork = TRUE)
out <- args[[2]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (file.exists(file.path(out, "input.rds"))) stop("Prepared input already exists; reuse it")
suppressPackageStartupMessages(library(jsonlite))
saved <- readRDS(slice_path)
counts <- saved$counts
stopifnot(is.matrix(counts), ncol(counts) == 800L)
groups <- as.character(saved$labels)
condition_x <- groups %in% c("C00", "C01", "C02", "C03")
condition_y <- !condition_x
stopifnot(any(condition_x), any(condition_y))
X <- counts[, condition_x, drop = FALSE]
Y <- counts[, condition_y, drop = FALSE]
storage.mode(X) <- storage.mode(Y) <- "double"
stopifnot(all(colSums(X) > 0), all(colSums(Y) > 0))
n_genes <- nrow(X)
draws <- function(n_cells) {
  set.seed(1)
  replicate(10L, sample(x = seq_len(n_cells), size = 500L, replace = TRUE), simplify = FALSE)
}
draws_x <- draws(ncol(X))
draws_y <- draws(ncol(Y))
set.seed(1)
cp_seed <- .Random.seed
cp_init <- list(matrix(rnorm(n_genes * 3L), nrow = n_genes),
                matrix(rnorm(n_genes * 3L), nrow = n_genes),
                matrix(rnorm(10L * 3L), nrow = 10L))
check_condition <- function(value, sampled) {
  normalized <- t(t(value) / colSums(value)) * 1e6
  bad <- character(0)
  kept <- integer(length(sampled))
  for (i in seq_along(sampled)) {
    z <- normalized[, sampled[[i]], drop = FALSE]
    keep <- rowSums(z) > 0
    kept[[i]] <- sum(keep)
    variance <- apply(z[keep, , drop = FALSE], 1L, var)
    bad <- union(bad, rownames(z)[keep][!is.finite(variance) | variance == 0])
  }
  list(zero_rows = rownames(value)[rowSums(value) == 0],
       kept_genes_per_network = kept, positive_sum_zero_variance_genes = bad)
}
diagnostics <- list(X = check_condition(X, draws_x), Y = check_condition(Y, draws_y))
write_json(diagnostics, file.path(out, "preflight.json"), auto_unbox = TRUE, pretty = TRUE)
if (length(diagnostics$X$positive_sum_zero_variance_genes) ||
    length(diagnostics$Y$positive_sum_zero_variance_genes)) {
  stop("Saved resamples contain positive-sum zero-variance genes; see preflight.json. No unilateral filtering applied.")
}
raw <- saved$parameters
settings <- list(qc = FALSE, condition_rule = "saved labels C00-C03 versus all remaining saved labels",
  condition_interpretation = "computational comparison only; not disease or biological condition annotation",
  added_floor = 0, normalization = "official CPM on each condition, before gene intersection",
  nc_nNet = 10L, nc_nCells = 500L, nc_nComp = 3L, nc_symmetric = FALSE,
  nc_scaleScores = TRUE, nc_q = 0.05, pcnet_q = 0.95, nc_priorNetwork = NULL,
  td_K = 3L, td_nDecimal = 1L, td_maxIter = 1000L, td_maxError = 1e-5,
  ma_nDim = 30L, network_seed = 1L, cp_seed = 1L, manifold_seed = 1L,
  sampling = "R set.seed(1); sample(seq_len(condition_n_cells), 500, replace=TRUE), 10 draws",
  sample_seed = 21L, filtering = "no new gene filtering; official per-resample zero-row removal and zero embedding")
parameters <- list(data_path = raw$data_path, bytes = raw$bytes, source_slice_rds = slice_path,
  source_slice_npz = sub("\\.rds$", ".npz", slice_path), orientation = "genes_by_cells",
  seed = 21L, requested_n_genes = n_genes, actual_n_genes = n_genes, n_cells = 800L,
  condition_n_cells = list(X = ncol(X), Y = ncol(Y)), gene_names = rownames(X),
  source_gene_indices = raw$gene_indices, source_cell_indices = raw$cell_indices,
  cell_barcodes = colnames(counts), condition_x_positions = which(condition_x) - 1L,
  condition_y_positions = which(condition_y) - 1L, saved_labels = groups,
  settings = settings, R_version = as.character(getRversion()),
  RNGkind = RNGkind(), preflight = diagnostics)
write_json(parameters, file.path(out, "parameters.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
write_double <- function(name, value) {
  con <- file(file.path(out, paste0(name, ".f64")), "wb")
  writeBin(as.vector(value), con, size = 8L, endian = "little")
  close(con)
}
write_double("x", X)
write_double("y", Y)
for (i in seq_along(cp_init)) write_double(paste0("cp_init_", i - 1L), cp_init[[i]])
write_json(list(x = lapply(draws_x, function(z) z - 1L), y = lapply(draws_y, function(z) z - 1L)),
           file.path(out, "draws.json"), auto_unbox = TRUE, pretty = TRUE)
saveRDS(list(X = X, Y = Y, draws_x = draws_x, draws_y = draws_y,
             cp_init = cp_init, cp_seed = cp_seed, parameters = parameters), file.path(out, "input.rds"))
cat("Prepared", n_genes, "genes; X", ncol(X), "Y", ncol(Y), "cells\n")
