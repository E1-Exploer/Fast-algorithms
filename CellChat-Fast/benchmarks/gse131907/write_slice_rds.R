args <- commandArgs(trailingOnly = TRUE)
for (stem in args) {
  p <- jsonlite::read_json(paste0(stem, ".json"), simplifyVector = TRUE)
  con <- file(paste0(stem, ".expression.f64"), "rb")
  expression <- matrix(readBin(con, "double", n = p$n_genes * p$n_cells, size = 8, endian = "little"), nrow = p$n_genes)
  close(con)
  con <- file(paste0(stem, ".counts.i32"), "rb")
  counts <- matrix(readBin(con, "integer", n = p$n_genes * p$n_cells, size = 4, endian = "little"), nrow = p$n_genes)
  close(con)
  dimnames(expression) <- list(p$gene_names, p$cell_barcodes)
  dimnames(counts) <- dimnames(expression)
  labels <- factor(p$labels, levels = p$cluster_levels)
  saveRDS(list(expression = expression, counts = counts, labels = labels,
    interactions = p$interactions, parameters = p), paste0(stem, ".rds"))
  # Validate the RDS numeric representation against the original binary in Python.
  check <- readRDS(paste0(stem, ".rds"))
  con <- file(paste0(stem, ".roundtrip.f64"), "wb")
  writeBin(as.vector(check$expression), con, size = 8, endian = "little")
  close(con)
  cat("RDS saved", stem, "\n")
}
