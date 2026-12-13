# Official R rigor verification & sparse native R competitors:
# 1. pbmc3k exact numeric score export for GSVA (ssGSEA, zscore, PLAGE) & AUCell
# 2. PBMC-10k (sparse dgCMatrix, 1 core) native R AUCell::AUCell_run & UCell::ScoreSignatures_UCell

suppressPackageStartupMessages({
  library(Matrix)
  library(GSVA)
  library(AUCell)
  library(UCell)
})

args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]

if (mode == "pbmc3k_export") {
  data_dir <- args[2]
  out_dir <- args[3]
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  expr_df <- read.csv(file.path(data_dir, "pbmc3k_expr_gxc.csv"), row.names = 1, check.names = FALSE)
  expr_mat <- as.matrix(expr_df)
  storage.mode(expr_mat) <- "double"

  sets_lines <- readLines(file.path(data_dir, "pbmc3k_genesets.tsv"))
  gene_sets <- lapply(sets_lines, function(line) strsplit(line, "\t", fixed = TRUE)[[1]][-1])
  names(gene_sets) <- sapply(sets_lines, function(line) strsplit(line, "\t", fixed = TRUE)[[1]][1])

  res_ssgsea <- gsva(ssgseaParam(expr_mat, gene_sets, alpha = 0.25, normalize = TRUE), verbose = FALSE)
  res_zscore <- gsva(zscoreParam(expr_mat, gene_sets), verbose = FALSE)
  res_plage  <- gsva(plageParam(expr_mat, gene_sets), verbose = FALSE)

  write.csv(as.matrix(res_ssgsea), file.path(out_dir, "r_ssgsea.csv"))
  write.csv(as.matrix(res_zscore), file.path(out_dir, "r_zscore.csv"))
  write.csv(as.matrix(res_plage),  file.path(out_dir, "r_plage.csv"))
  cat("EXPORTED_PBMC3K_OK\n")

} else if (mode == "pbmc10k_sparse") {
  mtx_dir <- args[2]
  sets_tsv <- args[3]
  out_json <- args[4]

  mat <- Matrix::readMM(file.path(mtx_dir, "matrix.mtx"))
  mat <- as(mat, "CsparseMatrix")
  genes <- readLines(file.path(mtx_dir, "genes.tsv"))
  cells <- readLines(file.path(mtx_dir, "barcodes.tsv"))
  rownames(mat) <- genes
  colnames(mat) <- cells

  sets_lines <- readLines(sets_tsv)
  gene_sets <- lapply(sets_lines, function(line) strsplit(line, "\t", fixed = TRUE)[[1]][-1])
  names(gene_sets) <- sapply(sets_lines, function(line) strsplit(line, "\t", fixed = TRUE)[[1]][1])

  # 1. Native R AUCell on sparse dgCMatrix (1 core)
  t0 <- proc.time()[["elapsed"]]
  auc_res <- AUCell_run(mat, gene_sets, BPPARAM = BiocParallel::SerialParam())
  t_aucell_s <- proc.time()[["elapsed"]] - t0

  # 2. Native R UCell 2.16.0 on sparse dgCMatrix (1 core, ties.method = "average")
  t1 <- proc.time()[["elapsed"]]
  uc_mat <- ScoreSignatures_UCell(
    matrix = mat, features = gene_sets, maxRank = 1500,
    BPPARAM = BiocParallel::SerialParam(), ncores = 1, ties.method = "average"
  )
  t_ucell_s <- proc.time()[["elapsed"]] - t1
  write.csv(uc_mat, file.path(mtx_dir, "r_ucell_10k.csv"))

  cat(sprintf('{"r_aucell_sparse_s": %.6f, "r_ucell_sparse_s": %.6f}\n', t_aucell_s, t_ucell_s))
  writeLines(sprintf('{"r_aucell_sparse_s": %.6f, "r_ucell_sparse_s": %.6f}', t_aucell_s, t_ucell_s), out_json)
}
