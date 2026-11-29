# Official R baseline benchmark on the exact exported public pbmc3k slice.
# Single-threaded execution matching Python benchmark protocol.

suppressPackageStartupMessages({
  library(Matrix)
  library(GSVA)
  library(AUCell)
  library(Seurat)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- args[1]
out_json <- args[2]

expr_df <- read.csv(file.path(data_dir, "pbmc3k_expr_gxc.csv"), row.names = 1, check.names = FALSE)
expr_mat <- as.matrix(expr_df)
storage.mode(expr_mat) <- "double"

sets_lines <- readLines(file.path(data_dir, "pbmc3k_genesets.tsv"))
gene_sets <- lapply(sets_lines, function(line) {
  parts <- strsplit(line, "\t", fixed = TRUE)[[1]]
  parts[-1]
})
names(gene_sets) <- sapply(sets_lines, function(line) strsplit(line, "\t", fixed = TRUE)[[1]][1])

time_median <- function(fn, repeats = 3) {
  ts <- numeric(repeats)
  for (i in seq_len(repeats)) {
    gc()
    t0 <- proc.time()[["elapsed"]]
    fn()
    t1 <- proc.time()[["elapsed"]]
    ts[i] <- t1 - t0
  }
  list(median_s = median(ts), times_s = ts)
}

# 1. GSVA z-score (official GSVA >= 1.50 param API)
t_zscore <- time_median(function() {
  p <- zscoreParam(expr_mat, gene_sets)
  invisible(gsva(p, verbose = FALSE))
}, repeats = 3)

# 2. GSVA PLAGE
t_plage <- time_median(function() {
  p <- plageParam(expr_mat, gene_sets)
  invisible(gsva(p, verbose = FALSE))
}, repeats = 3)

# 3. GSVA ssGSEA
t_ssgsea <- time_median(function() {
  p <- ssgseaParam(expr_mat, gene_sets, alpha = 0.25, normalize = TRUE)
  invisible(gsva(p, verbose = FALSE))
}, repeats = 3)

# 4. AUCell (ranking + AUC)
t_aucell <- time_median(function() {
  rankings <- AUCell_buildRankings(expr_mat, plotStats = FALSE, verbose = FALSE)
  invisible(AUCell_calcAUC(gene_sets, rankings, aucMaxRank = round(0.05 * nrow(expr_mat)), verbose = FALSE))
}, repeats = 3)

# 5. Seurat AddModuleScore
seu <- CreateSeuratObject(counts = expr_mat)
seu <- SetAssayData(seu, layer = "data", new.data = expr_mat)
t_ams <- time_median(function() {
  invisible(AddModuleScore(seu, features = gene_sets, nbin = 24, ctrl = 50, seed = 1, name = "MS"))
}, repeats = 3)

# Write simple JSON without external jsonlite dependency
fmt_vec <- function(v) paste0("[", paste(sprintf("%.6f", v), collapse = ", "), "]")
json_str <- sprintf(
  '{\n  "GSVA_zscore_R": {"median_s": %.6f, "times_s": %s},\n  "GSVA_plage_R": {"median_s": %.6f, "times_s": %s},\n  "GSVA_ssgsea_R": {"median_s": %.6f, "times_s": %s},\n  "AUCell_R": {"median_s": %.6f, "times_s": %s},\n  "Seurat_AddModuleScore_R": {"median_s": %.6f, "times_s": %s}\n}\n',
  t_zscore$median_s, fmt_vec(t_zscore$times_s),
  t_plage$median_s, fmt_vec(t_plage$times_s),
  t_ssgsea$median_s, fmt_vec(t_ssgsea$times_s),
  t_aucell$median_s, fmt_vec(t_aucell$times_s),
  t_ams$median_s, fmt_vec(t_ams$times_s)
)
writeLines(json_str, out_json)
cat(json_str)
