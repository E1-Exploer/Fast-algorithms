# Same-machine official R benchmark for scTenifoldKnk & scTenifoldNet on exported real pbmc3k slices.

suppressPackageStartupMessages({
  library(Matrix)
  library(scTenifoldNet)
  library(scTenifoldKnk)
})

args <- commandArgs(trailingOnly = TRUE)
csv_path <- args[1]
mode <- args[2]     # "knk" or "net"
ncores <- as.integer(args[3])

df <- read.csv(csv_path, row.names = 1, check.names = FALSE)
mat <- as.matrix(df)
storage.mode(mat) <- "double"

t0 <- proc.time()[["elapsed"]]
if (mode == "knk") {
  invisible(scTenifoldKnk(
    countMatrix = mat,
    gKO = rownames(mat)[1],
    qc = FALSE,
    nc_nNet = 10,
    nc_nCells = 300,
    nc_nComp = 3,
    nc_scaleScores = TRUE,
    nc_symmetric = FALSE,
    nc_q = 0.9,
    td_K = 3,
    td_maxIter = 200,
    td_maxError = 1e-5,
    td_nDecimal = 1,
    ma_nDim = 2,
    nCores = ncores
  ))
} else {
  half <- floor(ncol(mat) / 2)
  mx <- mat[, 1:half, drop = FALSE]
  my <- mat[, (half + 1):ncol(mat), drop = FALSE]
  invisible(scTenifoldNet(
    X = mx,
    Y = my,
    qc = FALSE,
    nc_nNet = 10,
    nc_nCells = 200,
    nc_nComp = 3,
    nc_scaleScores = TRUE,
    nc_symmetric = FALSE,
    nc_q = 0.1,
    td_K = 3,
    td_maxIter = 200,
    td_maxError = 1e-5,
    td_nDecimal = 1,
    ma_nDim = 30,
    nCores = ncores
  ))
}
elapsed <- proc.time()[["elapsed"]] - t0
cat(sprintf("ELAPSED=%.6f\n", elapsed))
