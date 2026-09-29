args <- commandArgs(trailingOnly = TRUE)
slice_path <- args[[1]]
db_path <- args[[2]]
out_prefix <- args[[3]]
suppressPackageStartupMessages(library(CellChat))
future::plan(future::sequential)
input <- readRDS(slice_path)
load(db_path)
# All loading and S4 preparation happen outside the core timer.
object <- new("CellChat", data = input$expression)
object@data.signaling <- input$expression
object@idents <- input$labels
object@DB <- CellChatDB.human
lr_names <- input$interactions$lr_name
object@LR$LRsig <- CellChatDB.human$interaction[lr_names, , drop = FALSE]
stopifnot(identical(rownames(object@LR$LRsig), lr_names))
object@options$datatype <- "RNA"
gc()
t0 <- proc.time()[["elapsed"]]
object <- computeCommunProb(object, type = "triMean", raw.use = TRUE,
  population.size = FALSE, nboot = 100, seed.use = 1L, Kh = 0.5, n = 1)
wall_s <- proc.time()[["elapsed"]] - t0
for (name in c("prob", "pval")) {
  con <- file(paste0(out_prefix, ".", name, ".f64"), "wb")
  writeBin(as.vector(object@net[[name]]), con, size = 8, endian = "little")
  close(con)
}
jsonlite::write_json(list(wall_s = wall_s, prob_dim = dim(object@net$prob),
  cluster_names = levels(object@idents), lr_names = dimnames(object@net$prob)[[3]],
  CellChat_version = as.character(packageVersion("CellChat")),
  R_version = as.character(getRversion()), n_boot = 100, algorithm_seed = 1,
  normalization = "saved slice already divided by max; official repeats division by max=1",
  timing_scope = "CellChat::computeCommunProb only; file/package loading and object construction excluded",
  official_workers = 1), paste0(out_prefix, ".stats.json"), auto_unbox = TRUE, pretty = TRUE)
