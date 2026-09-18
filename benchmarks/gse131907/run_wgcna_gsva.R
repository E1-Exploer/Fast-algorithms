args <- commandArgs(trailingOnly=TRUE)
algo <- args[[1]]
method <- args[[2]]
metadata <- jsonlite::read_json(args[[3]], simplifyVector=TRUE)
prefix <- args[[4]]
if (algo == "WGCNA") {
  suppressPackageStartupMessages(library(WGCNA))
} else {
  suppressPackageStartupMessages(library(GSVA))
}
shape <- metadata$shape
con <- file(metadata$input_path, "rb")
input <- matrix(readBin(con, "double", n=prod(shape), size=8, endian="little"),
                nrow=shape[[1]], ncol=shape[[2]], byrow=TRUE)
close(con)
if (algo == "GSVA") {
  sets <- lapply(metadata$gene_sets, function(x) as.integer(x) + 1L)
  names(sets) <- metadata$set_names
}
gc()
t0 <- proc.time()[["elapsed"]]
if (algo == "WGCNA") {
  result <- WGCNA::TOMsimilarity(input, TOMType=metadata$tom_type,
                                TOMDenom=metadata$tom_denom, verbose=0)
} else if (method == "plage") {
  result <- GSVA:::plage(input, sets, verbose=FALSE, BPPARAM=BiocParallel::SerialParam())
} else if (method == "zscore") {
  result <- GSVA:::zscore(input, sets, verbose=FALSE, BPPARAM=BiocParallel::SerialParam())
} else {
  result <- GSVA:::ssgsea(input, sets, alpha=metadata$alpha,
                         normalization=metadata$normalize, verbose=FALSE,
                         BPPARAM=BiocParallel::SerialParam())
}
elapsed <- proc.time()[["elapsed"]] - t0
con <- file(paste0(prefix, ".f64"), "wb")
writeBin(as.vector(result), con, size=8, endian="little")
close(con)
jsonlite::write_json(list(wall_s=elapsed, output_shape=dim(result),
  package_version=as.character(packageVersion(algo)),
  timing_scope="official core only; loading and output serialization excluded"),
  paste0(prefix, ".stats.json"), auto_unbox=TRUE, pretty=TRUE)
