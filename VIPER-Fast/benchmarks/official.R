# Run the unmodified upstream aREA and filterRowMatrix function definitions.
# This isolates the numerical kernel; it does not run the full VIPER package.
args <- commandArgs(trailingOnly=TRUE)
input <- args[[1]]; output <- args[[2]]; upstream <- args[[3]]; method <- args[[4]]
load_function <- function(path, name) {
  for (expr in parse(path)) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
        identical(expr[[2]], as.name(name))) {
      eval(expr, envir=.GlobalEnv)
      return(invisible(NULL))
    }
  }
  stop(paste("Missing upstream function", name))
}
load_function(file.path(upstream, "R", "viper.r"), "aREA")
load_function(file.path(upstream, "R", "internal.r"), "filterRowMatrix")
meta <- jsonlite::fromJSON(file.path(input, "meta.json"))
genes <- readLines(file.path(input, "genes.txt"))
con <- file(file.path(input, "expression.f64"), "rb")
x <- matrix(readBin(con, "double", n=prod(meta$shape), size=8), nrow=meta$shape[[1]])
close(con)
rownames(x) <- genes
colnames(x) <- paste0("cell", seq_len(ncol(x)))
edges <- read.delim(file.path(input, "network.tsv"), stringsAsFactors=FALSE)
reg <- lapply(split(edges, edges$tf), function(d) {
  list(tfmode=setNames(d$mor, d$target), likelihood=d$likelihood)
})
invisible(gc())
start <- proc.time()[[3]]
res <- aREA(x, reg, minsize=20, method=method, cores=1, verbose=FALSE)
elapsed <- proc.time()[[3]] - start
dir.create(output, recursive=TRUE, showWarnings=FALSE)
con <- file(file.path(output, "nes.f64"), "wb"); writeBin(as.vector(res$nes), con); close(con)
con <- file(file.path(output, "es.f64"), "wb"); writeBin(as.vector(res$es), con); close(con)
writeLines(rownames(res$nes), file.path(output, "names.txt"))
jsonlite::write_json(list(seconds=elapsed, method=method, shape=dim(res$nes),
                         scope="upstream aREA + filterRowMatrix functions, not full VIPER"),
                    file.path(output, "result.json"), auto_unbox=TRUE)
