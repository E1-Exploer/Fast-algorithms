# Unmodified official scTenifoldNet pipeline. Trace hooks observe inputs/results;
# they never replace algorithms, RNG, CP initialization, or argument values.
args <- commandArgs(trailingOnly = TRUE)
input_dir <- args[[1]]
out <- args[[2]]
n_cores <- as.integer(args[[3]])
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(scTenifoldNet))
suppressPackageStartupMessages(library(jsonlite))
stopifnot(as.character(packageVersion("scTenifoldNet")) == "1.4")
input <- readRDS(file.path(input_dir, "input.rds"))
parameters <- read_json(file.path(input_dir, "parameters.json"), simplifyVector = TRUE)
stopifnot(isTRUE(nrow(input$X) == parameters$actual_n_genes))
b <- new.env(parent = globalenv())
assign(".net_bench", b, envir = globalenv())
b$overhead <- 0
b$condition <- "X"
b$pc_index <- 0L
b$cp_index <- 0L
b$cpm_index <- 0L
b$starts <- list()
b$manifest <- list(gene_names = rownames(input$X), arrays = list(),
                   complete = FALSE, stages = list(), settings = parameters$settings)
b$clock <- function() proc.time()[["elapsed"]]
b$instrument <- function(callback) {
  start <- b$clock()
  on.exit(b$overhead <- b$overhead + b$clock() - start)
  callback()
}
b$flush <- function() write_json(b$manifest, file.path(out, "manifest.json"),
                                 auto_unbox = TRUE, pretty = TRUE, digits = NA)
b$progress <- function(stage) write_json(list(stage = stage, entered_at = as.numeric(Sys.time())),
                                         file.path(out, "progress.json"), auto_unbox = TRUE)
b$write_bin <- function(value, path, size) {
  con <- file(path, "wb")
  on.exit(close(con))
  writeBin(value, con, size = size, endian = "little")
}
b$save <- function(key, value) {
  path <- file.path(out, key)
  shape <- dim(value)
  if (is.null(shape)) shape <- length(value)
  if (inherits(value, "sparseMatrix")) {
    value <- as(value, "dgCMatrix")
    b$write_bin(as.double(value@x), paste0(path, ".x.f64"), 8L)
    b$write_bin(as.integer(value@i), paste0(path, ".i.i32"), 4L)
    b$write_bin(as.integer(value@p), paste0(path, ".p.i32"), 4L)
    kind <- "csc_raw"
  } else {
    path <- paste0(path, ".f64")
    b$write_bin(as.double(value), path, 8L)
    kind <- "f64"
  }
  b$manifest$arrays[[key]] <- list(kind = kind, path = normalizePath(path, mustWork = FALSE),
                                  shape = I(as.integer(shape)))
}
b$begin <- function(key) {
  b$instrument(function() b$progress(key))
  b$starts[[key]] <- list(time = b$clock(), overhead = b$overhead)
}
b$end <- function(key, save = NULL) {
  start <- b$starts[[key]]
  elapsed <- b$clock() - start$time - (b$overhead - start$overhead)
  b$instrument(function() {
    b$manifest$stages[[key]] <- list(wall_s = elapsed)
    if (!is.null(save)) save()
    b$flush()
  })
}
b$make_start <- function(label) {
  b$condition <- label
  b$pc_index <- 0L
  b$begin(paste0("makeNetworks_", label))
}
b$pc_start <- function(X) {
  b$instrument(function() {
    b$pc_index <- b$pc_index + 1L
    source <- if (b$condition == "X") input$X else input$Y
    draws <- if (b$condition == "X") input$draws_x else input$draws_y
    expected <- colnames(source)[draws[[b$pc_index]]]
    if (!identical(colnames(X), expected)) stop("Official sample indices differ from saved R draws")
    b$progress(paste0("pcNet_", b$condition, "_", b$pc_index))
  })
}
b$make_end <- function(value) {
  label <- b$condition
  stopifnot(b$pc_index == 10L, length(value) == 10L)
  b$end(paste0("makeNetworks_", label), function() {
    for (i in seq_along(value)) b$save(sprintf("net_%s_%02d", label, i - 1L), value[[i]])
  })
}
b$cp_start <- function(tnsr) {
  b$cp_index <- b$cp_index + 1L
  label <- if (b$cp_index == 1L) "X" else "Y"
  b$instrument(function() {
    stopifnot(identical(.Random.seed, input$cp_seed))
    stopifnot(identical(as.integer(tnsr$modes), c(parameters$actual_n_genes, parameters$actual_n_genes, 10L)))
  })
  b$begin(paste0("cpDecomposition_", label))
}
b$cp_end <- function(value) {
  label <- if (b$cp_index == 1L) "X" else "Y"
  b$end(paste0("cpDecomposition_", label), function() {
    b$manifest$cp_details[[label]] <- list(iterations = length(value$all_resids),
      converged = value$conv, residual = unname(value$fnorm_resid))
    for (i in seq_along(value$U)) b$save(paste0("cp_factor_", label, "_", i - 1L), value$U[[i]])
  })
}
ns <- asNamespace("scTenifoldNet")
trace("makeNetworks", where = ns, print = FALSE,
      tracer = quote(.net_bench$make_start(label)),
      exit = quote({
        .bench_value <- returnValue()
        .net_bench$make_end(.bench_value)
      }))
trace("pcNet", where = ns, print = FALSE, tracer = quote(.net_bench$pc_start(X)))
trace("cpDecomposition", where = ns, print = FALSE,
      tracer = quote(.net_bench$cp_start(tnsr)),
      exit = quote({
        .bench_value <- returnValue()
        .net_bench$cp_end(.bench_value)
      }))
# returnValue() must be read directly in the traced frame, before callbacks.
trace("tensorDecomposition", where = ns, print = FALSE,
      tracer = quote(.net_bench$begin("tensorDecomposition")),
      exit = quote({
        .bench_value <- returnValue()
        .net_bench$end("tensorDecomposition", function() {
          .net_bench$save("cp_X", .bench_value$X)
          .net_bench$save("cp_Y", .bench_value$Y)
        })
      }))
trace("manifoldAlignment", where = ns, print = FALSE,
      tracer = quote({
        .net_bench$instrument(function() {
          .net_bench$save("tensor_x", X)
          .net_bench$save("tensor_y", Y)
          .net_bench$flush()
        })
        .net_bench$begin("manifoldAlignment")
      }),
      exit = quote({
        .bench_value <- returnValue()
        .net_bench$end("manifoldAlignment", function() {
          .net_bench$save("manifold", .bench_value)
          .net_bench$save("eigenvalues", E$values[E$values > 1e-8][seq_len(d)])
        })
      }))
trace("dRegulation", where = ns, print = FALSE,
      tracer = quote(.net_bench$begin("dRegulation")),
      exit = quote(.net_bench$end("dRegulation")))
b$instrument(b$flush)
gc()
overhead_start <- b$overhead
start <- b$clock()
result <- scTenifoldNet::scTenifoldNet(
  X = input$X, Y = input$Y, qc = FALSE, nc_nNet = 10L, nc_nCells = 500L,
  nc_nComp = 3L, nc_symmetric = FALSE, nc_scaleScores = TRUE, nc_q = 0.05,
  nc_priorNetwork = NULL, td_K = 3L, td_nDecimal = 1L, td_maxIter = 1000L,
  td_maxError = 1e-5, ma_nDim = 30L, nCores = n_cores)
wall <- b$clock() - start - (b$overhead - overhead_start)
regulation <- result$diffRegulation[match(rownames(input$X), result$diffRegulation$gene), , drop = FALSE]
for (pair in list(c("distance", "distance"), c("z", "Z"), c("fc", "FC"),
                  c("p_value", "p.value"), c("p_adj", "p.adj"))) b$save(pair[[1]], regulation[[pair[[2]]]])
b$manifest$complete <- TRUE
b$flush()
stats <- list(wall_s = wall, instrumentation_s = b$overhead - overhead_start,
  scTenifoldNet_version = as.character(packageVersion("scTenifoldNet")),
  R_version = as.character(getRversion()), settings = c(parameters$settings, list(n_cores = n_cores)),
  timing_scope = "complete unmodified official scTenifoldNet call, minus observation/artifact I/O; loading excluded",
  stage_wall_s = lapply(b$manifest$stages, function(value) value$wall_s))
write_json(stats, file.path(out, "stats.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
b$progress("complete")
cat(toJSON(stats, auto_unbox = TRUE, digits = NA), "\n")
