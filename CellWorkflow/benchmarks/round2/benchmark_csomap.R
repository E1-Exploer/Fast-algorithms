# Fresh-process worker; see benchmark_csomap.py for timing/memory scope.
args <- commandArgs(TRUE)
.libPaths(c(args[1], .libPaths()))
suppressPackageStartupMessages(library(CSOmapR))
input <- readRDS(args[2]); output <- args[3]; profile <- args[4]
stopifnot(ncol(input$expression) == 800L)
invisible(gc())
Rprofmem(profile)
start <- proc.time()[["elapsed"]]
P <- getAffinityMat(input$expression, input$LR, denoise=50L)
seconds <- proc.time()[["elapsed"]] - start
Rprofmem(NULL)
allocations <- readLines(profile)
sizes <- suppressWarnings(as.numeric(sub(" .*", "", allocations)))
allocation_bytes <- sum(sizes, na.rm=TRUE)
# Validate propagation through the existing default exact CPU embedding too.
# Fifty iterations are a numerical smoke check, not a converged spatial model.
start <- proc.time()[["elapsed"]]
embedding <- runExactTSNE_R(P, no_dims=3L, max_iter=50L, rand_seed=21L,
                            verbose=FALSE, return_optimizer_state=TRUE, backend="cpu")
embedding_seconds <- proc.time()[["elapsed"]] - start
saveRDS(list(P=P, embedding=embedding, cells=colnames(input$expression)), output, compress=FALSE)
jsonlite::write_json(list(
    affinity_seconds=seconds, embedding_seconds=embedding_seconds,
    affinity_allocation_bytes=allocation_bytes,
    full_matrix_sized_R_allocations=sum(sizes >= length(P)*8, na.rm=TRUE),
    R=R.version.string, library=normalizePath(args[1]), arrays=normalizePath(output)
  ), paste0(output, ".json"), auto_unbox=TRUE, pretty=TRUE)
