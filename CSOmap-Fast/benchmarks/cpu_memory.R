# One stage per fresh R process. Use /usr/bin/time -v (Linux) or -l (macOS)
# around this script for whole-process peak RSS, including loading and saving.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 3L) stop('Usage: cpu_memory.R prepare|tsne|significance INPUT OUTPUT [iterations|block_size] [detailed]')
mode <- args[1]; input <- args[2]; output <- args[3]
if (mode == 'prepare') {
  n <- as.integer(input)
  set.seed(21)
  P <- matrix(runif(n*n), n, n); P <- (P+t(P))/2; P <- P/sum(P)
  coordinates <- matrix(rnorm(n*3), n, 3, dimnames=list(paste0('c',seq_len(n)),NULL))
  labels <- rep(paste0('type',1:20), length.out=n)
  initial <- matrix(rnorm(n*3)*1e-4, n, 3)
  dir.create(dirname(output), recursive=TRUE, showWarnings=FALSE)
  saveRDS(list(P=P, coordinates=coordinates, labels=labels, initial=initial), output)
  quit(save='no')
}
suppressPackageStartupMessages(library(CSOmapR))
x <- readRDS(input)
if (mode == 'tsne') {
  iterations <- if (length(args)>=4L) as.integer(args[4]) else 50L
  elapsed <- system.time(result <- runExactTSNE_R(x$P, no_dims=3L, max_iter=iterations,
    Y_in=x$initial, rand_seed=21L, return_optimizer_state=TRUE, verbose=FALSE, backend='cpu'))
} else if (mode == 'significance') {
  block <- if (length(args)>=4L) as.integer(args[4]) else 512L
  detailed <- length(args)<5L || as.logical(args[5])
  elapsed <- system.time(result <- getSignificance(x$coordinates, x$labels, k=3L,
    block_size=block, detailed=detailed))
} else stop('unknown stage')
metrics <- list(stage=mode, elapsed=elapsed, package=as.character(packageVersion('CSOmapR')),
  library=find.package('CSOmapR'), threads=Sys.getenv('OMP_NUM_THREADS'),
  reduction=Sys.getenv('CSOMAP_OMP_MODE'), fused=Sys.getenv('CSOMAP_FUSED_KERNEL'))
dir.create(dirname(output), recursive=TRUE, showWarnings=FALSE)
saveRDS(list(metrics=metrics, result=result), output)
print(metrics)
