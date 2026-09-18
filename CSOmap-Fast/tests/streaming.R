suppressPackageStartupMessages(library(CSOmapR))

# More than 4 chunks exercises streamed partial-gradient waves at one thread.
# 577 rows also crosses the two-thread wave boundary; only 3 iterations.
set.seed(52)
A <- matrix(runif(577L * 577L), 577L, 577L)
A <- (A + t(A)) / 2
A <- A / sum(A)
wave_run <- function(fused, threads) {
  Sys.setenv(CSOMAP_SYMMETRIC_KERNEL="1", CSOMAP_FUSED_KERNEL=as.character(as.integer(fused)),
             CSOMAP_OMP_MODE="reproducible", OMP_NUM_THREADS=as.character(threads))
  runExactTSNE_R(A, no_dims=3L, max_iter=3L, rand_seed=5L,
                return_optimizer_state=TRUE, verbose=FALSE)
}
ref <- wave_run(FALSE, 1L)
for (threads in c(1L, 2L, 3L)) {
  actual <- wave_run(TRUE, threads)
  for (field in c("Y", "uY", "gains")) stopifnot(identical(ref[[field]], actual[[field]]))
}
cat("gradient waves: buffered/fused and 1/2/3 threads identical\n")

# Check objective evaluation and all state at a short 50-iteration small case.
A <- A[1:80,1:80]; A <- A/sum(A)
state <- lapply(c(1L, 2L, 3L), function(threads) {
  Sys.setenv(OMP_NUM_THREADS=as.character(threads))
  runExactTSNE_R(A, no_dims=3L, max_iter=50L, rand_seed=5L,
                return_optimizer_state=TRUE, verbose=FALSE)
})
for (i in 2:3) for (field in c("Y", "uY", "gains", "costs")) {
  stopifnot(identical(state[[1]][[field]], state[[i]][[field]]))
}
cat("fused Y/uY/gains/costs: identical across thread counts\n")
