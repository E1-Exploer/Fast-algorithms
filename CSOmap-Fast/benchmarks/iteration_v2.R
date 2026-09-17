suppressPackageStartupMessages(library(CSOmapR))

n <- as.integer(Sys.getenv("CSOMAP_BENCH_N", "6000"))
iters <- as.integer(Sys.getenv("CSOMAP_BENCH_ITERS", "20"))
reps <- as.integer(Sys.getenv("CSOMAP_BENCH_REPS", "5"))

# Constant symmetric affinity avoids input-construction cost dominating the
# t-SNE timing; P values do not alter the pair-kernel operation count.
A <- matrix(1 / (n * n), n, n)
diag(A) <- .Machine$double.xmin
A <- A / sum(A)

run <- function(fused) {
  Sys.setenv(
    CSOMAP_FUSED_KERNEL = as.character(as.integer(fused)),
    CSOMAP_SYMMETRIC_KERNEL = "1",
    CSOMAP_OMP_MODE = "reproducible"
  )
  start <- proc.time()[["elapsed"]]
  out <- runExactTSNE_R(
    A, no_dims = 3L, max_iter = iters, rand_seed = 0L,
    verbose = FALSE, backend = "cpu"
  )
  list(time = proc.time()[["elapsed"]] - start, output = out)
}

old <- run(FALSE)$output
fused <- run(TRUE)$output
stopifnot(identical(old$Y, fused$Y), identical(old$costs, fused$costs))

old_times <- fused_times <- numeric(reps)
for (i in seq_len(reps)) {
  old_times[i] <- run(FALSE)$time
  fused_times[i] <- run(TRUE)$time
}
cat("n", n, "iterations", iters, "repetitions", reps, "\n")
cat("buffered", old_times, "median", median(old_times), "\n")
cat("fused", fused_times, "median", median(fused_times), "\n")
cat("speedup", median(old_times) / median(fused_times), "\n")
cat("max_abs_Y", max(abs(old$Y - fused$Y)), "\n")
