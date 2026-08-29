suppressPackageStartupMessages(library(CSOmapR))

set.seed(1)
n <- 80L
A <- matrix(runif(n * n), n, n)
A <- 0.5 * (A + t(A))
diag(A) <- .Machine$double.xmin
A <- A / sum(A)

run_kernel <- function(enabled, threads = 1L, mode = "reproducible") {
  Sys.setenv(
    CSOMAP_SYMMETRIC_KERNEL = as.character(as.integer(enabled)),
    OMP_NUM_THREADS = as.character(threads),
    CSOMAP_OMP_MODE = mode
  )
  runExactTSNE_R(
    A, no_dims = 3L, max_iter = 50L, rand_seed = 0L, verbose = FALSE,
    return_optimizer_state = TRUE
  )
}

general <- run_kernel(FALSE)
symmetric_1 <- run_kernel(TRUE, 1L)
symmetric_2 <- run_kernel(TRUE, 2L)

stopifnot(
  max(abs(general$Y - symmetric_1$Y)) < 1e-12,
  max(abs(symmetric_1$Y - symmetric_2$Y)) < 1e-12,
  max(abs(general$uY - symmetric_1$uY)) < 1e-12,
  identical(symmetric_1$Y, symmetric_2$Y)
)

# Non-default df must automatically take the general fallback.
Sys.setenv(CSOMAP_SYMMETRIC_KERNEL = "1")
df2_auto <- runExactTSNE_R(
  A, no_dims = 3L, max_iter = 10L, rand_seed = 0L, verbose = FALSE, df = 2
)
Sys.setenv(CSOMAP_SYMMETRIC_KERNEL = "0")
df2_general <- runExactTSNE_R(
  A, no_dims = 3L, max_iter = 10L, rand_seed = 0L, verbose = FALSE, df = 2
)
stopifnot(identical(df2_auto$Y, df2_general$Y))
