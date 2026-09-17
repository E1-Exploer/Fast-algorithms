suppressPackageStartupMessages(library(CSOmapR))

set.seed(1)
n <- 80L
A <- matrix(runif(n * n), n, n)
A <- 0.5 * (A + t(A))
diag(A) <- .Machine$double.xmin
A <- A / sum(A)

run_kernel <- function(
    enabled, threads = 1L, mode = "reproducible", fused = TRUE) {
  Sys.setenv(
    CSOMAP_SYMMETRIC_KERNEL = as.character(as.integer(enabled)),
    CSOMAP_FUSED_KERNEL = as.character(as.integer(fused)),
    OMP_NUM_THREADS = as.character(threads),
    CSOMAP_OMP_MODE = mode
  )
  runExactTSNE_R(
    A, no_dims = 3L, max_iter = 50L, rand_seed = 0L, verbose = FALSE,
    return_optimizer_state = TRUE
  )
}

general <- run_kernel(FALSE)
buffered_1 <- run_kernel(TRUE, 1L, fused = FALSE)
fused_1 <- run_kernel(TRUE, 1L, fused = TRUE)
fused_2 <- run_kernel(TRUE, 2L, fused = TRUE)

stopifnot(
  max(abs(general$Y - fused_1$Y)) < 1e-12,
  max(abs(general$uY - fused_1$uY)) < 1e-12,
  identical(buffered_1$Y, fused_1$Y),
  identical(buffered_1$costs, fused_1$costs),
  identical(fused_1$Y, fused_2$Y)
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

# Asymmetric input must use the unchanged general fallback.
A_asym <- A
A_asym[1, 2] <- A_asym[1, 2] * 1.01
Sys.setenv(CSOMAP_SYMMETRIC_KERNEL = "1", CSOMAP_FUSED_KERNEL = "1")
asym_auto <- runExactTSNE_R(
  A_asym, no_dims = 3L, max_iter = 10L, rand_seed = 0L, verbose = FALSE
)
Sys.setenv(CSOMAP_SYMMETRIC_KERNEL = "0")
asym_general <- runExactTSNE_R(
  A_asym, no_dims = 3L, max_iter = 10L, rand_seed = 0L, verbose = FALSE
)
stopifnot(identical(asym_auto$Y, asym_general$Y))

# Tiny and uniform affinities exercise boundary and tied-value cases.
for (tiny_n in c(2L, 5L)) {
  tiny <- matrix(1, tiny_n, tiny_n)
  diag(tiny) <- .Machine$double.xmin
  tiny <- tiny / sum(tiny)
  Sys.setenv(CSOMAP_SYMMETRIC_KERNEL = "1", CSOMAP_FUSED_KERNEL = "0")
  old <- runExactTSNE_R(
    tiny, no_dims = 2L, max_iter = 5L, rand_seed = 7L, verbose = FALSE
  )
  Sys.setenv(CSOMAP_FUSED_KERNEL = "1")
  fused <- runExactTSNE_R(
    tiny, no_dims = 2L, max_iter = 5L, rand_seed = 7L, verbose = FALSE
  )
  stopifnot(identical(old$Y, fused$Y), all(is.finite(fused$Y)))
}
