suppressPackageStartupMessages(library(CSOmapR))

reference_finish <- function(A, denoise, eps) {
  A <- denoise_affinity_rows(A, denoise)
  P <- 0.5 * (A + t(A))
  P[P < eps] <- eps
  P / sum(P)
}

set.seed(21)
for (n in c(2L, 17L, 80L)) {
  for (ties in c(FALSE, TRUE)) {
    A <- matrix(runif(n * n), n)
    if (ties) A <- round(A, 1)
    dimnames(A) <- list(paste0("c", seq_len(n)), paste0("c", seq_len(n)))
    original <- A + 0
    for (k in unique(c(1L, max(1L, n %/% 2L), n))) {
      for (eps in c(2.2251e-308, 1e-5)) {
        expected <- reference_finish(A, k, eps)
        # Explicit fresh storage is required by the internal owned function.
        actual <- CSOmapR:::finish_affinity_owned(A + 0, k, eps)
        stopifnot(identical(actual, expected), identical(A, original))
      }
    }
  }
}

TPM <- matrix(rexp(12L * 80L), 12L, 80L,
              dimnames=list(paste0("g", 1:12), paste0("c", 1:80)))
LR <- data.frame(ligand=c("g1", "g2", "g3"), receptor=c("g4", "g5", "g6"))
original <- TPM + 0
directed <- t(TPM[c(LR$ligand, LR$receptor), , drop=FALSE]) %*%
  TPM[c(LR$receptor, LR$ligand), , drop=FALSE]
actual <- getAffinityMat(TPM, LR, denoise=20L)
stopifnot(identical(actual, reference_finish(directed, 20L, 2.2251e-308)))
stopifnot(identical(TPM, original))
cat("Affinity fusion preserves ties, epsilon, normalization, names, and caller input\n")
