skip_if_no_python <- function() {
  ok <- tryCatch({
    nichenetfast:::`.py`()
    TRUE
  }, error = function(e) FALSE)
  if (!isTRUE(ok)) {
    testthat::skip("Python backend (numpy/scipy) is not available")
  }
}

test_that("Wilcoxon AUROC matches rank formula", {
  skip_if_no_python()
  set.seed(1)
  n <- 400L
  L <- 6L
  X <- matrix(rnorm(n * L), n, L)
  y <- rbinom(n, 1, 0.25) == 1
  out <- score_ligand_matrix(X, y, backend = "cpu")
  n_pos <- sum(y)
  n_neg <- n - n_pos
  ranks <- apply(X, 2, rank, ties.method = "average")
  auroc <- (colSums(ranks[y, , drop = FALSE]) - n_pos * (n_pos + 1) / 2) /
    (n_pos * n_neg)
  expect_equal(as.numeric(out$auroc), as.numeric(auroc), tolerance = 1e-12)
  expect_equal(length(out$aupr), L)
  expect_true(all(out$aupr >= 0 & out$aupr <= 1))
})

test_that("predict_ligand_activities returns one row per ligand", {
  skip_if_no_python()
  set.seed(2)
  genes <- paste0("g", 1:120)
  ligs <- paste0("L", 1:5)
  ltm <- matrix(rexp(120 * 5), 120, 5, dimnames = list(genes, ligs))
  res <- predict_ligand_activities(
    geneset = genes[1:25],
    background_expressed_genes = genes,
    ligand_target_matrix = ltm,
    potential_ligands = ligs,
    backend = "cpu"
  )
  expect_equal(nrow(res), 5)
  expect_equal(sort(res$test_ligand), sort(ligs))
  expect_true(all(c("auroc", "aupr", "aupr_corrected", "pearson") %in% names(res)))
})

test_that("PPR rows are a probability distribution", {
  skip_if_no_python()
  set.seed(3)
  n <- 40L
  adj <- matrix(rexp(n * n), n, n)
  diag(adj) <- 0
  seeds <- diag(1, n)[, 1:4]
  p <- ppr_batch(adj, seeds, damping = 0.5, backend = "cpu", max_iter = 80L)
  expect_equal(dim(p), c(4L, n))
  expect_equal(as.numeric(rowSums(p)), rep(1, 4), tolerance = 1e-8)
})

test_that("single-cell AUPR collapses ties like the exact geneset path", {
  skip_if_no_python()
  set.seed(31)
  X <- matrix(round(runif(300 * 12), 1), 300, 12)
  Y <- matrix(rbinom(8 * 300, 1, 0.1), 8, 300)
  batched <- nichenetfast:::`.py`()$activity$score_cells(
    X, Y, backend = "cpu", aupr_ties = TRUE
  )
  for (i in seq_len(nrow(Y))) {
    reference <- nichenetfast:::`.py`()$activity$score_ligand_matrix(
      X, as.logical(Y[i, ]), backend = "cpu", aupr_ties = TRUE
    )
    expect_equal(
      as.numeric(batched$aupr[i, ]),
      as.numeric(reference$aupr),
      tolerance = 1e-15
    )
    expect_equal(
      as.numeric(batched$auroc[i, ]),
      as.numeric(reference$auroc),
      tolerance = 1e-15
    )
    expect_lt(
      max(abs(
        as.numeric(batched$pearson[i, ]) -
          as.numeric(reference$pearson)
      )),
      1e-15
    )
  }
})

test_that("single-cell shared ordering handles degenerate cells", {
  skip_if_no_python()
  set.seed(32)
  X <- matrix(rnorm(80 * 5), 80, 5)
  Y <- rbind(rep(0, 80), rep(1, 80), rep(c(0, 1), 40))
  out <- nichenetfast:::`.py`()$activity$score_cells(
    X, Y, backend = "cpu", aupr_ties = TRUE
  )
  expect_true(all(is.nan(out$aupr[1, ])))
  expect_true(all(is.nan(out$auroc[1:2, ])))
  expect_true(all(is.finite(out$aupr[3, ])))
})

test_that("GPU matches CPU AUROC when CUDA is present", {
  skip_if_no_python()
  if (!isTRUE(tryCatch(cuda_available(), error = function(e) FALSE))) {
    skip("CUDA not available")
  }
  set.seed(4)
  X <- matrix(rnorm(300 * 8), 300, 8)
  y <- seq_len(300) %% 4 == 0
  cpu <- score_ligand_matrix(X, y, backend = "cpu")
  gpu <- score_ligand_matrix(X, y, backend = "gpu")
  expect_equal(as.numeric(cpu$auroc), as.numeric(gpu$auroc), tolerance = 1e-12)
  expect_equal(as.numeric(cpu$pearson), as.numeric(gpu$pearson), tolerance = 1e-12)
  expect_equal(as.numeric(cpu$aupr), as.numeric(gpu$aupr), tolerance = 1e-12)
})
