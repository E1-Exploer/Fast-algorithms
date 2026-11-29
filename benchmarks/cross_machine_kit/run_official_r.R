#!/usr/bin/env Rscript
# Official R arm helper for Section 3.5 cross-machine benchmarks.
# Usage: Rscript run_official_r.R <algo> <params_json> <repeats> <n_cores> <out_json>

suppressPackageStartupMessages({
  args <- commandArgs(trailingOnly = TRUE)
})

if (length(args) < 5) {
  stop("Usage: Rscript run_official_r.R <algo> <params_json> <repeats> <n_cores> <out_json>")
}

algo <- args[1]
params_path <- args[2]
repeats <- as.integer(args[3])
n_cores <- as.integer(args[4])
out_path <- args[5]

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("R package 'jsonlite' is required.")
}

params <- jsonlite::fromJSON(params_path)

write_result <- function(status, times = numeric(0), extra = list()) {
  res <- c(list(
    algo = algo,
    status = status,
    n_cores = n_cores,
    times = as.list(times),
    median_s = if (length(times) > 0) stats::median(times) else NA_real_,
    r_version = paste(R.version$major, R.version$minor, sep = ".")
  ), extra)
  jsonlite::write_json(res, out_path, auto_unbox = TRUE, pretty = TRUE, digits = 8)
  quit(save = "no", status = 0)
}

time_fn <- function(fn, n_rep, warmup = TRUE) {
  if (warmup) {
    invisible(fn())
  }
  ts <- numeric(n_rep)
  for (i in seq_len(n_rep)) {
    t0 <- proc.time()[["elapsed"]]
    invisible(fn())
    ts[i] <- proc.time()[["elapsed"]] - t0
  }
  ts
}

set.seed(42)

tryCatch({
  if (algo == "AUCell") {
    if (!requireNamespace("AUCell", quietly = TRUE)) {
      write_result("official_missing", extra = list(error = "AUCell not installed"))
    }
    suppressPackageStartupMessages(library(AUCell))
    n_cells <- as.integer(params$n_cells)
    n_genes <- as.integer(params$n_genes)
    n_sets  <- as.integer(params$n_sets)
    set_sz  <- as.integer(params$set_size)

    mat <- matrix(rpois(n_genes * n_cells, lambda = 1.5) * 1.0, nrow = n_genes, ncol = n_cells)
    rownames(mat) <- paste0("G", seq_len(n_genes))
    colnames(mat) <- paste0("C", seq_len(n_cells))
    geneSets <- lapply(seq_len(n_sets), function(i) sample(rownames(mat), set_sz))
    names(geneSets) <- paste0("S", seq_len(n_sets))

    run_one <- function() {
      rankings <- AUCell_buildRankings(mat, plotStats = FALSE, verbose = FALSE, nCores = n_cores)
      AUCell_calcAUC(geneSets, rankings, verbose = FALSE, nCores = n_cores)
    }
    ts <- time_fn(run_one, repeats, warmup = TRUE)
    write_result("ok", ts)

  } else if (algo == "GSVA") {
    if (!requireNamespace("GSVA", quietly = TRUE)) {
      write_result("official_missing", extra = list(error = "GSVA not installed"))
    }
    suppressPackageStartupMessages(library(GSVA))
    n_samples <- as.integer(params$n_samples)
    n_genes   <- as.integer(params$n_genes)
    n_sets    <- as.integer(params$n_sets)
    set_sz    <- as.integer(params$set_size)

    mat <- matrix(rnorm(n_genes * n_samples), nrow = n_genes, ncol = n_samples)
    rownames(mat) <- paste0("G", seq_len(n_genes))
    colnames(mat) <- paste0("S", seq_len(n_samples))
    geneSets <- lapply(seq_len(n_sets), function(i) sample(rownames(mat), set_sz))
    names(geneSets) <- paste0("GS", seq_len(n_sets))

    run_one <- function() {
      if (exists("ssgseaParam", where = asNamespace("GSVA"), mode = "function")) {
        p <- GSVA::ssgseaParam(mat, geneSets)
        GSVA::gsva(p, verbose = FALSE)
      } else {
        GSVA::gsva(mat, geneSets, method = "ssgsea", verbose = FALSE)
      }
    }
    ts <- time_fn(run_one, repeats, warmup = TRUE)
    write_result("ok", ts)

  } else if (algo == "scTenifoldKnk") {
    if (!requireNamespace("scTenifoldKnk", quietly = TRUE)) {
      write_result("official_missing", extra = list(error = "scTenifoldKnk not installed"))
    }
    suppressPackageStartupMessages(library(scTenifoldKnk))
    n_cells <- as.integer(params$n_cells)
    n_genes <- as.integer(params$n_genes)
    n_ko    <- as.integer(params$n_ko)

    mat <- matrix(rpois(n_genes * n_cells, lambda = 2.0), nrow = n_genes, ncol = n_cells)
    rownames(mat) <- paste0("G", seq_len(n_genes))
    colnames(mat) <- paste0("C", seq_len(n_cells))
    ko_genes <- rownames(mat)[seq_len(min(n_ko, n_genes))]

    run_one <- function() {
      for (g in ko_genes) {
        scTenifoldKnk(
          countMatrix = mat, gKO = g, qc = FALSE,
          nc_nNet = 10, nc_nCells = min(500L, n_cells),
          nc_nComp = 3, nc_q = 0.95, td_K = 3, ma_nDim = 2,
          nCores = n_cores
        )
      }
    }
    # For large tier (>30s), warmup with 1 KO instead of full loop
    if (n_genes >= 200) {
      invisible(scTenifoldKnk(
        countMatrix = mat[1:40, 1:min(100, n_cells)], gKO = "G1", qc = FALSE,
        nc_nNet = 2, nc_nCells = min(50L, n_cells), nc_nComp = 3,
        nc_q = 0.95, td_K = 3, ma_nDim = 2, nCores = n_cores
      ))
      ts <- time_fn(run_one, repeats, warmup = FALSE)
    } else {
      ts <- time_fn(run_one, repeats, warmup = TRUE)
    }
    write_result("ok", ts)

  } else if (algo == "scTenifoldNet") {
    if (!requireNamespace("scTenifoldNet", quietly = TRUE)) {
      write_result("official_missing", extra = list(error = "scTenifoldNet not installed"))
    }
    suppressPackageStartupMessages(library(scTenifoldNet))
    n_cells   <- as.integer(params$n_cells)
    n_genes   <- as.integer(params$n_genes)
    nc_nNet   <- as.integer(params$nc_nNet)
    nc_nCells <- as.integer(min(params$nc_nCells, n_cells))

    matX <- matrix(rpois(n_genes * n_cells, lambda = 2.0), nrow = n_genes, ncol = n_cells)
    matY <- matrix(rpois(n_genes * n_cells, lambda = 2.0), nrow = n_genes, ncol = n_cells)
    rownames(matX) <- rownames(matY) <- paste0("G", seq_len(n_genes))
    colnames(matX) <- colnames(matY) <- paste0("C", seq_len(n_cells))

    run_one <- function() {
      scTenifoldNet(
        X = matX, Y = matY, qc = FALSE,
        nc_nNet = nc_nNet, nc_nCells = nc_nCells,
        nc_nComp = 3, nc_q = 0.95, td_K = 3, ma_nDim = 2,
        nCores = n_cores
      )
    }
    if (n_genes >= 200) {
      ts <- time_fn(run_one, repeats, warmup = FALSE)
    } else {
      ts <- time_fn(run_one, repeats, warmup = TRUE)
    }
    write_result("ok", ts)

  } else if (algo == "WGCNA") {
    if (!requireNamespace("WGCNA", quietly = TRUE)) {
      write_result("official_missing", extra = list(error = "WGCNA not installed"))
    }
    suppressPackageStartupMessages(library(WGCNA))
    WGCNA::disableWGCNAThreads()
    n <- as.integer(params$n)
    A <- matrix(runif(n * n), nrow = n, ncol = n)
    A <- 0.5 * (A + t(A))
    diag(A) <- 1.0

    run_one <- function() {
      WGCNA::TOMsimilarity(A, TOMType = "unsigned", verbose = 0)
    }
    ts <- time_fn(run_one, repeats, warmup = TRUE)
    write_result("ok", ts)

  } else if (algo == "NicheNet") {
    if (!requireNamespace("nichenetr", quietly = TRUE)) {
      write_result("official_missing", extra = list(error = "nichenetr not installed"))
    }
    suppressPackageStartupMessages(library(nichenetr))
    n_lig  <- as.integer(params$n_ligands)
    n_gs   <- as.integer(params$n_geneset)
    n_bg   <- as.integer(params$n_background)
    n_g    <- as.integer(params$n_genes)

    mat <- matrix(runif(n_g * n_lig), nrow = n_g, ncol = n_lig)
    rownames(mat) <- paste0("G", seq_len(n_g))
    colnames(mat) <- paste0("L", seq_len(n_lig))
    geneset <- rownames(mat)[seq_len(n_gs)]
    bg <- rownames(mat)[seq_len(min(n_bg, n_g))]
    ligs <- colnames(mat)

    run_official <- function() {
      nichenetr::predict_ligand_activities(
        geneset = geneset,
        background_expressed_genes = bg,
        ligand_target_matrix = mat,
        potential_ligands = ligs,
        single = TRUE
      )
    }
    ts_off <- time_fn(run_official, repeats, warmup = TRUE)

    # Also time nichenetfast if installed/available in legacy dir
    ts_fast <- numeric(0)
    fast_status <- "fast_missing"
    legacy_dir <- params$nichenetfast_dir
    if (!is.null(legacy_dir) && dir.exists(legacy_dir) && requireNamespace("pkgload", quietly = TRUE)) {
      pkgload::load_all(legacy_dir, quiet = TRUE)
      run_fast <- function() {
        nichenetfast::predict_ligand_activities(
          geneset = geneset,
          background_expressed_genes = bg,
          ligand_target_matrix = mat,
          potential_ligands = ligs,
          single = TRUE
        )
      }
      ts_fast <- time_fn(run_fast, repeats, warmup = TRUE)
      fast_status <- "ok"
    } else if (requireNamespace("nichenetfast", quietly = TRUE)) {
      run_fast <- function() {
        nichenetfast::predict_ligand_activities(
          geneset = geneset,
          background_expressed_genes = bg,
          ligand_target_matrix = mat,
          potential_ligands = ligs,
          single = TRUE
        )
      }
      ts_fast <- time_fn(run_fast, repeats, warmup = TRUE)
      fast_status <- "ok"
    }

    write_result("ok", ts_off, extra = list(
      fast_status = fast_status,
      fast_times = as.list(ts_fast),
      fast_median_s = if (length(ts_fast) > 0) stats::median(ts_fast) else NA_real_
    ))

  } else if (algo == "CellChat") {
    if (!requireNamespace("CellChat", quietly = TRUE)) {
      write_result("official_missing", extra = list(error = "CellChat not installed"))
    }
    suppressPackageStartupMessages(library(CellChat))
    n_cells    <- as.integer(params$n_cells)
    n_clusters <- as.integer(params$n_clusters)
    n_genes    <- as.integer(params$n_genes)
    n_pairs    <- as.integer(params$n_pairs)
    n_boot     <- as.integer(params$n_boot)

    # Lightweight synthetic CellChat object matching exact dimensions
    mat <- Matrix::rsparsematrix(n_genes, n_cells, density = 0.15, rand.x = function(k) abs(rnorm(k, 1, 0.5)))
    rownames(mat) <- paste0("G", seq_len(n_genes))
    colnames(mat) <- paste0("C", seq_len(n_cells))
    meta <- data.frame(group = factor(paste0("K", ((seq_len(n_cells) - 1L) %% n_clusters) + 1L)), row.names = colnames(mat))

    lig_idx <- ((seq_len(n_pairs) - 1L) %% (n_genes %/% 2L)) + 1L
    rec_idx <- (n_genes %/% 2L) + ((seq_len(n_pairs) - 1L) %% (n_genes %/% 2L)) + 1L
    interaction_df <- data.frame(
      interaction_name = paste0("G", lig_idx, "_G", rec_idx),
      pathway_name = paste0("P", ((seq_len(n_pairs) - 1L) %% 20L) + 1L),
      ligand = paste0("G", lig_idx),
      receptor = paste0("G", rec_idx),
      agonist = "", antagonist = "", co_A_receptor = "", co_I_receptor = "",
      evidence = "synthetic", annotation = "Secreted Signaling",
      interaction_name_2 = paste0("G", lig_idx, " - G", rec_idx),
      stringsAsFactors = FALSE
    )
    rownames(interaction_df) <- interaction_df$interaction_name
    db <- list(
      interaction = interaction_df,
      complex = data.frame(row.names = character(0)),
      cofactor = data.frame(row.names = character(0)),
      geneInfo = data.frame(Symbol = rownames(mat), stringsAsFactors = FALSE)
    )

    run_one <- function() {
      cc <- createCellChat(object = mat, meta = meta, group.by = "group")
      cc@DB <- db
      cc <- subsetData(cc)
      cc@LR$LRsig <- interaction_df
      cc <- computeCommunProb(cc, type = "triMean", nboot = n_boot, raw.use = TRUE, population.size = FALSE)
      cc
    }
    ts <- time_fn(run_one, repeats, warmup = (n_cells <= 1000))
    write_result("ok", ts)

  } else {
    write_result("unsupported_algo", extra = list(error = paste("Unknown R algo:", algo)))
  }
}, error = function(e) {
  write_result("error", extra = list(error = conditionMessage(e)))
})
