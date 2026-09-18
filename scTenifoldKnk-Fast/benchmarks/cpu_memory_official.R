# Official comparisons on matrices exported by cpu_memory.py; no data downloads.
# Rscript cpu_memory_official.R CASE FIXTURE OUTPUT N_KO JOBS LAMBDA [arrays]
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% c(6L, 7L))
case <- args[[1]]; fixture <- args[[2]]; output <- args[[3]]
n_ko <- as.integer(args[[4]]); jobs <- as.integer(args[[5]])
lambda <- as.numeric(args[[6]])
suppressPackageStartupMessages(library(scTenifoldNet))
net_version <- as.character(packageVersion("scTenifoldNet"))
knk_version <- NA_character_
if (case == "direction") {
  suppressPackageStartupMessages(library(scTenifoldKnk))
  knk_version <- as.character(packageVersion("scTenifoldKnk"))
}
counts <- as.matrix(read.csv(file.path(fixture, "counts.csv"), header=FALSE))
genes <- readLines(file.path(fixture, "names.txt"))
rownames(counts) <- genes
if (case %in% c("alignment", "scoring", "direction")) {
  wild <- as.matrix(read.csv(file.path(fixture, "wild.csv"), header=FALSE))
  rownames(wild) <- colnames(wild) <- genes
}
if (case == "networks") {
  draws <- as.matrix(read.csv(file.path(fixture, "cell_indices.csv"), header=FALSE))
}
gc()
started <- proc.time()
result <- switch(case,
  cpm = cpmNormalization(counts),
  direction = scTenifoldKnk:::strictDirection(wild, lambda=lambda),
  networks = lapply(seq_len(nrow(draws)), function(i) {
    subset <- counts[, draws[i, ], drop=FALSE]
    keep <- rowSums(subset) > 0
    net <- pcNet(subset[keep, , drop=FALSE], nComp=3, scaleScores=TRUE,
                 symmetric=FALSE, q=0.8, useRcpp=FALSE, nCores=jobs)
    full <- matrix(0, nrow(counts), nrow(counts))
    full[keep, keep] <- as.matrix(net)
    full
  }),
  alignment = {
    ko <- wild; ko[1, ] <- 0
    manifoldAlignment(wild, ko, d=2, nCores=jobs)
  },
  scoring = lapply(seq_len(n_ko), function(i) {
    ko <- wild; ko[i, ] <- 0
    ma <- manifoldAlignment(wild, ko, d=2, nCores=jobs)
    list(knockout=ko, manifold=ma, regulation=dRegulation(ma))
  }),
  stop("unsupported case")
)
elapsed <- proc.time() - started
dir.create(output, recursive=TRUE, showWarnings=FALSE)
write.csv(data.frame(case=case, genes=nrow(counts), cells=ncol(counts), jobs=jobs,
                     net_version=net_version, knk_version=knk_version,
                     wall_s=unname(elapsed[["elapsed"]]),
                     cpu_s=unname(elapsed[["user.self"]] + elapsed[["sys.self"]])),
          file.path(output, "timing.csv"), row.names=FALSE)
writeLines(capture.output(sessionInfo()), file.path(output, "sessionInfo.txt"))
if (length(args) == 6L || args[[7]] != "arrays") quit(save="no", status=0)
saveRDS(result, file.path(output, "result.rds"), compress=FALSE)
if (case == "scoring") {
  for (i in seq_along(result)) {
    write.csv(result[[i]]$manifold, file.path(output, paste0("manifold_", i - 1L, ".csv")))
    write.csv(result[[i]]$regulation, file.path(output, paste0("regulation_", i - 1L, ".csv")), row.names=FALSE)
  }
} else if (case == "networks") {
  for (i in seq_along(result)) write.csv(result[[i]], file.path(output, paste0("network_", i - 1L, ".csv")), row.names=FALSE)
} else {
  write.csv(as.matrix(result), file.path(output, "result.csv"), row.names=FALSE)
}
