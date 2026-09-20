# Direct baseline: unmodified upstream Geary.cpp, plus average-rank preprocessing.
args <- commandArgs(trailingOnly = TRUE)
input_dir <- args[[1]]
source_path <- args[[2]]
repeats <- as.integer(args[[3]])
inner <- as.integer(args[[4]])
Rcpp::sourceCpp(source_path)
scores <- as.matrix(read.table(file.path(input_dir, "scores.tsv"), header = FALSE))
indices <- as.matrix(read.table(file.path(input_dir, "indices.tsv"), header = FALSE))
weights <- as.matrix(read.table(file.path(input_dir, "weights.tsv"), header = FALSE))
rank_scores <- function(x) {
    # VISION uses this exact matrixStats function, not base::rank as a shortcut.
    matrixStats::colRanks(x, preserveShape = TRUE, ties.method = "average")
}
ranked <- rank_scores(scores)
kernel <- function() geary_sparse_all(t(ranked), indices, weights)
with_rank <- function() 1 - geary_sparse_all(t(rank_scores(scores)), indices, weights)
write.table(kernel(), file.path(input_dir, "official_c.tsv"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(with_rank(), file.path(input_dir, "official_consistency.tsv"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)
measure <- function(f) {
    invisible(f())
    vapply(seq_len(repeats), function(i) {
        invisible(gc())
        system.time(for (j in seq_len(inner)) invisible(f()))[["elapsed"]] / inner
    }, numeric(1))
}
timings <- data.frame(kernel_seconds = measure(kernel),
                      rank_and_kernel_seconds = measure(with_rank))
write.table(timings, file.path(input_dir, "official_times.tsv"),
            quote = FALSE, row.names = FALSE, sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(input_dir, "official_session.txt"))
