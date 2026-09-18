suppressPackageStartupMessages(library(CSOmapR))

# Independent dense distance/count reference: exact integer coordinates keep
# tied-distance decisions independent of BLAS rounding in this short test.
check_significance <- function(coords, labels, k) {
  d <- as.matrix(dist(coords))
  diag(d) <- Inf
  cutoff <- median(apply(d, 1, function(x) sort(x)[k]))
  connected <- d <= cutoff
  types <- sort(unique(labels))
  expected <- matrix(0, length(types), length(types), dimnames=list(types, types))
  for (i in seq_along(types)) for (j in seq_along(types)) {
    expected[i,j] <- sum(connected[labels == types[i], labels == types[j]])
  }
  diag(expected) <- diag(expected) / 2
  for (block in c(1L, 7L, 512L)) {
    actual <- getSignificance(coords, labels, k=k, block_size=block)
    stopifnot(identical(actual$connections, expected), actual$topK == cutoff)
    lean <- getSignificance(coords, labels, k=k, block_size=block, detailed=FALSE)
    stopifnot(identical(actual$pvalue, lean$pvalue), identical(actual$qvalue, lean$qvalue),
              length(lean$detailed_connections) == 0L)
    pairs <- if (length(types)>1L) t(combn(types, 2)) else matrix(character(), 0L, 2L)
    pairs <- rbind(pairs, cbind(types, types))
    for (pair in seq_len(nrow(pairs))) {
      cell1 <- cell2 <- character()
      for (i in which(labels == pairs[pair,1])) {
        js <- which(connected[i,] & labels == pairs[pair,2])
        if (pairs[pair,1] == pairs[pair,2]) js <- js[js > i]
        cell1 <- c(cell1, rep(rownames(coords)[i], length(js)))
        cell2 <- c(cell2, rownames(coords)[js])
      }
      ref <- data.frame(cell1=cell1, cell2=cell2, stringsAsFactors=FALSE)
      stopifnot(identical(actual$detailed_connections[[paste(pairs[pair,], collapse="---")]], ref))
    }
  }
}
set.seed(31)
coords <- matrix(sample(-8:8, 150, replace=TRUE), 50, 3,
                 dimnames=list(paste0("c", 1:50), NULL))
check_significance(coords, rep(c("B", "A", "C", "D", "E"), 10), 3L)
check_significance(coords, rep("A", 50), 3L)
coords[,] <- 0 # ties and dense edge-buffer growth
check_significance(coords, rep(c("A", "B"), 25), 1L)
cat("significance: dense reference, ties, one group, detailed on/off, 3 block sizes passed\n")
