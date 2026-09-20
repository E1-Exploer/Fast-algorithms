# Run the unmodified author's distance-stage expressions, stopping before CDF.
# The source file itself is neither rewritten nor replaced.
args <- commandArgs(trailingOnly = TRUE)
source(args[1])
library(jsonlite)
settings <- fromJSON(args[3], simplifyVector = FALSE)
con <- file(args[2], "rb")
x <- matrix(readBin(con, "double", n = settings$cells * settings$genes,
                    size = 8, endian = "little"), nrow = settings$cells, byrow = TRUE)
close(con)
sets <- lapply(settings$sets, function(s) as.integer(unlist(s)) + 1L)
distance_only <- vam
statements <- as.list(body(vam))
is_calibration <- vapply(statements, function(s) is.call(s) &&
                         identical(s[[1]], as.name("if")) &&
                         identical(s[[2]], as.name("gamma")), logical(1))
boundary <- which(is_calibration)[1]
body(distance_only) <- as.call(c(statements[seq_len(boundary - 1L)],
                               list(quote(return(mahalanobis.sq)))))
elapsed <- numeric(settings$repeats)
for (i in seq_len(settings$repeats)) {
  before <- proc.time()[["elapsed"]]
  distances <- vapply(sets, function(indices) {
    distance_only(x[, indices, drop = FALSE], center = FALSE)
  }, numeric(nrow(x)))
  elapsed[i] <- proc.time()[["elapsed"]] - before
}
con <- file(args[4], "wb")
writeBin(as.double(t(distances)), con, size = 8, endian = "little")
close(con)
cat(toJSON(list(arm = "author_R_distance_stage", seconds = elapsed,
               median_seconds = median(elapsed)), auto_unbox = TRUE))
