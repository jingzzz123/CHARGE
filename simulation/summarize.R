summarize_runs <- function(x, out) {
  stopifnot(nrow(x) > 0, !anyDuplicated(x[c("graph", "n", "rep")]), !anyNA(x))
  keys <- unique(x[c("graph", "n")])
  keys <- keys[order(match(keys$graph, c("random", "hub", "chain")), keys$n), ]
  names_in_file <- c("CHARGE", "LiNGAM", "RFCI", "LRpS_GES")
  metrics <- c("FDR", "TPR", "SHD", "JI")
  loss <- scores <- list()
  for (i in seq_len(nrow(keys))) {
    k <- keys[i, , drop = FALSE]
    r <- x[x$graph == k$graph & x$n == k$n, ]
    key <- data.frame(k, repetitions = nrow(r))
    loss[[i]] <- data.frame(key, CHARGE = mean(r$CHARGE_loss), LiNGAM = mean(r$LiNGAM_loss))
    for (m in names_in_file) {
      avg <- colMeans(r[paste(m, metrics, sep = ".")])
      names(avg) <- metrics
      scores[[length(scores) + 1L]] <- data.frame(key, method = sub("_", "-", m), as.list(avg))
    }
  }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write.csv(do.call(rbind, loss), file.path(out, "floss.csv"), row.names = FALSE, quote = FALSE)
  write.csv(do.call(rbind, scores), file.path(out, "structure.csv"), row.names = FALSE, quote = FALSE)
  message("Summarized ", nrow(x), " replications in ", nrow(keys), " conditions.")
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  file <- if (length(args) >= 1L) args[1] else "generated/simulation/replicates.csv"
  out <- if (length(args) >= 2L) args[2] else "generated/simulation"
  if (length(args) > 2L) stop("Usage: Rscript simulation/summarize.R [replicates.csv] [out]")
  if (!file.exists(file)) stop("Missing replicates.csv. Run a simulation first or supply its path.")
  summarize_runs(read.csv(file), out)
}
