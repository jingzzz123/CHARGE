# Exercise the application with independent synthetic inputs only.
# This example never reads CHARGE_MOUSE_DATA or the study files.
source("application/run.R")

run_demo <- function(out) {
  input <- tempfile("charge-demo-")
  stopifnot(dir.create(input))
  on.exit(unlink(input, recursive = TRUE))
  set.seed(1729)
  n <- 480L
  p <- nrow(gene_layout)
  z <- matrix(sample(-1:1, n * 2L * p, replace = TRUE), nrow = n)
  colnames(z) <- paste0("marker", seq_len(ncol(z)))
  a <- z[, seq_len(p)]
  b <- z[, p + seq_len(p)]
  x <- a + b + (1 + 0.8 * a) * matrix(rnorm(n * p), nrow = n)
  x[, 2] <- x[, 2] + x[, 1]
  x[, 4] <- x[, 4] - x[, 3]
  colnames(x) <- paste0("probe", seq_len(p))
  y <- rnorm(n)
  map <- data.frame(ID = colnames(x), Gene.Symbol = rownames(gene_layout))
  save(x, y, z, file = file.path(input, "mice_processed_liver.rda"))
  write.table(map, file.path(input, "gene_map.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

  message("Synthetic demonstration only. These outputs are unrelated to the study results.")
  run_application(out, input)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 1L) stop("Usage: Rscript application/demo.R [output_dir]")
  run_demo(if (length(args)) args[1] else file.path("generated", "demo"))
}
