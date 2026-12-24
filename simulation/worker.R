# A separate worker lets run.R stop fits that ignore R interrupts.
args <- commandArgs(trailingOnly = TRUE)
job <- args[1]
request <- readRDS(file.path(job, "input.rds"))
suppressPackageStartupMessages({
  library(lrpsadmm)
  library(mvtnorm)
  library(bnlearn)
  library(pcalg)
})
source("R/charge.R")
source("simulation/model.R")

# Publish each start time atomically so run.R reads a complete timestamp.
timed <- function(method, calculation) {
  stamp <- file.path(job, paste0(method, ".start"))
  now <- as.numeric(Sys.time())
  writeLines(sprintf("%.6f", now), paste0(stamp, ".part"))
  stopifnot(file.rename(paste0(stamp, ".part"), stamp))
  t0 <- proc.time()[3]
  value <- force(calculation)
  elapsed <- max(as.numeric(Sys.time()) - now, as.numeric(proc.time()[3] - t0))
  # Catch timeouts between polls.
  if (elapsed > request$limit) {
    writeLines(method, file.path(job, "late"))
    quit(save = "no", status = 124L)
  }
  file.create(paste0(stamp, ".done"))
  value
}

.Random.seed <- request$state
data <- generate_data(request$graph, request$n)
fit <- fit_sample(data, timed)
saveRDS(list(scores = score_fit(fit), fit = fit), file.path(job, "output.rds"))
