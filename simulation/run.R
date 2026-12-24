source("simulation/summarize.R")

# Limit each method to 300 seconds to prevent long RFCI fits from blocking the run.
attempt <- function(graph, n, state, limit = 300) {
  job <- tempfile("charge-")
  stopifnot(dir.create(job))
  on.exit(unlink(job, recursive = TRUE))
  saveRDS(list(graph = graph, n = n, state = state, limit = limit), file.path(job, "input.rds"))
  log <- file.path(job, "worker.log")
  exe <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  child <- processx::process$new(exe, c("--vanilla", "simulation/worker.R", job),
    stdout = log, stderr = "2>&1", windows_hide_window = TRUE
  )
  on.exit(if (child$is_alive()) child$kill(), add = TRUE, after = FALSE)
  while (child$is_alive()) {
    child$wait(timeout = 100L)
    markers <- list.files(job, pattern = "[.]start$", full.names = TRUE)
    for (path in markers) {
      done <- paste0(path, ".done")
      if (file.exists(done)) next
      start <- tryCatch(suppressWarnings(as.numeric(readLines(path, n = 1))),
        error = function(e) NA_real_
      )
      if (length(start) != 1L || !is.finite(start)) next
      if (as.numeric(Sys.time()) - start > limit && !file.exists(done) && child$is_alive()) {
        child$kill()
        child$wait(timeout = 5000L)
        return(list(timeout = sub("[.]start$", "", basename(path))))
      }
    }
  }
  if (file.exists(file.path(job, "late"))) {
    return(list(timeout = readLines(file.path(job, "late"))))
  }
  if (child$get_exit_status() != 0L || !file.exists(file.path(job, "output.rds"))) {
    stop(paste(readLines(log, warn = FALSE), collapse = "\n"))
  }
  readRDS(file.path(job, "output.rds"))
}

one_replication <- function(record, fresh) {
  state <- as.integer(record[paste0("state", 0:6)])
  repeat {
    result <- attempt(record$graph, record$n, state)
    if (is.null(result$timeout)) break
    label <- sprintf("%s, %s, n=%s, rep=%s", result$timeout, record$graph, record$n, record$rep)
    # Replay stops on timeout. Fresh runs redraw one shared sample for all methods.
    if (!fresh) stop("Replay timed out at ", label, ". The saved draw has been preserved.")
    message("300 s exceeded: ", label, ". Redrawing for all methods.")
    state <- parallel::nextRNGSubStream(state)
    record$redraws <- record$redraws + 1L
  }
  record[paste0("state", 0:6)] <- as.list(state)
  scores <- data.frame(record[c("graph", "n", "rep")], as.list(result$scores))
  list(scores = scores, stream = record, fit = result$fit)
}

run_study <- function(mode, workers, out, streams_path = "generated/simulation/streams.csv") {
  options(warn = 1)
  if (!mode %in% c("--replay", "--fresh")) stop("Use --replay or --fresh.")
  if (length(workers) != 1L || is.na(workers) || workers < 1L) stop("Workers must be a positive integer.")
  packages <- c("processx", "lrpsadmm", "mvtnorm", "bnlearn", "pcalg")
  missing <- setdiff(packages, rownames(installed.packages()))
  if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "), ". See simulation/README.md.")
  fresh <- mode == "--fresh"
  if (fresh) {
    plan <- expand.grid(
      rep = 1:100, n = 1000L * (1:5), graph = c("chain", "random", "hub"),
      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
    )
    plan <- plan[c("graph", "n", "rep")]
    RNGkind("L'Ecuyer-CMRG")
    invisible(runif(1L))
    state <- .Random.seed
    seeds <- matrix(0L, nrow(plan), 7L, dimnames = list(NULL, paste0("state", 0:6)))
    for (i in seq_len(nrow(plan))) {
      seeds[i, ] <- state
      state <- parallel::nextRNGStream(state)
    }
    plan <- data.frame(plan, redraws = 0L, seeds)
  } else {
    if (!file.exists(streams_path)) {
      stop("Replay needs a local streams.csv from a completed run. Run --fresh first or supply its path as argument 4.")
    }
    plan <- read.csv(streams_path)
    stopifnot(nrow(plan) == 1500L, !anyDuplicated(plan[c("graph", "n", "rep")]))
  }
  if (file.exists(out)) stop("Choose a new output directory: ", out)
  stopifnot(dir.create(out, recursive = TRUE))
  write.csv(plan, file.path(out, "plan.csv"), row.names = FALSE, quote = FALSE)
  workers <- min(15L, workers, nrow(plan))
  if (workers > 1L) {
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterExport(cl, c("attempt", "one_replication"), envir = environment())
    parallel::clusterCall(cl, setwd, getwd())
  }
  ids <- order(plan$rep, plan$n, plan$graph)
  width <- 15L
  scores <- streams <- fits <- vector("list", nrow(plan))
  names(fits) <- paste(plan$graph, plan$n, plan$rep, sep = "/")
  for (start in seq(1L, length(ids), by = width)) {
    idx <- ids[start:min(length(ids), start + width - 1L)]
    records <- lapply(idx, function(i) plan[i, , drop = FALSE])
    results <- if (workers == 1L) {
      lapply(records, one_replication, fresh)
    } else {
      parallel::parLapplyLB(cl, records, one_replication, fresh)
    }
    fits[idx] <- lapply(results, "[[", "fit")
    scores[idx] <- lapply(results, "[[", "scores")
    streams[idx] <- lapply(results, "[[", "stream")
    done <- do.call(rbind, scores)
    write.csv(done, file.path(out, "replicates.csv"), row.names = FALSE, quote = FALSE)
    write.csv(do.call(rbind, streams), file.path(out, "streams.csv"), row.names = FALSE, quote = FALSE)
    cat(sprintf("%d/%d samples completed.\n", nrow(done), nrow(plan)))
    if (nrow(done) %% 150L == 0L || nrow(done) == nrow(plan)) {
      print(aggregate(cbind(CHARGE_loss, LiNGAM_loss) ~ graph + n, done, mean))
    }
  }
  saveRDS(fits, file.path(out, "estimates.rds"))
  summarize_runs(done, out)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  usage <- "Usage: Rscript simulation/run.R (--replay|--fresh) [workers] [out] [streams.csv for --replay]"
  if (!length(args)) {
    message(usage)
    quit(save = "no", status = 0L)
  }
  if (length(args) > 4L || (length(args) == 4L && args[1] != "--replay")) stop(usage)
  mode <- args[1]
  workers <- if (length(args) >= 2L) as.integer(args[2]) else 1L
  out <- if (length(args) >= 3L) args[3] else tempfile(paste0(sub("^--", "", mode), "-"), tmpdir = "generated")
  message("Output: ", out)
  if (length(args) == 4L) run_study(mode, workers, out, args[4]) else run_study(mode, workers, out)
}
