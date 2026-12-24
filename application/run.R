charge <- new.env(parent = asNamespace("stats"))
source(file.path("R", "charge.R"), local = charge)
source(file.path("application", "plot.R"))
source(file.path("application", "fit.R"))

run_application <- function(out, input) {
  if (!nzchar(input)) {
    stop(paste(
      "The authors can provide the preprocessed mouse obesity data upon reasonable request.",
      "Set CHARGE_MOUSE_DATA or pass the input directory as the second argument.",
      "See application/README.md or run Rscript --vanilla application/demo.R for a synthetic example."
    ), call. = FALSE)
  }
  required <- c("mice_processed_liver.rda", "gene_map.txt")
  paths <- file.path(input, required)
  missing <- required[!file.exists(paths) | dir.exists(paths) | file.access(paths, 4) != 0]
  if (length(missing)) {
    stop("Missing or unreadable local input(s): ", paste(missing, collapse = ", "),
         ". See application/README.md.", call. = FALSE)
  }
  if (!nzchar(out) || (file.exists(out) && !dir.exists(out))) stop("Invalid output path.")
  if (dir.exists(out) && length(list.files(out, all.files = TRUE, no.. = TRUE))) {
    stop("Choose an empty or new output directory.")
  }

  tables <- fit_mice(input, rownames(gene_layout))
  edges <- list()
  for (group in c("lean", "obese")) {
    co <- tables$coefficients[tables$coefficients$group == group, ]
    h <- tables$heights[tables$heights$group == group, ]
    height <- setNames(h$height, h$gene)
    n <- tables$diagnostics$n[tables$diagnostics$group == group]
    stopifnot(length(n) == 1L, identical(names(height), rownames(gene_layout)),
              all(height[co$from] > height[co$to]), all(is.finite(co$estimate)),
              all(is.finite(co$se)), all(co$se > 0))
    co$z <- co$estimate / co$se
    keep <- charge$infdag(as.matrix(abs(co$z)), n)[, 1] != 0
    edges[[group]] <- co[keep, c("from", "to", "estimate", "se", "z")]
    message(group, " mice: n = ", n, ", edges = ", sum(keep))
  }

  if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create output directory.")
  for (name in names(tables)) {
    write.csv(tables[[name]], file.path(out, paste0(name, ".csv")), row.names = FALSE)
  }
  for (group in names(edges)) {
    write.csv(edges[[group]], file.path(out, paste0("edges_", group, ".csv")), row.names = FALSE)
    plot_network(edges[[group]], file.path(out, paste0("dag_", group, "_mice.pdf")))
  }
  message("Results written to ", out)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L) stop("Usage: Rscript application/run.R [output_dir] [input_dir]")
  out <- if (length(args)) args[1] else file.path("generated", "application")
  input <- if (length(args) == 2L) args[2] else Sys.getenv("CHARGE_MOUSE_DATA")
  run_application(out, input)
}
