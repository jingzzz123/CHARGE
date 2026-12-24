# Select SNPs once across all mice for both groups.
prepare_mice <- function(directory, genes) {
  data <- new.env(parent = emptyenv())
  load(file.path(directory, "mice_processed_liver.rda"), envir = data)
  map <- read.delim(file.path(directory, "gene_map.txt"), colClasses = "character")
  x <- data$x
  z <- data$z
  y <- data$y
  if (!is.matrix(x) || !is.matrix(z) || nrow(x) != nrow(z) ||
      length(y) != nrow(x) || !identical(rownames(x), rownames(z)) ||
      any(!is.finite(y))) stop("Check the order, dimensions and weights of the mice.")

  # Use the first available probe in map order.
  map <- map[map$ID %in% colnames(x), ]
  ids <- map$ID[match(genes, toupper(map$Gene.Symbol))]
  if (anyNA(ids) || anyDuplicated(ids)) stop("Missing or repeated expression probes.")
  Y <- x[, ids, drop = FALSE]
  colnames(Y) <- genes
  if (any(!is.finite(Y))) stop("Non-finite expression measurements.")

  cutoff <- median(y)
  lean <- y < cutoff
  z <- z[, !duplicated(t(z)), drop = FALSE]
  unique_snps <- function(rows) colnames(z)[!duplicated(t(z[rows, , drop = FALSE]))]
  pool <- intersect(unique_snps(!lean), unique_snps(lean))
  selected <- vector("list", length(genes))
  for (j in seq_along(genes)) {
    r <- cor(z[, pool, drop = FALSE], Y[, j], use = "pairwise.complete.obs")[, 1]
    ranked <- order(abs(r), decreasing = TRUE, na.last = NA)
    if (length(ranked) < 2L) stop("Too few eligible SNPs for ", genes[j])
    chosen <- ranked[1:2]
    selected[[j]] <- data.frame(gene = genes[j], probe = ids[j], SNP = pool[chosen],
                                correlation = unname(r[chosen]))
    pool <- pool[-chosen]
  }
  selected <- do.call(rbind, selected)
  X <- z[, selected$SNP, drop = FALSE]
  if (any(!is.finite(X)) || anyDuplicated(colnames(X))) stop("Invalid SNP matrix.")
  list(X = X, Y = Y, selected = selected, cutoff = cutoff,
       groups = list(lean = lean, obese = !lean))
}

fit_group <- function(X, Y, group, cutoff) {
  n <- nrow(X)
  q <- ncol(X)
  p <- ncol(Y)
  Xc <- scale(X, center = TRUE, scale = FALSE)
  if (qr(X)$rank < q || qr(Xc)$rank < q) stop("Rank-deficient SNP matrix in ", group)

  residuals <- qr.resid(qr(X), Y)
  pairs <- which(upper.tri(matrix(0, p, p), diag = TRUE), arr.ind = TRUE)
  products <- residuals[, pairs[, 1], drop = FALSE] * residuals[, pairs[, 2], drop = FALSE]
  h <- crossprod(Xc, products) / n
  colnames(h) <- sprintf("(%d,%d)", pairs[, 1], pairs[, 2])
  height <- charge$topological_order(h, p, n)
  index <- charge$gmm_index(height, q)

  # Initialize joint GMM with order-constrained OLS.
  D <- cbind(X, Y)
  theta0 <- numeric(max(index$idx))
  theta0[seq_len(q)] <- colMeans(X)
  for (j in seq_len(p)) {
    k <- which(index$idx[, j] > 0)
    theta0[index$idx[k, j]] <- qr.solve(D[, k, drop = FALSE], Y[, j])
  }
  theta <- charge$joint_gmm(theta0, Y, X, index)
  if (any(!is.finite(theta))) stop("Non-finite GMM coefficients in ", group)

  m <- charge$gmm_moments(theta, Y, X, index, individual = TRUE)
  decomp <- qr(m$G, LAPACK = TRUE)
  d <- abs(diag(qr.R(decomp)))
  if (any(d <= max(dim(m$G)) * .Machine$double.eps * max(d))) {
    stop("Rank-deficient GMM Jacobian in ", group)
  }
  influence <- qr.coef(decomp, t(m$Q) - m$g)
  se <- sqrt(rowMeans(influence^2) / n)
  if (any(!is.finite(se)) || any(se <= 0)) stop("Invalid GMM standard errors in ", group)
  score <- max(abs(qr.qty(decomp, m$g)[seq_along(theta)]))
  if (!is.finite(score) || score > 1e-5) stop("Check GMM convergence in ", group)

  # Save all estimable coefficients before edge selection.
  idx <- index$idx[q + seq_len(p), , drop = FALSE]
  ij <- which(idx > 0L, arr.ind = TRUE)
  genes <- colnames(Y)
  list(coefficients = data.frame(group = rep.int(group, nrow(ij)),
                                 from = genes[ij[, 1]], to = genes[ij[, 2]],
                                 estimate = theta[idx[ij]], se = se[idx[ij]]),
       heights = data.frame(group = group, gene = genes, height = height),
       diagnostics = data.frame(group = group, n = n, median_weight = cutoff,
                                moments = length(m$g), parameters = length(theta),
                                objective = sum(m$g^2), score = score))
}

fit_mice <- function(directory, genes) {
  input <- prepare_mice(directory, genes)
  fits <- lapply(names(input$groups), function(group) {
    rows <- input$groups[[group]]
    message("Fitting ", group, " mice (n = ", sum(rows), ")")
    fit_group(input$X[rows, , drop = FALSE], input$Y[rows, , drop = FALSE], group, input$cutoff)
  })
  bind <- function(name) do.call(rbind, lapply(fits, "[[", name))
  list(selected_snps = input$selected, coefficients = bind("coefficients"),
       heights = bind("heights"), diagnostics = bind("diagnostics"))
}
