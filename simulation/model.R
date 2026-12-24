# Replaying a saved random stream requires the same draw order.
generate_data <- function(graph, n) {
  p <- 10L
  q <- 2L * p
  r <- 3L
  A <- matrix(0, p, p)
  if (graph == "chain") {
    A[cbind(1:9, 2:10)] <- 1
  } else if (graph == "hub") {
    A[1, 2:p] <- 1
  } else if (graph == "random") {
    prob <- 1 / (1.5 * p)
    A <- matrix(sample(c(1, 0), p * p, replace = TRUE, prob = c(prob, 1 - prob)), p, p)
    A[lower.tri(A, diag = TRUE)] <- 0
  } else {
    stop("Unknown graph: ", graph)
  }

  W <- matrix(3, q, p)
  V <- A * matrix(runif(p * p, .8, 1.2) * sample(c(-1, 1), p * p, replace = TRUE), p, p)
  Gamma <- matrix(runif(r * p, .5, 1) * sample(c(-1, 1), r * p, replace = TRUE), r, p)
  U <- matrix(rnorm(r * n), ncol = r)
  eta <- matrix(rnorm(p * n), ncol = p)
  X <- matrix(sample(1:3, n * q, replace = TRUE, prob = c(.6, .2, .2)), nrow = n)

  scale <- sqrt(2) * (1 + (X[, 1:p] - 1) * (X[, (p + 1):q] - 1))
  xi <- scale * eta
  Y <- (X %*% W + U %*% Gamma + xi) %*% solve(diag(p) - V)
  list(X = X, Y = Y, V = V)
}

# Count each undirected edge once and accept either true direction.
score_graph <- function(truth, estimated) {
  truth <- truth != 0
  adj <- estimated != 0
  tp <- sum(adj & truth)
  selected <- sum(adj) - sum(adj & t(adj)) / 2
  false <- selected - tp
  missing <- sum(truth) - tp
  shd <- false + missing
  c(
    FDR = false / max(1, selected), TPR = if (any(truth)) tp / sum(truth) else 1,
    SHD = shd, JI = if (tp + shd > 0) tp / (tp + shd) else 1
  )
}

# Each method gets its own time limit.
fit_sample <- function(data, timed) {
  X <- data$X
  Y <- data$Y
  V <- data$V
  j <- seq_len(ncol(Y))
  ch <- timed("CHARGE", our_method(X, Y, method = "joint"))
  li <- timed("LiNGAM", pcalg::lingam(cbind(Y, X)))
  B <- t(li$Bpruned)[j, j]
  li_edges <- as(li, "amat")[j, j]
  both <- cbind(Y, X)
  pag <- timed("RFCI", pcalg::rfci(
    suffStat = list(C = cor(both), n = nrow(both)), p = ncol(both),
    skel.method = "stable", indepTest = pcalg::gaussCItest, alpha = 0.001, verbose = FALSE
  ))
  # P[i,j] marks j. Admit i -> j if i can be a tail and j an arrowhead.
  P <- pag@amat[j, j, drop = FALSE]
  rfci_edges <- (P == 1L | P == 2L) & (t(P) == 1L | t(P) == 3L)
  ges_edges <- timed("LRpS-GES", lrps_ges(Y))
  list(
    V = V, CHARGE = ch$U_raw, CHARGE_se = ch$se_U, heights = ch$height,
    LiNGAM = B, PAG = unname(pag@amat[j, j]),
    adj = list(
      CHARGE = ch$E_hat, LiNGAM = unname(li_edges),
      RFCI = unname(rfci_edges), LRpS_GES = unname(ges_edges)
    )
  )
}

score_fit <- function(fit) {
  metrics <- unlist(lapply(fit$adj, function(a) score_graph(fit$V, a)))
  result <- c(
    true_edges = sum(fit$V != 0), CHARGE_loss = norm(fit$V - fit$CHARGE, "F"),
    LiNGAM_loss = norm(fit$V - fit$LiNGAM, "F"), metrics
  )
  stopifnot(length(result) == 19L, all(is.finite(result)))
  result
}

# LRpS-GES covariance transformation and BIC search adapted from
# https://github.com/benjaminfrot/lrpsadmm-examples/tree/master/utils
# (generate_data_for_GES.R and run_GES.R).
lrps_ges <- function(Y) {
  y <- scale(Y)
  n <- nrow(y)
  p <- ncol(y)
  cv <- lrpsadmm::lrpsadmm.cv(
    X = y, gammas = c(.05, .07, .1, .12, .15, .17, .2), covariance.estimator = cor,
    n.folds = 5, verbose = FALSE, n.lambdas = 40, lambda.ratio = 1e-4, backend = "RcppEigen"
  )
  sigma <- solve(cv$best.fit$fit$S)
  # Match the sample covariance to sigma for GES.
  z <- mvtnorm::rmvnorm(max(n, 2 * p), mean = rep(0, p), sigma = sigma)
  tr <- eigen(sigma)
  empir <- eigen(cov(z))
  target <- tr$vectors %*% sqrt(diag(tr$values))
  observed <- empir$vectors %*% sqrt(diag(empir$values))
  obs <- as.data.frame(t(target %*% solve(observed, t(z))))
  fit_at <- function(lambda) {
    score <- new("GaussL0penObsScore", obs, lambda = lambda)
    pcalg::ges(score)
  }
  lambda <- 1e5
  criterion <- penalties <- numeric()
  repeat {
    fit <- fit_at(lambda)
    if (sum(as(fit$essgraph, "matrix")) > 0) {
      net <- bnlearn::empty.graph(colnames(obs))
      bnlearn::amat(net) <- as(fit$repr, "matrix")
      model <- bnlearn::bn.fit(net, obs)
      criterion <- c(criterion, BIC(model, data = obs))
      penalties <- c(penalties, lambda)
      if (sum(bnlearn::amat(model) != 0) / choose(p, 2) > .5) break
    }
    lambda <- lambda / 1.1
  }
  best <- fit_at(penalties[which.max(criterion)])
  as(best$essgraph, "matrix") * 1
}
