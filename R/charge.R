# U_raw[i, j] estimates V[i, j] for the edge i -> j.

topological_order <- function(h, p, n) {
  q <- nrow(h)
  removed_Y <- rep(FALSE, p)
  remain <- which(!removed_Y)
  height <- rep(0, p)
  if (p == 1) {
    return(height)
  }
  h_working <- h
  threshold <- sqrt(2.01 * log(n))
  while (!all(removed_Y)) {
    leaf <- c()
    F_all <- c()

    for (i in remain) {
      target_idx <- c()
      for (j in remain) {
        if (j < i) {
          target_idx <- c(target_idx, paste("(", as.character(j), ",", as.character(i), ")", sep = ""))
        } else if (j > i) {
          target_idx <- c(target_idx, paste("(", as.character(i), ",", as.character(j), ")", sep = ""))
        }
      }

      idx <- remain[-which(remain == i)]
      regressor_idx <- paste("(", as.character(idx), ",", as.character(idx), ")", sep = "")
      full_regressor_idx <- paste("(", as.character(remain), ",", as.character(remain), ")", sep = "")

      target <- as.matrix(h_working[, target_idx])
      regressor <- as.matrix(h_working[, regressor_idx])
      full_regressor <- as.matrix(h_working[, full_regressor_idx])

      fit_re <- lm(target ~ regressor + 0)
      fit_full <- lm(target ~ full_regressor + 0)

      res_re <- as.matrix(fit_re$residuals)
      res_full <- as.matrix(fit_full$residuals)
      rss_re <- apply(res_re, 2, FUN = function(x) {
        sum(x^2)
      })
      rss_full <- apply(res_full, 2, FUN = function(x) {
        sum(x^2)
      })
      F_hat <- max((rss_re - rss_full) / (rss_full + 10^(-6) / n))
      F_all <- c(F_all, F_hat)

      if (F_hat < threshold) {
        leaf <- c(leaf, i)
      }
    }
    if (length(leaf) == 0) {
      leaf <- remain[which.min(F_all)]
    }
    removed_Y[leaf] <- TRUE
    remain <- which(!removed_Y)
    height[remain] <- height[remain] + 1
    if (length(remain) <= 1) {
      break
    }

    col_working <- c()
    for (i in remain) {
      for (j in remain) {
        if (j >= i) {
          col_working <- c(col_working, paste("(", as.character(i), ",", as.character(j), ")", sep = ""))
        }
      }
    }
    h_working <- h[, col_working]
  }

  return(height)
}

# Place the means of X first, then free W and V entries by height.
gmm_index <- function(height, q) {
  p <- length(height)
  idx <- matrix(0L, q + p, p)
  pos <- q
  for (j in order(-height)) {
    k <- c(1:q, q + which(height > height[j]))
    idx[k, j] <- pos + seq_along(k)
    pos <- pos + length(k)
  }

  pair_id <- matrix(0L, p, p)
  pairs <- which(upper.tri(pair_id), arr.ind = TRUE)
  pair_id[pairs] <- 1 + p + seq_len(nrow(pairs))
  rows <- matrix(seq_len(q * (1 + p + nrow(pairs))), nrow = q)
  return(list(idx = idx, pairs = pairs, pair_id = pair_id + t(pair_id), rows = rows))
}


iteration_coef <- function(height, Y, X, index = gmm_index(height, ncol(X))) {
  H <- max(height)
  p <- length(height)
  q <- ncol(X)
  U_est <- matrix(0, p, p)
  W_est <- matrix(0, q, p)
  Xc <- scale(X, center = TRUE, scale = FALSE)
  B <- matrix(0, max(index$idx), length(index$rows))
  B[1:q, 1:q] <- diag(q)

  for (h in H:0) {
    i <- which(height > h)
    j <- which(height == h)
    if (h == H) {
      W_est[, j] <- qr.solve(X, Y[, j, drop = FALSE])
      L <- diag(q)
    } else {
      # Construct surrogate instruments from fitted residuals.
      epi <- Y[, i, drop = FALSE] - Y %*% U_est[, i, drop = FALSE] - X %*% W_est[, i, drop = FALSE]
      iv <- NULL
      for (k in seq_along(i)) {
        iv <- cbind(iv, Xc * epi[, k])
      }

      D <- cbind(X, Y[, i, drop = FALSE])
      S <- cbind(X, iv)
      L <- t(qr.solve(S, D))
      coef_est <- qr.solve(S %*% t(L), Y[, j, drop = FALSE])
      W_est[, j] <- coef_est[1:q, , drop = FALSE]
      U_est[i, j] <- coef_est[q + seq_along(i), , drop = FALSE]
    }

    for (k in j) {
      col <- index$rows[, c(1 + k, index$pair_id[i, k])]
      B[index$idx[c(1:q, q + i), k], col] <- L
    }
  }
  return(list(U_est = U_est, W_est = W_est, B = B))
}


# Moments and derivatives for equation (8).
gmm_moments <- function(theta, Y, X, index, deriv = FALSE, individual = FALSE) {
  n <- nrow(X)
  q <- ncol(X)
  p <- ncol(Y)
  pairs <- index$pairs
  rows <- index$rows
  D <- cbind(X, Y)
  coef <- matrix(c(0, theta)[1 + index$idx], nrow = q + p)
  R <- Y - D %*% coef
  Xc <- sweep(X, 2, theta[1:q])
  RR <- R[, pairs[, 1], drop = FALSE] * R[, pairs[, 2], drop = FALSE]
  g <- c(colMeans(Xc), crossprod(X, R) / n, crossprod(Xc, RR) / n)
  if (!deriv && !individual) {
    return(g)
  }

  G <- matrix(0, length(g), length(theta))
  G[1:q, 1:q] <- -diag(q)
  XD <- crossprod(X, D) / n
  for (j in 1:p) {
    k <- which(index$idx[, j] > 0)
    G[rows[, 1 + j], index$idx[k, j]] <- -XD[, k, drop = FALSE]
    XR <- crossprod(Xc * R[, j], D) / n
    for (i in (1:p)[-j]) {
      k <- which(index$idx[, i] > 0)
      G[rows[, index$pair_id[i, j]], index$idx[k, i]] <- -XR[, k, drop = FALSE]
    }
  }
  for (k in seq_len(nrow(pairs))) {
    G[rows[, 1 + p + k], 1:q] <- -diag(q) * mean(RR[, k])
  }
  if (!individual) {
    return(list(g = g, G = G))
  }

  Q <- matrix(0, n, length(g))
  Q[, 1:q] <- Xc
  for (j in 1:p) Q[, rows[, 1 + j]] <- X * R[, j]
  for (k in seq_len(nrow(pairs))) Q[, rows[, 1 + p + k]] <- Xc * RR[, k]
  return(list(g = g, G = G, Q = Q))
}


joint_gmm <- function(theta, Y, X, index, maxit = 300L) {
# QR rescales parameters without changing the identity GMM weight.
  G0 <- gmm_moments(theta, Y, X, index, deriv = TRUE)$G
  fit0 <- qr(G0, LAPACK = TRUE)
  P <- backsolve(qr.R(fit0), diag(length(theta)))[order(fit0$pivot), , drop = FALSE]

  objective <- function(z) {
    g <- gmm_moments(theta + drop(P %*% z), Y, X, index)
    sum(g^2) / 2
  }
  gradient <- function(z) {
    tmp <- gmm_moments(theta + drop(P %*% z), Y, X, index, deriv = TRUE)
    drop(crossprod(P, crossprod(tmp$G, tmp$g)))
  }

  fit <- optim(numeric(length(theta)), objective, gradient,
    method = "BFGS",
    control = list(maxit = maxit, reltol = 1e-11)
  )
  if (fit$convergence != 0) stop("Joint GMM did not converge.")
  return(theta + drop(P %*% fit$par))
}


# Sequential estimates initialize joint GMM in the simulations.
estimation_coef <- function(height, Y, X, method = "joint") {
  method <- match.arg(method, c("sequential", "joint"))
  n <- nrow(X)
  q <- ncol(X)
  p <- ncol(Y)
  index <- gmm_index(height, q)
  idx <- index$idx
  free <- idx > 0
  res <- iteration_coef(height, Y, X, index)
  theta <- numeric(max(idx))
  theta[1:q] <- colMeans(X)
  theta[idx[free]] <- rbind(res$W_est, res$U_est)[free]
  if (method == "joint") {
    theta <- tryCatch(joint_gmm(theta, Y, X, index), error = function(e) {
      if (!identical(conditionMessage(e), "Joint GMM did not converge.")) stop(e)
      message("Retrying BFGS on the same data and starting values.")
      joint_gmm(theta, Y, X, index, maxit = 2000L)
    })
  }

  tmp <- gmm_moments(theta, Y, X, index, individual = TRUE)
  if (method == "joint") {
    fit <- qr(tmp$G, LAPACK = TRUE)
    M <- backsolve(qr.R(fit), t(qr.Q(fit)))[order(fit$pivot), , drop = FALSE]
  } else {
    M <- solve(res$B %*% tmp$G, res$B)
  }
  IF <- sweep(tmp$Q, 2, tmp$g) %*% t(M)
  se <- sqrt(colMeans(IF^2) / n)

  coef <- matrix(0, q + p, p)
  coef[free] <- theta[idx[free]]
  se_coef <- matrix(NA, q + p, p)
  se_coef[free] <- se[idx[free]]
  z_value <- abs(coef / se_coef)
  return(list(
    U_est = coef[q + seq_len(p), , drop = FALSE], z_value = z_value[q + seq_len(p), , drop = FALSE],
    W_est = coef[1:q, , drop = FALSE], z_W = z_value[1:q, , drop = FALSE],
    se_U = se_coef[q + seq_len(p), , drop = FALSE], se_W = se_coef[1:q, , drop = FALSE],
    mu = theta[1:q]
  ))
}


infdag <- function(coef_z.value, n) {
  E_mat <- matrix(0, nrow(coef_z.value), ncol(coef_z.value))
  nonzero_idx <- which(!is.na(coef_z.value))
  z.value <- coef_z.value[nonzero_idx]
  E_mat[nonzero_idx[z.value >= sqrt(2.01 * log(n))]] <- 1
  return(E_mat)
}

our_method <- function(X, Y, method = "joint") {
  n <- nrow(Y)
  fit <- lm(Y ~ X + 0)
  p <- ncol(Y)
  Y_ <- as.matrix(fit$residuals)
  q <- ncol(X)
  h <- matrix(nrow = q, ncol = p * (p - 1) / 2 + p)
  colnames(h) <- rep(0, ncol(h))
  count <- 0
  for (i in 1:p) {
    for (j in (i:p)) {
      count <- count + 1
      idx <- paste("(", as.character(i), ",", as.character(j), ")", sep = "")
      h[, count] <- cov(X, Y_[, i] * Y_[, j]) * (n - 1) / n
      colnames(h)[count] <- idx
    }
  }

  height <- topological_order(h, p, n)
  res <- estimation_coef(height, Y, X, method = method)

  return(list(
    E_hat = infdag(res$z_value, n), U_raw = res$U_est, W_hat = res$W_est,
    E2_hat = infdag(res$z_W, n), se_U = res$se_U, se_W = res$se_W,
    mu = res$mu, height = height
  ))
}
