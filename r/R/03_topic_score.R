topic_score <- function(D, K, K0 = K + 3, m = 20, nstart = 1, seed = NULL) {
  set_seed(seed)
  p <- nrow(D)
  M <- rowMeans(D)
  M[M <= 0 | !is.finite(M)] <- min(M[M > 0 & is.finite(M)])

  sv <- rARPACK::svds(sweep(D, 1, sqrt(M), "/"), K)
  Xi <- sv$u
  Xi[, 1] <- abs(Xi[, 1])
  R <- sweep(Xi[, 2:K, drop = FALSE], 1, Xi[, 1], "/")

  vh <- vertices_est(R, K0 = K0, m = m, nstart = nstart)
  Pi <- cbind(R, 1) %*% solve(cbind(vh$V, 1))
  Pi <- sweep(pmax(Pi, 0), 1, rowSums(pmax(Pi, 0)), "/")
  A_hat <- sqrt(M) * Xi[, 1] * Pi

  list(A_hat = normalize_cols(A_hat), R = R, V = vh$V, Pi = Pi, theta = vh$theta)
}

site_projector <- function(D, local_rank, global_mean) {
  M <- global_mean
  M[M <= 0 | !is.finite(M)] <- min(M[M > 0 & is.finite(M)])
  local_rank <- min(local_rank, min(dim(D)) - 1)
  U <- rARPACK::svds(sweep(D, 1, sqrt(M), "/"), local_rank)$u
  U %*% t(U)
}

fed_topic_score <- function(sites_D, K, K0 = K + 3, m = 20, nstart = 1,
                            local_rank = K, seed = NULL) {
  set_seed(seed)
  D_full <- do.call(cbind, sites_D)
  global_mean <- rowMeans(D_full)
  site_sizes <- vapply(sites_D, ncol, numeric(1))
  weights <- site_sizes / sum(site_sizes)
  projectors <- lapply(sites_D, site_projector, local_rank = local_rank, global_mean = global_mean)
  Pbar <- Reduce("+", Map(function(w, P) w * P, weights, projectors))
  fed_score_from_projector(Pbar, global_mean, K, K0 = K0, m = m, nstart = nstart)
}

fed_score_from_projector <- function(Pbar, global_mean, K, K0 = K + 3, m = 20, nstart = 1) {
  p <- nrow(Pbar)
  M <- global_mean
  M[M <= 0 | !is.finite(M)] <- min(M[M > 0 & is.finite(M)])

  U <- rARPACK::svds(Pbar, K)$u
  xi1 <- as.vector(U %*% crossprod(U, sqrt(M)))
  xi1 <- xi1 / sqrt(sum(xi1^2))
  if (sum(xi1) < 0) {
    xi1 <- -xi1
  }

  a <- as.vector(crossprod(U, xi1))
  a <- a / sqrt(sum(a^2))
  B <- svd(matrix(a, nrow = 1), nu = 1, nv = K)$v[, 2:K, drop = FALSE]
  Xi_perp <- U %*% B
  Xi_perp <- Xi_perp - xi1 %*% matrix(crossprod(xi1, Xi_perp), nrow = 1)
  Xi_perp <- qr.Q(qr(Xi_perp))

  denom <- xi1
  denom[abs(denom) < 1e-12] <- 1e-12
  R <- sweep(Xi_perp, 1, denom, "/")

  vh <- vertices_est(R, K0 = K0, m = m, nstart = nstart)
  Pi <- cbind(R, 1) %*% solve(cbind(vh$V, 1))
  Pi <- sweep(pmax(Pi, 0), 1, rowSums(pmax(Pi, 0)), "/")
  A_hat <- sqrt(M) * xi1 * Pi

  list(A_hat = normalize_cols(A_hat), R = R, V = vh$V, Pi = Pi, theta = vh$theta)
}
