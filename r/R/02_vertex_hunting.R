simplex_dist <- function(theta, V) {
  q <- nrow(V) - 1
  VV <- cbind(diag(q), -rep(1, q)) %*% V
  Dmat <- VV %*% t(VV)
  dvec <- VV %*% (theta - V[nrow(V), ])
  Amat <- cbind(diag(q), -rep(1, q))
  bvec <- c(rep(0, q), -1)
  sum((theta - V[nrow(V), ])^2) + 2 * quadprog::solve.QP(Dmat, dvec, Amat, bvec)$value
}

vertices_est <- function(R, K0, m, nstart = 1) {
  K <- ncol(R) + 1
  centers <- unique(round(R, 3))
  km <- stats::kmeans(centers, centers = m, iter.max = 100, nstart = nstart)
  theta_all <- as.matrix(km$centers)

  inner <- theta_all %*% t(theta_all)
  dist <- outer(diag(inner), diag(inner), "+") - 2 * inner
  top2 <- which(dist == max(dist), arr.ind = TRUE)[1, ]
  chosen <- as.matrix(theta_all[top2, , drop = FALSE])
  remaining <- as.matrix(theta_all[-top2, , drop = FALSE])

  if (K0 > 2) {
    for (k0 in 3:K0) {
      inner <- remaining %*% t(remaining)
      dist <- matrix(1, k0 - 1, 1) %*% t(diag(inner)) - 2 * chosen %*% t(remaining)
      idx <- which(colMeans(dist) == max(colMeans(dist)))[1]
      chosen <- rbind(chosen, remaining[idx, , drop = FALSE])
      remaining <- as.matrix(remaining[-idx, , drop = FALSE])
    }
  }

  comb <- utils::combn(seq_len(K0), K)
  max_dist <- numeric(ncol(comb))
  for (i in seq_len(ncol(comb))) {
    V <- as.matrix(chosen[comb[, i], , drop = FALSE])
    max_dist[i] <- max(vapply(seq_len(K0), function(j) simplex_dist(chosen[j, ], V), numeric(1)))
  }
  list(V = chosen[comb[, which.min(max_dist)], , drop = FALSE], theta = theta_all)
}
