generate_A <- function(p, K, m_p, delta_p, seed = NULL) {
  set_seed(seed)
  if (K * m_p >= p) {
    stop("K * m_p must be smaller than p.", call. = FALSE)
  }

  A <- matrix(0, p, K)
  for (k in seq_len(K)) {
    A[((k - 1) * m_p + 1):(k * m_p), k] <- delta_p
  }
  rest <- (K * m_p + 1):p
  A[rest, ] <- (1 - m_p * delta_p) *
    normalize_cols(matrix(stats::runif(length(rest) * K), length(rest), K))
  normalize_cols(A)
}

generate_homogeneous_W <- function(K, n, pure_per_topic = 0, seed = NULL) {
  set_seed(seed)
  W <- matrix(0, K, n)
  pure_per_topic <- min(as.integer(pure_per_topic), floor(n / K))
  next_col <- 1
  if (pure_per_topic > 0) {
    for (k in seq_len(K)) {
      cols <- next_col:(next_col + pure_per_topic - 1)
      W[k, cols] <- 1
      next_col <- next_col + pure_per_topic
    }
  }
  if (next_col <= n) {
    W[, next_col:n] <- normalize_simplex_cols(matrix(stats::runif(K * (n - next_col + 1)), K))
  }
  W
}

generate_dirichlet_W <- function(K, n, topic_weights, concentration = 10, skew_prop = 1, seed = NULL) {
  set_seed(seed)
  topic_weights <- topic_weights / sum(topic_weights)
  skew_n <- round(skew_prop * n)
  W <- matrix(0, K, n)
  next_col <- 1

  if (skew_n > 0) {
    shape <- pmax(topic_weights * concentration, 1e-4)
    W[, next_col:(next_col + skew_n - 1)] <-
      normalize_simplex_cols(matrix(stats::rgamma(skew_n * K, rep(shape, skew_n), 1), K))
    next_col <- next_col + skew_n
  }
  if (next_col <= n) {
    shape <- rep(concentration / K, K)
    W[, next_col:n] <-
      normalize_simplex_cols(matrix(stats::rgamma((n - next_col + 1) * K, rep(shape, n - next_col + 1), 1), K))
  }
  W
}

sample_documents <- function(A, W, N, seed = NULL) {
  set_seed(seed)
  n <- ncol(W)
  p <- nrow(A)
  if (length(N) == 1) {
    N <- rep(N, n)
  }
  D0 <- A %*% W
  X <- matrix(0, p, n)
  for (j in seq_len(n)) {
    X[, j] <- as.numeric(stats::rmultinom(1, N[j], D0[, j]))
  }
  list(D = sweep(X, 2, N, "/"), X = X, D0 = D0, W = W)
}

homogeneous_sites <- function(p, K, site_sizes, N, m_p, delta_p, pure_per_topic = 0, seed = NULL) {
  set_seed(seed)
  A <- generate_A(p, K, m_p, delta_p)
  if (length(pure_per_topic) == 1) {
    pure_per_topic <- rep(pure_per_topic, length(site_sizes))
  }
  sites_D <- lapply(seq_along(site_sizes), function(i) {
    W <- generate_homogeneous_W(K, site_sizes[i], pure_per_topic[i])
    sample_documents(A, W, N)$D
  })
  list(A = A, sites_D = sites_D)
}

one_skewed_site <- function(p, K, M, n_site, N, m_p, delta_p, skew_weight,
                            skew_prop = 1, skew_site = 1, skew_topic = 1,
                            concentration = 10, seed = NULL) {
  set_seed(seed)
  A <- generate_A(p, K, m_p, delta_p)
  balanced <- rep(1 / K, K)
  skew <- rep((1 - skew_weight) / (K - 1), K)
  skew[skew_topic] <- skew_weight

  sites_D <- lapply(seq_len(M), function(i) {
    weights <- if (i == skew_site) skew else balanced
    prop <- if (i == skew_site) skew_prop else 0
    W <- generate_dirichlet_W(K, n_site, weights, concentration, prop)
    sample_documents(A, W, N)$D
  })
  list(A = A, sites_D = sites_D)
}

all_sites_skewed <- function(p, K, M, n_site, N, m_p, delta_p, skew_weight,
                             skew_prop = 1, concentration = 10, seed = NULL) {
  set_seed(seed)
  A <- generate_A(p, K, m_p, delta_p)
  sites_D <- lapply(seq_len(M), function(i) {
    topic <- ((i - 1) %% K) + 1
    weights <- rep((1 - skew_weight) / (K - 1), K)
    weights[topic] <- skew_weight
    W <- generate_dirichlet_W(K, n_site, weights, concentration, skew_prop)
    sample_documents(A, W, N)$D
  })
  list(A = A, sites_D = sites_D)
}
