to_count_matrix <- function(D, N) {
  n <- ncol(D)
  if (length(N) == 1) {
    N <- rep(N, n)
  }
  X <- round(sweep(D, 2, N, "*"))
  storage.mode(X) <- "integer"
  X
}

matrix_to_dfm <- function(D, N, vocab) {
  X <- t(to_count_matrix(D, N))
  colnames(X) <- vocab
  rownames(X) <- paste0("d", seq_len(nrow(X)))
  quanteda::as.dfm(Matrix::Matrix(X, sparse = TRUE))
}

extract_phi <- function(fit, p, K, vocab) {
  phi <- as.matrix(fit$phi)
  if (nrow(phi) == K && ncol(phi) == p) {
    phi <- t(phi)
  }
  if (!is.null(rownames(phi))) {
    phi <- phi[vocab, , drop = FALSE]
  }
  normalize_cols(pmax(phi, 0))
}

make_seed_dictionary <- function(local_phi, K, vocab, top_terms = 15, seed = NULL) {
  set_seed(seed)
  rows <- do.call(rbind, lapply(local_phi, t))
  rows <- sweep(rows, 1, sqrt(rowSums(rows^2)), "/")
  km <- stats::kmeans(rows, centers = K, nstart = 30, iter.max = 100)

  used <- character(0)
  terms <- vector("list", K)
  for (k in seq_len(K)) {
    idx <- which(km$cluster == k)
    if (length(idx) == 0) {
      idx <- k
    }
    score <- colMeans(rows[idx, , drop = FALSE])
    names(score) <- vocab
    ordered <- names(sort(score, decreasing = TRUE))
    selected <- ordered[!ordered %in% used]
    selected <- head(unique(c(selected, ordered)), top_terms)
    terms[[k]] <- selected
    used <- unique(c(used, selected))
  }
  names(terms) <- paste0("topic", seq_len(K))
  quanteda::dictionary(terms)
}

fed_seeded_lda <- function(sites_D, K, N, top_terms = 15,
                           local_max_iter = 500, seeded_max_iter = 500,
                           seed_weight = 0.05, seed = NULL) {
  set_seed(seed)
  p <- nrow(sites_D[[1]])
  vocab <- paste0("w", seq_len(p))
  dfms <- lapply(sites_D, matrix_to_dfm, N = N, vocab = vocab)

  local_fits <- lapply(dfms, function(x) seededlda::textmodel_lda(
    x, k = K, max_iter = local_max_iter, verbose = FALSE
  ))
  local_phi <- lapply(local_fits, extract_phi, p = p, K = K, vocab = vocab)
  dict <- make_seed_dictionary(local_phi, K, vocab, top_terms, seed)

  seeded_fits <- lapply(dfms, function(x) seededlda::textmodel_seededlda(
    x, dictionary = dict, max_iter = seeded_max_iter,
    weight = seed_weight, verbose = FALSE
  ))
  seeded_phi <- lapply(seeded_fits, extract_phi, p = p, K = K, vocab = vocab)
  weights <- vapply(sites_D, ncol, numeric(1))
  weights <- weights / sum(weights)

  A_hat <- matrix(0, p, K)
  for (i in seq_along(seeded_phi)) {
    A_hat <- A_hat + weights[i] * seeded_phi[[i]]
  }
  list(A_hat = normalize_cols(A_hat), dictionary = dict, site_weights = weights)
}
