need_packages <- function(run_lda = TRUE) {
  pkgs <- c("rARPACK", "quadprog", "combinat", "dplyr", "ggplot2", "patchwork")
  if (run_lda) {
    pkgs <- c(pkgs, "Matrix", "quanteda", "seededlda")
  }
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop("Missing R package(s): ", paste(missing, collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

set_seed <- function(seed) {
  if (!is.null(seed)) {
    set.seed(seed)
  }
}

normalize_cols <- function(A) {
  s <- colSums(A)
  s[!is.finite(s) | s <= 0] <- 1
  sweep(A, 2, s, "/")
}

normalize_simplex_cols <- function(W) {
  W <- pmax(W, 0)
  s <- colSums(W)
  bad <- !is.finite(s) | s <= 0
  if (any(bad)) {
    W[, bad] <- 1 / nrow(W)
    s <- colSums(W)
  }
  sweep(W, 2, s, "/")
}

balanced_sizes <- function(n_total, M) {
  sizes <- rep(floor(n_total / M), M)
  rem <- n_total - sum(sizes)
  if (rem > 0) {
    sizes[seq_len(rem)] <- sizes[seq_len(rem)] + 1
  }
  sizes
}

first_site_prop_sizes <- function(n_total, M, prop) {
  if (M == 1) {
    return(n_total)
  }
  first_n <- max(1, round(prop * n_total))
  c(first_n, balanced_sizes(n_total - first_n, M - 1))
}

safe_anchor_count <- function(p, K, divisor) {
  max(1, min(floor(p / divisor), floor((p - 1) / K)))
}

aligned_l1_error <- function(A, A_hat) {
  K <- ncol(A)
  perms <- combinat::permn(seq_len(K))
  min(vapply(perms, function(idx) sum(abs(A[, idx, drop = FALSE] - A_hat)), numeric(1)))
}

as_result_row <- function(method, fit, A) {
  if (inherits(fit, "error")) {
    return(data.frame(method = method, dist = NA_real_, status = "error",
                      message = conditionMessage(fit), stringsAsFactors = FALSE))
  }
  data.frame(method = method, dist = aligned_l1_error(A, fit$A_hat),
             status = "ok", message = "", stringsAsFactors = FALSE)
}
