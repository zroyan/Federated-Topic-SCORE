fit_methods <- function(dat, cfg, seed, single_site_indices = 1,
                        single_site_labels = NULL, include_pooled = TRUE,
                        include_fed = TRUE, include_single = TRUE,
                        include_lda = cfg$run_lda) {
  K <- ncol(dat$A)
  K0 <- K + 3
  local_rank <- cfg$local_rank
  if (is.null(local_rank)) {
    local_rank <- K + cfg$local_rank_extra
  }
  out <- data.frame()

  if (include_pooled) {
    fit <- tryCatch(topic_score(do.call(cbind, dat$sites_D), K, K0, m = 20, seed = seed),
                    error = function(e) e)
    out <- dplyr::bind_rows(out, as_result_row("Pooled Topic-SCORE", fit, dat$A))
  }

  if (include_fed) {
    fit <- tryCatch(fed_topic_score(dat$sites_D, K, K0, m = 20,
                                    local_rank = local_rank, seed = seed),
                    error = function(e) e)
    out <- dplyr::bind_rows(out, as_result_row("Federated Topic-SCORE", fit, dat$A))
  }

  if (include_single) {
    if (is.null(single_site_labels)) {
      single_site_labels <- rep("Single-site Topic-SCORE", length(single_site_indices))
    }
    for (i in seq_along(single_site_indices)) {
      fit <- tryCatch(topic_score(dat$sites_D[[single_site_indices[i]]], K, K0, m = 20, seed = seed),
                      error = function(e) e)
      out <- dplyr::bind_rows(out, as_result_row(single_site_labels[i], fit, dat$A))
    }
  }

  if (include_lda) {
    fit <- tryCatch(fed_seeded_lda(
      dat$sites_D, K, N = cfg$N_current, top_terms = cfg$lda_top_terms,
      local_max_iter = cfg$lda_local_max_iter,
      seeded_max_iter = cfg$lda_seeded_max_iter,
      seed_weight = cfg$lda_seed_weight, seed = seed
    ), error = function(e) e)
    out <- dplyr::bind_rows(out, as_result_row("Federated LDA", fit, dat$A))
  }
  out
}

summarize_results <- function(results) {
  results |>
    dplyr::group_by(experiment, setting, method, p, N, skew_weight) |>
    dplyr::summarise(
      n_ok = sum(status == "ok" & is.finite(dist)),
      median_dist = stats::median(dist, na.rm = TRUE),
      lower = stats::quantile(dist, 0.25, na.rm = TRUE),
      upper = stats::quantile(dist, 0.75, na.rm = TRUE),
      .groups = "drop"
    )
}
