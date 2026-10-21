site1_label <- "Single-site Topic-SCORE\n(Site 1: 1 topic unbalanced)"
site2_label <- paste0("Single-site Topic-SCORE\n",
                      "(Site 2: balanced for Scenarios 1, 2;\n",
                      "1 different topic unbalanced for Scenarios 3, 4)")

add_meta <- function(res, experiment, setting, replicate, p, N, skew_weight = NA_real_) {
  res$experiment <- experiment
  res$setting <- as.character(setting)
  res$replicate <- replicate
  res$p <- p
  res$N <- N
  res$skew_weight <- skew_weight
  res
}

run_homogeneous_p <- function(cfg) {
  rows <- list()
  for (p in cfg$p_seq) {
    for (b in seq_len(cfg$B)) {
      seed <- cfg$base_seed + 10000 + 100 * match(p, cfg$p_seq) + b
      local <- cfg
      local$N_current <- cfg$N
      dat <- homogeneous_sites(p, cfg$K, rep(cfg$n_site, cfg$M), cfg$N,
                               safe_anchor_count(p, cfg$K, cfg$m_p_divisor), 1 / p,
                               cfg$pure_per_topic, seed)
      rows[[length(rows) + 1]] <- add_meta(fit_methods(dat, local, seed), "homogeneous_p", p, b, p, cfg$N)
    }
  }
  dplyr::bind_rows(rows)
}

run_homogeneous_n <- function(cfg) {
  rows <- list()
  p <- cfg$p
  for (n_total in cfg$n_total_seq) {
    for (b in seq_len(cfg$B)) {
      seed <- cfg$base_seed + 25000 + 100 * match(n_total, cfg$n_total_seq) + b
      local <- cfg
      local$N_current <- cfg$N
      dat <- homogeneous_sites(p, cfg$K, balanced_sizes(n_total, cfg$M), cfg$N,
                               safe_anchor_count(p, cfg$K, cfg$m_p_divisor), 1 / p,
                               cfg$pure_per_topic, seed)
      rows[[length(rows) + 1]] <- add_meta(fit_methods(dat, local, seed), "homogeneous_n", n_total, b, p, cfg$N)
    }
  }
  dplyr::bind_rows(rows)
}

run_homogeneous_N <- function(cfg) {
  rows <- list()
  p <- cfg$p
  for (N in cfg$N_seq) {
    for (b in seq_len(cfg$B)) {
      seed <- cfg$base_seed + 20000 + 100 * match(N, cfg$N_seq) + b
      local <- cfg
      local$N_current <- N
      dat <- homogeneous_sites(p, cfg$K, rep(cfg$n_site, cfg$M), N,
                               safe_anchor_count(p, cfg$K, cfg$m_p_divisor), 1 / p,
                               cfg$pure_per_topic, seed)
      rows[[length(rows) + 1]] <- add_meta(fit_methods(dat, local, seed), "homogeneous_N", N, b, p, N)
    }
  }
  dplyr::bind_rows(rows)
}

run_homogeneous_m_p <- function(cfg) {
  rows <- list()
  p <- cfg$p
  for (m_p in cfg$m_p_seq) {
    for (b in seq_len(cfg$B)) {
      seed <- cfg$base_seed + 29000 + 100 * match(m_p, cfg$m_p_seq) + b
      local <- cfg
      local$N_current <- cfg$N
      dat <- homogeneous_sites(p, cfg$K, rep(cfg$n_site, cfg$M), cfg$N,
                               max(1, min(as.integer(round(m_p)), floor((p - 1) / cfg$K))),
                               1 / p, cfg$pure_per_topic, seed)
      rows[[length(rows) + 1]] <- add_meta(fit_methods(dat, local, seed), "homogeneous_m_p", m_p, b, p, cfg$N)
    }
  }
  dplyr::bind_rows(rows)
}

run_homogeneous_delta_p <- function(cfg) {
  rows <- list()
  p <- cfg$p
  for (delta_p in cfg$delta_p_seq) {
    for (b in seq_len(cfg$B)) {
      seed <- cfg$base_seed + 31000 + 100 * match(delta_p, cfg$delta_p_seq) + b
      local <- cfg
      local$N_current <- cfg$N
      dat <- homogeneous_sites(p, cfg$K, rep(cfg$n_site, cfg$M), cfg$N,
                               safe_anchor_count(p, cfg$K, cfg$m_p_divisor),
                               delta_p, cfg$pure_per_topic, seed)
      rows[[length(rows) + 1]] <- add_meta(fit_methods(dat, local, seed), "homogeneous_delta_p", delta_p, b, p, cfg$N)
    }
  }
  dplyr::bind_rows(rows)
}

run_homogeneous_pure <- function(cfg) {
  rows <- list()
  p <- cfg$p
  for (pure_n in cfg$pure_seq) {
    for (b in seq_len(cfg$B)) {
      seed <- cfg$base_seed + 32000 + 100 * match(pure_n, cfg$pure_seq) + b
      local <- cfg
      local$N_current <- cfg$N
      pure_by_site <- balanced_sizes(as.integer(round(pure_n)), cfg$M)
      dat <- homogeneous_sites(p, cfg$K, rep(cfg$n_site, cfg$M), cfg$N,
                               safe_anchor_count(p, cfg$K, cfg$m_p_divisor),
                               1 / p, pure_by_site, seed)
      rows[[length(rows) + 1]] <- add_meta(fit_methods(dat, local, seed), "homogeneous_m_n", pure_n, b, p, cfg$N)
    }
  }
  dplyr::bind_rows(rows)
}

run_homogeneous_K <- function(cfg) {
  rows <- list()
  p <- cfg$p
  for (K in cfg$K_seq) {
    for (b in seq_len(cfg$B)) {
      seed <- cfg$base_seed + 28000 + 100 * match(K, cfg$K_seq) + b
      local <- cfg
      local$N_current <- cfg$N
      dat <- homogeneous_sites(p, K, rep(cfg$n_site, cfg$M), cfg$N,
                               safe_anchor_count(p, K, cfg$m_p_divisor), 1 / p,
                               cfg$pure_per_topic, seed)
      rows[[length(rows) + 1]] <- add_meta(fit_methods(dat, local, seed), "homogeneous_K", K, b, p, cfg$N)
    }
  }
  dplyr::bind_rows(rows)
}

run_first_site_prop <- function(cfg) {
  rows <- list()
  p <- cfg$p
  n_total <- cfg$M * cfg$n_site
  for (prop in cfg$first_site_prop_seq) {
    for (b in seq_len(cfg$B)) {
      seed <- cfg$base_seed + 27000 + 100 * match(prop, cfg$first_site_prop_seq) + b
      local <- cfg
      local$N_current <- cfg$N
      dat <- homogeneous_sites(p, cfg$K, first_site_prop_sizes(n_total, cfg$M, prop), cfg$N,
                               safe_anchor_count(p, cfg$K, cfg$m_p_divisor), 1 / p,
                               cfg$pure_per_topic, seed)
      rows[[length(rows) + 1]] <- add_meta(fit_methods(dat, local, seed), "homogeneous_first_site_prop", prop, b, p, cfg$N)
    }
  }
  dplyr::bind_rows(rows)
}

run_nsite_scaling <- function(cfg) {
  rows <- list()
  for (p in cfg$nsite_p_seq) {
    for (M in cfg$nsite_seq) {
      for (b in seq_len(cfg$B)) {
        seed <- cfg$base_seed + 40000 + 1000 * match(p, cfg$nsite_p_seq) + 100 * match(M, cfg$nsite_seq) + b
        local <- cfg
        local$N_current <- cfg$N
        dat <- homogeneous_sites(p, cfg$K, rep(cfg$n_site, M), cfg$N,
                                 safe_anchor_count(p, cfg$K, cfg$m_p_divisor), 1 / p,
                                 cfg$pure_per_topic, seed)
        fit <- fit_methods(dat, local, seed, include_pooled = FALSE, include_single = FALSE, include_lda = FALSE)
        rows[[length(rows) + 1]] <- add_meta(fit, "nsite_scaling", M, b, p, cfg$N)
      }
    }
  }
  dplyr::bind_rows(rows)
}

run_one_site_skew <- function(cfg) {
  rows <- list()
  p <- cfg$p
  for (skew in cfg$skew_weight_seq) {
    for (b in seq_len(cfg$B)) {
      seed <- cfg$base_seed + 30000 + 100 * match(skew, cfg$skew_weight_seq) + b
      local <- cfg
      local$N_current <- cfg$N
      dat <- one_skewed_site(p, cfg$K, cfg$M, cfg$n_site, cfg$N,
                             safe_anchor_count(p, cfg$K, cfg$m_p_divisor), 1 / p,
                             skew, 1, concentration = cfg$concentration, seed = seed)
      fit <- fit_methods(dat, local, seed, c(1, 2), c(site1_label, site2_label))
      rows[[length(rows) + 1]] <- add_meta(fit, "heterogeneous_one_site_skew", skew, b, p, cfg$N, skew)
    }
  }
  dplyr::bind_rows(rows)
}

run_one_site_prop <- function(cfg) {
  rows <- list()
  p <- cfg$p
  for (prop in cfg$skew_prop_seq) {
    for (b in seq_len(cfg$B)) {
      seed <- cfg$base_seed + 33000 + 100 * match(prop, cfg$skew_prop_seq) + b
      local <- cfg
      local$N_current <- cfg$N
      dat <- one_skewed_site(p, cfg$K, cfg$M, cfg$n_site, cfg$N,
                             safe_anchor_count(p, cfg$K, cfg$m_p_divisor), 1 / p,
                             0.9, prop, concentration = cfg$concentration, seed = seed)
      fit <- fit_methods(dat, local, seed, c(1, 2), c(site1_label, site2_label))
      rows[[length(rows) + 1]] <- add_meta(fit, "heterogeneous_one_site_prop", prop, b, p, cfg$N, 0.9)
    }
  }
  dplyr::bind_rows(rows)
}

run_all_sites_skew <- function(cfg) {
  rows <- list()
  p <- cfg$p
  for (skew in cfg$skew_weight_seq) {
    for (b in seq_len(cfg$B)) {
      seed <- cfg$base_seed + 34000 + 100 * match(skew, cfg$skew_weight_seq) + b
      local <- cfg
      local$N_current <- cfg$N
      dat <- all_sites_skewed(p, cfg$K, cfg$M, cfg$n_site, cfg$N,
                              safe_anchor_count(p, cfg$K, cfg$m_p_divisor), 1 / p,
                              skew, 1, cfg$concentration, seed)
      fit <- fit_methods(dat, local, seed, c(1, 2), c(site1_label, site2_label))
      rows[[length(rows) + 1]] <- add_meta(fit, "heterogeneous_all_sites_skew", skew, b, p, cfg$N, skew)
    }
  }
  dplyr::bind_rows(rows)
}

run_all_sites_prop <- function(cfg) {
  rows <- list()
  p <- cfg$p
  for (prop in cfg$skew_prop_seq) {
    for (b in seq_len(cfg$B)) {
      seed <- cfg$base_seed + 35000 + 100 * match(prop, cfg$skew_prop_seq) + b
      local <- cfg
      local$N_current <- cfg$N
      dat <- all_sites_skewed(p, cfg$K, cfg$M, cfg$n_site, cfg$N,
                              safe_anchor_count(p, cfg$K, cfg$m_p_divisor), 1 / p,
                              0.9, prop, cfg$concentration, seed)
      fit <- fit_methods(dat, local, seed, c(1, 2), c(site1_label, site2_label))
      rows[[length(rows) + 1]] <- add_meta(fit, "heterogeneous_all_sites_prop", prop, b, p, cfg$N, 0.9)
    }
  }
  dplyr::bind_rows(rows)
}

run_experiments <- function(cfg, experiments = "all") {
  runners <- list(
    homogeneous_p = run_homogeneous_p,
    homogeneous_n = run_homogeneous_n,
    homogeneous_N = run_homogeneous_N,
    homogeneous_m_p = run_homogeneous_m_p,
    homogeneous_delta_p = run_homogeneous_delta_p,
    homogeneous_m_n = run_homogeneous_pure,
    homogeneous_K = run_homogeneous_K,
    homogeneous_first_site_prop = run_first_site_prop,
    nsite_scaling = run_nsite_scaling,
    heterogeneous_one_site_skew = run_one_site_skew,
    heterogeneous_one_site_prop = run_one_site_prop,
    heterogeneous_all_sites_skew = run_all_sites_skew,
    heterogeneous_all_sites_prop = run_all_sites_prop
  )
  if (identical(experiments, "all")) {
    experiments <- names(runners)
  }
  dplyr::bind_rows(lapply(experiments, function(name) {
    message("Running ", name)
    runners[[name]](cfg)
  }))
}
